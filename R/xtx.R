# The "xtx" strategy: fixed effects absorbed by the xtx.fit package
#
# dbreg builds the estimation frame (the outcome, the expanded regressors, the
# fixed effects, weights and cluster column) as one SELECT; xtx.fit::lm_xtx()
# fits it in the database without demeaning the rows. It takes the sums of y
# and X within the levels of each fixed effect and the crosstabs of the fixed
# effects (SQL aggregates), eliminates the largest fixed effect inside the
# database, and solves the reduced system over the levels of the others in R.
# There is no iteration over the rows, so the cost does not grow with how
# poorly the fixed effects are connected (e.g. workers who rarely change
# firms), which is where alternating projections are slowest.
#
# The standard errors follow dbreg's own conventions (those of
# `fixest::feols(fixef.rm = "none", ssc = ssc(K.fixef = "full"))`, or
# `ssc = "nested"`), not those of xtx.fit: the fit gives the coefficients,
# their unscaled covariance (X'MX)^-1, the residual sum of squares, and for
# robust or clustered errors the sandwich, which is rescaled here.
#
# - iid: sigma^2 (X'MX)^-1 with dbreg's residual degrees of freedom.
# - cluster: lm_xtx(vcov = ~cluster) returns c_x * B U B, with c_x fixest's
#   default correction (K.fixef = "nonnested"); dividing by c_x gives the
#   sandwich B U B, which dbreg's CR1 factor then scales.
# - hc1: xtx.fit has no heteroskedasticity-robust option, but clustering on
#   the rows is the same sandwich (each row its own cluster). A row id is
#   added to a temporary copy of the frame for that, which costs one copy
#   of the estimation rows in the database.

#' Execute xtx strategy (1+ fixed effects, via xtx.fit)
#'
#' @keywords internal
execute_xtx_strategy = function(inputs) {
  env2env(
    inputs,
    environment(),
    c(
      "from_statement", "conn", "sql_only", "data_only", "vcov_type_req",
      "fml", "fe", "xvars", "yvar", "verbose", "weights", "cluster_var",
      "compression_ratio_est", "ssc"
    )
  )
  if (!requireNamespace("xtx.fit", quietly = TRUE)) {
    stop(
      "[dbreg] strategy = \"xtx\" requires the xtx.fit package: ",
      "remotes::install_github(\"vincentarelbundock/xtx.fit\")",
      call. = FALSE
    )
  }
  backend = detect_backend(conn)[["name"]]
  if (backend != "duckdb") {
    stop("[dbreg] strategy = \"xtx\" is only available on DuckDB connections.", call. = FALSE)
  }

  table_ref = sub("^FROM\\s+", "", from_statement, ignore.case = TRUE)
  sql_design = sql_model_matrix(fml, conn, table_ref, expand = "all", fe_vars = fe)
  x_sql = sql_design[["select_exprs"]]
  x_names = sql_design[["aliases"]]
  register_factor_display(inputs, sql_design[["factor_levels"]], sql_design[["level_aliases"]], sql_design[["i_columns"]])

  # Internal column names, so that any regressor name (interactions, factor
  # levels) is a plain identifier for xtx.fit's formula
  x_int = sprintf("xtx_x%d", seq_along(x_sql))
  fe_int = sprintf("xtx_fe%d", seq_along(fe))
  sel = c(
    sprintf("%s AS xtx_y", yvar),
    sprintf("%s AS %s", x_sql, x_int),
    sprintf("%s AS %s", fe, fe_int),
    if (!is.null(weights)) sprintf("%s AS xtx_w", sql_weight_expr(weights)),
    if (vcov_type_req == "cluster") sprintf("%s AS xtx_cl", cluster_var)
  )
  frame_sql = paste0("SELECT ", paste(sel, collapse = ", "), " ", from_statement)
  if (sql_only) {
    return(frame_sql)
  }
  if (data_only) {
    stop("[dbreg] data_only is not supported for strategy = \"xtx\".", call. = FALSE)
  }

  # HC1: cluster on a row id, in a temporary copy of the frame (a window
  # function in the query itself would be evaluated on every pass)
  if (vcov_type_req == "hc1") {
    rid_table = temp_table_name(
      paste0("dbreg_xtx_", format(Sys.time(), "%Y%m%d%H%M%S"), "_", sample.int(1e6, 1)),
      backend
    )
    create_temp_table_as(
      conn, rid_table,
      paste0("SELECT *, ROW_NUMBER() OVER () AS xtx_cl FROM (", frame_sql, ") AS __f"),
      backend
    )
    on.exit(drop_table_if_exists(conn, rid_table, backend), add = TRUE)
    fit_sql = paste0("SELECT * FROM ", rid_table)
  } else {
    fit_sql = frame_sql
  }

  fo = stats::as.formula(paste(
    "xtx_y ~", paste(x_int, collapse = " + "), "|", paste(fe_int, collapse = " + ")
  ))
  args = list(fo, conn, sql = fit_sql, fixef.rm = "none")
  if (!is.null(weights)) args[["weights"]] = as.name("xtx_w")
  if (vcov_type_req != "iid") args[["vcov"]] = ~xtx_cl
  if (verbose) {
    message("[dbreg] Fitting with xtx.fit::lm_xtx()")
  }
  # xtx.fit leaves temporary tables and views on the connection (dropped
  # when the fit is garbage collected, or at the end of the session); drop
  # those of this call once its results are read, as the other strategies do
  before = DBI::dbListTables(conn)
  on.exit(xtx_drop_new(conn, before), add = TRUE, after = FALSE)
  m = do.call(xtx.fit::lm_xtx, args)

  b = m[["coefficients"]]
  names(b) = x_names
  kept = !is.na(b)
  xvar_names_kept = x_names[kept]
  collin_vars = x_names[!kept]
  p_kept = sum(kept)
  n_total = m[["nobs"]]
  n_fe_levels = as.integer(m[["fe_sizes"]])
  n_fe = length(fe)
  df_fe = sum(n_fe_levels) - (n_fe - 1)
  df_res = max(n_total - p_kept - df_fe, 1)
  rss = m[["rss"]]
  bread = m[["cov.unscaled"]][kept, kept, drop = FALSE]
  dimnames(bread) = list(xvar_names_kept, xvar_names_kept)
  betahat = matrix(b[kept], ncol = 1, dimnames = list(xvar_names_kept, NULL))

  if (vcov_type_req == "iid") {
    vcov_mat = compute_vcov(
      vcov_type = "iid", strategy = "xtx", XtX_inv = bread, rss = rss,
      df_res = df_res, nobs_orig = n_total
    )
  } else {
    # Undo xtx.fit's (fixest default) small sample correction: c_x =
    # G/(G-1) (n-1)/(n-K), with K = rank + the levels of the fixed effects
    # not nested in the clusters (less the redundant references), or + 1
    # when all are nested
    G = m[["G_cluster"]]
    nested = if (vcov_type_req == "hc1") n_fe_levels == n_total else xtx_fe_nested(conn, frame_sql, fe_int)
    nn = !nested
    K_x = m[["rank"]] + if (any(nn)) sum(n_fe_levels[nn]) - (sum(nn) - 1) else 1
    c_x = G / (G - 1) * (n_total - 1) / (n_total - K_x)
    sandwich = m[["vcov_cluster"]][kept, kept, drop = FALSE] / c_x
    if (vcov_type_req == "hc1") {
      scale = n_total / df_res
    } else {
      n_params = p_kept + df_fe
      if (ssc == "nested") {
        n_params = n_params - nested_fe_df(inputs)
      }
      scale = (G / (G - 1)) * ((n_total - 1) / (n_total - n_params))
    }
    vcov_mat = scale * sandwich
    dimnames(vcov_mat) = dimnames(bread)
    attr(vcov_mat, "type") = vcov_type_req
    if (vcov_type_req == "cluster") {
      attr(vcov_mat, "n_clusters") = G
    }
  }
  attr(vcov_mat, "rss") = rss
  attr(vcov_mat, "tss") = m[["tss_within"]]

  coeftable = gen_coeftable(betahat, vcov_mat, df_res)

  list(
    coeftable = coeftable,
    vcov = vcov_mat,
    fml = fml,
    yvar = yvar,
    xvars = standardize_coef_names(xvar_names_kept),
    collin.var = standardize_coef_names(collin_vars),
    fe = fe,
    weights = weights,
    query_string = frame_sql,
    nobs = 1L,
    nobs_orig = n_total,
    strategy = "xtx",
    compression_ratio_est = compression_ratio_est,
    df_residual = df_res,
    n_fe_levels = n_fe_levels
  )
}

# Whether each fixed effect is nested in the clusters (no level spans two
# clusters), on the rows of the frame, as xtx.fit decides it
xtx_fe_nested = function(conn, frame_sql, fe_cols) {
  vapply(fe_cols, function(f) {
    sql = glue(
      "SELECT COALESCE(MAX(c), 1) AS m FROM (SELECT COUNT(DISTINCT xtx_cl) AS c ",
      "FROM ({frame_sql}) AS t WHERE xtx_cl IS NOT NULL GROUP BY {f}) AS s"
    )
    dbGetQuery(conn, sql)[["m"]] == 1
  }, logical(1), USE.NAMES = FALSE)
}

# Drop the tables and views named xtx_* created since `before` (views first:
# they read the tables)
xtx_drop_new = function(conn, before) {
  new = setdiff(DBI::dbListTables(conn), before)
  new = new[startsWith(new, "xtx_")]
  if (!length(new)) {
    return(invisible())
  }
  views = tryCatch(
    dbGetQuery(conn, "SELECT view_name FROM duckdb_views() WHERE NOT internal")[["view_name"]],
    error = function(e) character(0)
  )
  for (v in intersect(new, views)) {
    tryCatch(dbExecute(conn, sprintf("DROP VIEW IF EXISTS %s", DBI::dbQuoteIdentifier(conn, v))), error = function(e) NULL)
  }
  for (tb in setdiff(new, views)) {
    tryCatch(dbExecute(conn, sprintf("DROP TABLE IF EXISTS %s", DBI::dbQuoteIdentifier(conn, tb))), error = function(e) NULL)
  }
  invisible()
}
