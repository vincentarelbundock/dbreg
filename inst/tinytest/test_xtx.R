library(dbreg)
if (!requireNamespace("xtx.fit", quietly = TRUE)) exit_file("xtx.fit is not installed")
library(fixest)

# strategy = "xtx": exact FE estimates by xtx.fit, with dbreg's SE conventions,
# i.e. those of feols(fixef.rm = "none", ssc = ssc(K.fixef = "full")).
set.seed(7)
n = 3000L
dat = data.frame(
  fe1 = sample.int(150, n, TRUE), fe2 = sample.int(40, n, TRUE), fe3 = sample.int(6, n, TRUE),
  x1 = rnorm(n), x2 = rnorm(n), g = sample(letters[1:4], n, TRUE), w = runif(n, 0.2, 2)
)
dat$cl = dat$fe2 %% 12  # clusters with fe2 nested in them
dat$cl2 = sample.int(30, n, TRUE)  # clusters crossing all FE
dat$y = 0.5 * dat$x1 - dat$x2 + sin(dat$fe1) + cos(dat$fe2) + dat$fe3 / 5 + (dat$g == "b") + rnorm(n)
dat = dat[-sample.int(n, 300), ]  # unbalanced
ssc_full = ssc(K.fixef = "full")
tol = 1e-7

check = function(fml, info, dbreg_args = list(), feols_args = list()) {
  fit = do.call(dbreg, c(list(fml, data = dat, strategy = "xtx"), dbreg_args))
  if (is.null(feols_args[["ssc"]])) feols_args[["ssc"]] = ssc_full
  ref = suppressMessages(do.call(feols, c(list(fml, dat, fixef.rm = "none"), feols_args)))
  expect_equal(coef(fit), coef(ref), tolerance = tol, info = paste(info, "(coef)"))
  expect_equal(c(vcov(fit)), c(vcov(ref)[names(coef(fit)), names(coef(fit))]), tolerance = tol,
               info = paste(info, "(vcov)"))
  fit
}

fit = check(y ~ x1 + x2 | fe1 + fe2, "two-way iid", list(vcov = "iid"), list(vcov = "iid"))
expect_equal(fit$strategy, "xtx")
expect_equal(fit$nobs_orig, nrow(dat))
check(y ~ x1 + x2 | fe1 + fe2, "two-way weighted iid",
      list(weights = "w", vcov = "iid"), list(weights = ~w, vcov = "iid"))
check(y ~ x1 + x2 | fe1 + fe2 + fe3, "three-way iid", list(vcov = "iid"), list(vcov = "iid"))
check(y ~ x1 + x2 | fe1 + fe2, "hc1", list(vcov = "hc1"), list(vcov = "hetero"))
check(y ~ x1 + x2 | fe1 + fe2 + fe3, "weighted three-way hc1",
      list(weights = "w", vcov = "hc1"), list(weights = ~w, vcov = "hetero"))
check(y ~ x1 + x2 | fe1 + fe2, "cluster, crossing", list(vcov = ~cl2), list(vcov = ~cl2))
check(y ~ x1 + x2 | fe1 + fe2, "cluster, fe2 nested", list(vcov = ~cl), list(vcov = ~cl))
check(y ~ x1 + x2 | fe1 + fe2, "cluster on an FE", list(vcov = ~fe2), list(vcov = ~fe2))
check(y ~ x1 + x2 | fe1 + fe2, "cluster, ssc nested",
      list(vcov = ~cl, ssc = "nested"), list(vcov = ~cl, ssc = ssc(K.fixef = "nested")))
check(y ~ x1 + x2 | fe1 + fe2, "weighted cluster",
      list(weights = "w", vcov = ~cl2), list(weights = ~w, vcov = ~cl2))
check(y ~ x1 * g | fe1 + fe2, "factor and interaction", list(vcov = "iid"), list(vcov = "iid"))

# Same results as the demean strategy (alternating projections)
old = options(dbreg.ap_tol = 1e-12, dbreg.ap_max_iter = 2000L)
for (v in list("iid", "hc1", ~cl2)) {
  a = dbreg(y ~ x1 + x2 | fe1 + fe2 + fe3, data = dat, strategy = "xtx", vcov = v)
  b = dbreg(y ~ x1 + x2 | fe1 + fe2 + fe3, data = dat, strategy = "demean", vcov = v)
  expect_equal(a$coeftable, b$coeftable, tolerance = 1e-6, info = paste("xtx = demean:", format(v)))
  expect_equal(a$df_residual, b$df_residual)
  expect_equal(attr(a$vcov, "rss"), attr(b$vcov, "rss"), tolerance = 1e-8)
  expect_equal(attr(a$vcov, "tss"), attr(b$vcov, "tss"), tolerance = 1e-8)
}
options(old)

# Collinear regressor: dropped, as in demean
dat$x3 = 2 * dat$x1
fit = dbreg(y ~ x1 + x2 + x3 | fe1 + fe2, data = dat, strategy = "xtx")
expect_equal(names(coef(fit)), c("x1", "x2"))
expect_equal(fit$collin.var, "x3")

# Methods
fit = dbreg(y ~ x1 + x2 | fe1 + fe2, data = dat, strategy = "xtx")
expect_stdout(print(fit), "xtx")
expect_equal(
  predict(fit, newdata = dat[1:20, ]),
  predict(dbreg(y ~ x1 + x2 | fe1 + fe2, data = dat, strategy = "demean"), newdata = dat[1:20, ]),
  tolerance = 1e-6
)
expect_stdout(dbreg(y ~ x1 | fe1 + fe2, data = dat, strategy = "xtx", sql_only = TRUE), "SELECT")

# No FE: falls back to moments; temporary tables are dropped (hc1)
expect_warning(dbreg(y ~ x1, data = dat, strategy = "xtx"), "requires at least 1 FE")
con = DBI::dbConnect(duckdb::duckdb())
DBI::dbWriteTable(con, "dat", dat)
fit = dbreg(y ~ x1 + x2 | fe1 + fe2, conn = con, table = "dat", strategy = "xtx", vcov = "hc1")
expect_equal(DBI::dbListTables(con), "dat", info = "hc1 temp table dropped")
DBI::dbDisconnect(con, shutdown = TRUE)
