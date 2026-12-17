source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)
source(
  system.file(
    "tinytest",
    "helpers-log-logisticls.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Newton and BFGS should agree. Then select smoothing parameters with
# singleton deletions and with four-row deletions in reverse order.
reml <- gam(forms, data = dat, family = fam, method = "REML")
check(reml, "REML")
bfgs <- gam(
  forms,
  data = dat,
  family = log_logisticls(),
  method = "REML",
  optimizer = c("outer", "bfgs")
)
check(bfgs, "REML")
expect_numeric_equal(coef(reml), coef(bfgs), tolerance = 0.001)
loo <- gam(forms, data = dat, family = log_logisticls(), method = "NCV")
check(loo, "NCV")
grouped <- gam(
  forms,
  data = dat,
  family = log_logisticls(),
  method = "NCV",
  nei = nei
)
check(grouped, "NCV")
