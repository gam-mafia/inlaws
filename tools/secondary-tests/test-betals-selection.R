source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

source(
  system.file(
    "tinytest",
    "helpers-betals.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Compare Newton and BFGS on the same pair of smooths, then check
# NCV with single-observation and grouped deletion.
reml <- gam(forms, data = dat, family = fam, method = "REML")
bfgs <- gam(
  forms,
  data = dat,
  family = betals(),
  method = "REML",
  optimizer = c("outer", "bfgs")
)
check(bfgs, "REML")
expect_numeric_equal(coef(reml), coef(bfgs), tolerance = 0.001)
loo <- gam(forms, data = dat, family = betals(), method = "NCV")
check(loo, "NCV")
grouped <- gam(forms, data = dat, family = betals(), method = "NCV", nei = nei)
check(grouped, "NCV")
