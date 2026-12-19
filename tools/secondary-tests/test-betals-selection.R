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

# Compare Newton and BFGS with constant precision and with two smooths.
for (model in list(list(y ~ s(x, k = 5), ~ 1), forms)) {
  reml <- gam(model, data = dat, family = fam, method = "REML")
  bfgs <- gam(
    model,
    data = dat,
    family = betals(),
    method = "REML",
    optimizer = c("outer", "bfgs")
  )
  check(bfgs, "REML")
  expect_identical(bfgs$optimizer, c("outer", "bfgs"))
  # With two smooths the precision fit is nearly linear, so very different
  # large penalties can give the same criterion and fitted coefficients.
  expect_numeric_equal(reml$gcv.ubre, bfgs$gcv.ubre, tolerance = 1e-5)
  expect_numeric_equal(coef(reml), coef(bfgs), tolerance = 0.001)
}

# A single smoothing parameter must retain its gradient dimension when
# gamma changes the contribution of the full-data predictions.
single <- list(y ~ s(x, k = 5) + offset(off1), ~ 1)
for (method in c("NCV", "QNCV")) {
  for (g in c(1, 1.3)) {
    fit <- gam(single, data = dat, family = betals(), method = method,
               nei = nei, gamma = g)
    check(fit, method)
    expect_identical(fit$family$qapprox, method == "QNCV")
    expect_length(fit$sp, 1L)
  }

  loo <- gam(forms, data = dat, family = betals(), method = method)
  check(loo, method)
  grouped <- gam(forms, data = dat, family = betals(), method = method, nei = nei)
  check(grouped, method)
}
