source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

dat <- hp_data(260L)
model <- list(
  y ~ s(x, k = 5) + offset(mean_offset),
  ~ s(z, k = 4) + offset(dispersion_offset)
)

# Select both smoothing parameters by leave-one-out cross-validation ------

# NCV evaluates the held-out log mass. QNCV uses its quadratic expansion.
# Each fit must select its own penalties and converge, but the two criteria
# need not have the same minimum. The separate NCV tests verify their values
# and gradients against independent deletion calculations.
for (criterion in c("NCV", "QNCV")) {
  cv_fit <- gam(
    model,
    data = dat,
    family = hyper_poissonls(),
    method = criterion
  )

  expect_identical(cv_fit$method, criterion, info = criterion)
  expect_identical(cv_fit$outer.info$conv, "full convergence", info = criterion)
  expect_length(cv_fit$sp, 2L, info = criterion)
  expect_true(all(is.finite(cv_fit$sp) & cv_fit$sp > 0), info = criterion)
  expect_true(all(is.finite(cv_fit$Vp)), info = criterion)
  expect_true(is.finite(cv_fit$gcv.ubre), info = criterion)
}
