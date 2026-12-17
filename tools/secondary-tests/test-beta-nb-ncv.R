source(
  system.file(
    "tinytest",
    "helpers-beta-nb.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Compare the full and quadratic deletion scores along the change in
# all three linear predictors. The QNCV score should differ from NCV.
for (method in c("NCV", "QNCV")) {
  fit <- fit_model(method)
  expect_identical(fit$family$qapprox, method == "QNCV", info = method)
  expect_true(is.finite(fit$NCV), info = method)
  # Check both scores against the Stan likelihood along the deletion step.
  eta <- fit$linear.predictors
  delta <- attr(fit$gcv.ubre, "eta.cv") - eta
  score <- function(t) {
    p <- to_stan(exp(eta + t * delta))
    -sum(dat$w * stan_log_mass(dat$y, p[, 1L], p[, 2L], p[, 3L]))
  }
  exact <- score(1)
  optimized <- as.numeric(fit$gcv.ubre)
  if (method == "NCV") {
    expect_close(optimized, exact, 1e-10, info = method)
  } else {
    h <- 0.01
    s <- vapply((-2:2) * h, score, numeric(1))
    first <- sum(s * c(1, -8, 0, 8, -1)) / (12 * h)
    second <- sum(s * c(-1, 16, -30, 16, -1)) / (12 * h^2)
    expect_true(
      abs(optimized - (s[3L] + first + second / 2)) < 2e-05,
      info = method
    )
    expect_true(abs(optimized - exact) > 5e-05, info = method)
  }
}
