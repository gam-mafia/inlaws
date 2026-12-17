source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

source(
  system.file(
    "tinytest",
    "helpers-ordinal-ratios.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Recompute leave-one-out scores using the independent stopping law.
# For QNCV approximate the change along the deletion step to second order.
for (method in c("NCV", "QNCV")) {
  fit <- fit_stopping(method)
  eta_fit <- fit$linear.predictors
  p <- ordinal_prob(eta_fit, "cloglog", "stopping", TRUE)
  rows <- cbind(seq_len(nrow(p)), stopping_data$y[used])
  expect_identical(fit$family$qapprox, method == "QNCV", info = method)
  held <- attr(fit$gcv.ubre, "eta.cv")
  expect_identical(dim(held), dim(eta_fit), info = method)
  score <- function(step) {
    prediction <- ordinal_prob(
      eta_fit + step * (held - eta_fit),
      "cloglog",
      "stopping",
      TRUE
    )
    -sum(stopping_data$w[used] * log(prediction[rows]))
  }
  expected <- if (method == "NCV") {
    score(1)
  } else {
    h <- 0.01
    s <- vapply((-2:2) * h, score, numeric(1L))
    s[3L] +
      sum(s * c(1, -8, 0, 8, -1)) / (12 * h) +
      sum(s * c(-1, 16, -30, 16, -1)) / (24 * h^2)
  }
  expect_numeric_equal(fit$gcv.ubre, expected, tolerance = 5e-07, info = method)
}

# The continuation model uses a symmetric probit link. Let both location
# and discrimination vary smoothly and estimate both smoothing parameters.
ds <- continuation_data()
smooths <- list(y ~ s(x, k = 6) + offset(a), ~1, ~ 0 + s(z, k = 5))
for (method in c("REML", "NCV", "QNCV")) {
  fit <- gam(
    smooths,
    data = ds,
    method = method,
    family = continuation_ratio(3, "probit", discrimination = TRUE)
  )
  expect_identical(fit$method, method, info = method)
  expect_length(fit$sp, 2L, info = method)
  expect_true(all(is.finite(fit$sp) & fit$sp > 0), info = method)
  expect_identical(fit$outer.info$conv, "full convergence", info = method)
}
