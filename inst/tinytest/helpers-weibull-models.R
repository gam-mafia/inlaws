# For each fitting route use the base Weibull density at the implied scale.
# The family models the mean, so scale is mu divided by Gamma(1 + 1/k).

reference <- function(y, mu, k) {
  dweibull(y, k, mu / gamma(1 + 1 / k), log = TRUE)
}
check <- function(
  g,
  method,
  optimizer,
  general = TRUE,
  report_optimizer = TRUE
) {
  expect_identical(g$method, method)
  expect_true(is.finite(g$gcv.ubre))
  expect_true(all(is.finite(coef(g))))
  expect_true(all(is.finite(g$Vp)))
  expect_true(g$sig2 == 1)
  expect_true(is.finite(g$null.deviance))
  if (report_optimizer) {
    expect_identical(g$optimizer, optimizer)
  }
  if (identical(optimizer, "EFS")) {
    expect_true(isTRUE(g$outer.info$converged))
  } else if (length(g$outer.info[["conv"]])) {
    expect_identical(g$outer.info$conv, "full convergence")
  }
  fit <- fitted(g)
  mu <- if (general) fit[, 1L] else fit
  k <- if (general) fit[, 2L] else g$family$getTheta(TRUE)
  expect_numeric_equal(
    logLik(g),
    sum(g$prior.weights * reference(g$y, mu, k)),
    tolerance = 1e-7
  )
  expect_numeric_equal(
    g$deviance,
    sum(residuals(g, "deviance")^2),
    tolerance = 1e-7
  )
  expect_numeric_equal(residuals(g, "response"), g$y - mu, tolerance = 1e-7)
  variance <- mu^2 * (gamma(1 + 2 / k) / gamma(1 + 1 / k)^2 - 1)
  expect_numeric_equal(
    residuals(g, "pearson"),
    (g$y - mu) * sqrt(g$prior.weights / variance),
    tolerance = 1e-7
  )
  lp <- predict(g, se.fit = TRUE)
  rp <- predict(g, type = "response", se.fit = TRUE)
  expect_numeric_equal(rp$fit, exp(lp$fit), tolerance = 1e-7)
  expect_numeric_equal(rp$fit, fit, tolerance = 1e-7)
  expect_numeric_equal(rp$se.fit, rp$fit * lp$se.fit, tolerance = 1e-7)
}
form <- y ~ s(x, k = 6) + offset(a)
eval_weibull <- getFromNamespace(".weibull_eval", "inlaws")

# Extended family routes and fitted shape state.
set.seed(81)
n <- 240L
d <- data.frame(
  x = runif(n),
  a = runif(n, -0.15, 0.15),
  w = rep(c(0, 0.75, 1, 1.25), length.out = n)
)
d$y <- weibull(1.6)$rd(exp(0.4 + sin(6 * d$x) + d$a))
