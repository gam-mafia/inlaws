# Use a smooth log mean with an offset and scale 0.25. The log transform
# turns the response into a logistic variable with a known Jacobian.

loglik <- function(y, mu, s) {
  dlogis(log(y), log(mu * sinpi(s) / (pi * s)), s, log = TRUE) - log(y)
}
set.seed(27)
n <- 200L
d <- data.frame(
  x = runif(n),
  z = runif(n),
  o = runif(n, -0.1, 0.1),
  os = runif(n, -0.1, 0.1)
)
d$y <- log_logistic(0.25)$rd(exp(0.4 + sin(6 * d$x) + d$o))
form <- y ~ s(x, k = 6) + offset(o)
check <- function(f, method, fixed = FALSE) {
  expect_identical(f$method, method)
  expect_true(isTRUE(f$converged))
  expect_true(all(is.finite(coef(f))))
  expect_true(all(is.finite(f$gcv.ubre)))
  expect_true(f$family$n.theta == as.integer(!fixed))
  sc <- f$family$getTheta(TRUE)
  expect_true(sc > 0)
  expect_true(sc < 1)
  expect_numeric_equal(
    as.numeric(logLik(f)),
    sum(f$prior.weights * loglik(f$y, fitted(f), sc)),
    tolerance = 1e-6
  )
  expect_numeric_equal(
    f$deviance,
    sum(f$family$dev.resids(f$y, fitted(f), f$prior.weights)),
    tolerance = 1e-6
  )
  pr <- predict(f, type = "response", se.fit = TRUE)
  lp <- predict(f, se.fit = TRUE)
  expect_numeric_equal(pr$fit, exp(lp$fit), tolerance = 1e-5)
  expect_numeric_equal(pr$se.fit, pr$fit * lp$se.fit, tolerance = 1e-5)
  expect_true(all(is.finite(residuals(f))))
  expect_true(all(is.finite(residuals(f, type = "response"))))
}
