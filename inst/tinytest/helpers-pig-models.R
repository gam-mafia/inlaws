# A smooth log mean and a nonzero offset exercise both the likelihood and
# the transformation of fitted values. The simulation uses dispersion 0.6.

pmf <- getFromNamespace(".pig_logpmf", "inlaws")
set.seed(912)
n <- 180L
d <- data.frame(x = runif(n), o = runif(n, -0.2, 0.2))
d$mu <- exp(0.3 + sin(2 * pi * d$x) + d$o)
d$y <- pig(0.6)$rd(d$mu)
form <- y ~ s(x, k = 6) + offset(o)
check <- function(f, method, fixed = FALSE) {
  expect_identical(f$method, method)
  expect_true(isTRUE(f$converged))
  expect_true(all(is.finite(coef(f))))
  expect_true(all(is.finite(f$Vp)))
  expect_true(all(is.finite(f$sp)))
  expect_true(all(f$sp > 0))
  expect_true(all(is.finite(f$gcv.ubre)))
  expect_true(is.finite(f$family$getTheta(TRUE)))
  expect_true(f$family$getTheta(TRUE) > 0)
  expect_true(f$family$n.theta == if (fixed) 0L else 1L)
  if (fixed) {
    expect_max_error(f$family$getTheta(TRUE), 0.6, tolerance = 1e-5)
  }
  pr <- predict(f, type = "response", se.fit = TRUE)
  expect_max_error(pr$fit, fitted(f), tolerance = 1e-5)
  expect_max_error(pr$fit, exp(predict(f, type = "link")), tolerance = 1e-5)
  expect_true(all(is.finite(pr$se.fit)))
  expect_true(all(pr$se.fit >= 0))
  expect_max_error(
    f$deviance,
    sum(residuals(f, "deviance")^2),
    tolerance = 1e-5
  )
  expect_max_error(
    as.numeric(logLik(f)),
    sum(pmf(d$y, fitted(f), f$family$getTheta())),
    tolerance = 1e-6
  )
  expect_max_error(
    AIC(f),
    -2 * as.numeric(logLik(f)) + 2 * attr(logLik(f), "df"),
    tolerance = 1e-5
  )
}
