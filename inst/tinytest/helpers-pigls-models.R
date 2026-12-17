# Simulate separate smooths and offsets for the log mean and log dispersion.
# Check the fitted likelihood, AIC and standard errors on both scales.

pmf <- getFromNamespace(".pig_logpmf", "inlaws")
set.seed(721)
n <- 800L
d <- data.frame(
  x = runif(n),
  z = runif(n),
  a = runif(n, -0.15, 0.15),
  b = runif(n, -0.15, 0.15)
)
mu <- exp(0.8 + 0.7 * sin(2 * pi * d$x) + d$a)
theta <- exp(-0.5 + 1.2 * (d$z - 0.5) + d$b)
d$y <- pigls()$rd(cbind(mu, theta))
form <- list(y ~ s(x, k = 6) + offset(a), ~ s(z, k = 4) + offset(b))
check <- function(f, method) {
  expect_identical(f$method, method)
  expect_identical(f$outer.info$conv, "full convergence")
  expect_true(all(is.finite(coef(f))))
  expect_true(all(is.finite(f$Vp)))
  expect_true(all(is.finite(f$sp)))
  expect_true(all(f$sp > 0))
  expect_identical(colnames(fitted(f)), c("mu", "theta"))
  expect_true(all(fitted(f) > 0))
  pr <- predict(f, type = "response", se.fit = TRUE)
  lp <- predict(f, type = "link", se.fit = TRUE)
  expect_scaled_equal(pr$fit, fitted(f), tolerance = 1e-5)
  expect_scaled_equal(pr$fit, exp(lp$fit), tolerance = 1e-5)
  expect_scaled_equal(pr$se.fit, pr$fit * lp$se.fit, tolerance = 1e-5)
  expect_scaled_equal(
    as.numeric(logLik(f)),
    sum(pmf(d$y, pr$fit[, 1], lp$fit[, 2])),
    tolerance = 1e-5
  )
  expect_scaled_equal(
    AIC(f),
    -2 * as.numeric(logLik(f)) + 2 * attr(logLik(f), "df"),
    tolerance = 1e-5
  )
  expect_scaled_equal(
    f$deviance,
    sum(residuals(f, "deviance")^2),
    tolerance = 1e-5
  )
}
