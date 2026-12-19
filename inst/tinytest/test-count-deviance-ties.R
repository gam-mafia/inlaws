source("helpers.R", local = TRUE)

# At size one the positive counts follow a truncated geometric. These
# weights make both scores zero at the supplied intercepts. The complete
# mean equals 1, but the observation at 1 has positive deviance.
for (hurdle in c(TRUE, FALSE)) {
  if (hurdle) {
    # Positive mean 2 and mean harmonic number 2 log(2).
    x <- (1.5 - 2 * log(2)) * 12 / 5
    d <- data.frame(y = c(0, 1, 2, 4), w = c(1, 2 * x, 1 - 3 * x, x))
    start <- c(0, 0, 0)
    ratio <- 4 # saturated probability 1, fitted probability 1/4
  } else {
    h3 <- sum(1 / (1:3))
    h7 <- sum(1 / (1:7))
    x <- (h3 - 1.5 * log(3)) / (3 * h3 - 2 - h7)
    d <- data.frame(y = c(0, 1, 3, 7), w = c(2, 2 * x, 1 - 3 * x, x))
    start <- c(log(2), 0, 0)
    ratio <- 9 / 4 # saturated probability 1/4, fitted probability 1/9
  }
  fam <- if (hurdle) zanb() else zinb()
  fit <- gam(list(y ~ 1, ~ 1, ~ 1), family = fam, data = d, weights = w,
             method = "REML", start = start)
  expect_numeric_equal(coef(fit), start, 1e-8)
  expect_numeric_equal(residuals(fit)[2]^2, 2 * d$w[2] * log(ratio), 1e-8)
  expect_numeric_equal(deviance(fit), fit$null.deviance, 1e-7)
  expect_numeric_equal(summary(fit)$dev.expl, 0, 1e-7)
  # Also check the sign for a tie without any fitting roundoff.
  obj <- list(family = fam, y = 1, prior.weights = 1,
              fitted.values = cbind(if (hurdle) 1 else 2, 0.5, 1))
  expect_numeric_equal(fam$residuals(obj), sqrt(2 * log(ratio)), 1e-12)
}

# In the Poisson inverse Gaussian the saturating mean can differ from y.
obj <- list(family = pigls(), y = 1, fitted.values = cbind(1, 1), prior.weights = 1)
dev <- pig(1)$dev.resids(1, 1, 1)
expect_true(dev > 0)
expect_numeric_equal(obj$family$residuals(obj), sqrt(dev), 1e-10)
