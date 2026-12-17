# Smooth log scale with an offset and nonuniform weights. Holding the
# shape and bulk parameter constant leaves one penalty to estimate.
f <- egpdlss()
set.seed(1203)
d <- data.frame(x = runif(400))
d$y <- f$rd(cbind(exp(2 * d$x - d$x^2), 0.15, 1.4))
d$o <- 0.04 * sin(5 * d$x)
d$w <- rep(c(0.5, 1.5, 1, 1), 100)
form <- list(y ~ s(x, k = 6) + offset(o), ~1, ~1)

# Compare response predictions and their delta-method standard errors
# with the inverse links applied separately to each predictor.
check_fit <- function(b, data = d) {
  expect_true(length(b$sp) > 0L)
  expect_true(all(is.finite(b$sp)))
  expect_true(all(b$sp > 0))
  expect_true(all(is.finite(coef(b))))
  expect_true(is.finite(b$gcv.ubre))
  expect_identical(colnames(fitted(b)), c("scale", "shape", "kappa"))
  pr <- predict(b, type = "response", se.fit = TRUE)
  lp <- predict(b, type = "link", se.fit = TRUE)
  expect_numeric_equal(pr$fit, fitted(b), tolerance = 1e-7)
  for (j in 1:3) {
    expect_numeric_equal(
      pr$fit[, j],
      f$linfo[[j]]$linkinv(lp$fit[, j]),
      tolerance = 1e-7,
      info = paste("predictor", j)
    )
    expect_numeric_equal(
      pr$se.fit[, j],
      f$linfo[[j]]$mu.eta(lp$fit[, j]) * lp$se.fit[, j],
      tolerance = 1e-7,
      info = paste("predictor", j)
    )
  }
  expect_numeric_equal(
    logLik(b),
    f$ll(data$y, NULL, NULL, data$w, f, eta = lp$fit)$l,
    tolerance = 1e-7
  )
}
