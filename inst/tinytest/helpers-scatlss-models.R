# Generate a scaled t response. A smooth models location and linear terms
# model scale and degrees of freedom. Each predictor has its own offset.

set.seed(46)
n <- 600L
d <- data.frame(
  x = runif(n),
  z = runif(n),
  a = runif(n, -0.1, 0.1),
  b = runif(n, -0.1, 0.1),
  c = runif(n, -0.1, 0.1)
)
f <- scatlss()
d$y <- f$rd(cbind(
  sin(6 * d$x) + d$a,
  exp(-0.5 + 0.2 * d$z + d$b),
  3 + exp(0.3 + d$x + d$c)
))
form <- list(y ~ s(x, k = 6) + offset(a), ~ z + offset(b), ~ x + offset(c))
complete_data <- d
check <- function(fit, method) {
  expect_identical(fit$method, method)
  expect_identical(fit$outer.info$conv, "full convergence")
  expect_true(all(is.finite(coef(fit))))
  expect_true(is.finite(fit$gcv.ubre))
  expect_identical(dim(fitted(fit)), c(n, 3L))
  expect_true(all(fitted(fit)[, 2] > 0))
  expect_true(all(fitted(fit)[, 3] >= 3))
  expect_identical(colnames(fitted(fit)), c("mu", "sigma", "nu"))
  expect_true(all(is.finite(fit$Vp)))
  expect_true(all(is.finite(fit$Ve)))
  if (method %in% c("NCV", "QNCV")) {
    expect_identical(fit$optimizer, c("outer", "bfgs"))
  }
  p <- predict(fit, type = "response", se.fit = TRUE)
  l <- predict(fit, type = "link", se.fit = TRUE)
  expect_numeric_equal(p$fit, fitted(fit), tolerance = 1e-5)
  expect_numeric_equal(
    p$fit,
    cbind(l$fit[, 1], exp(l$fit[, 2]), 3 + exp(l$fit[, 3])),
    tolerance = 1e-5
  )
  expect_numeric_equal(
    p$se.fit,
    l$se.fit * cbind(1, exp(l$fit[, 2]), exp(l$fit[, 3])),
    tolerance = 1e-5
  )
  expect_numeric_equal(
    logLik(fit),
    sum(
      fit$prior.weights *
        (dt((fit$y - p$fit[, 1]) / p$fit[, 2], p$fit[, 3], log = TRUE) -
          log(p$fit[, 2]))
    ),
    tolerance = 1e-8
  )
  expect_numeric_equal(
    AIC(fit),
    -2 * as.numeric(logLik(fit)) + 2 * attr(logLik(fit), "df"),
    tolerance = 1e-5
  )
  dist <- fit$family$gratia_diagnostics(
    p$fit,
    fit$prior.weights,
    1,
    fit$y,
    l$fit
  )
  expect_numeric_equal(
    residuals(fit, type = "response"),
    fit$y - dist$mean,
    tolerance = 1e-5
  )
  expect_numeric_equal(
    residuals(fit, type = "pearson"),
    (fit$y - dist$mean) * sqrt(fit$prior.weights / dist$variance),
    tolerance = 1e-5
  )
  expect_true(all(is.finite(residuals(fit))))
  expect_true(is.finite(summary(fit)$dev.expl))
}
