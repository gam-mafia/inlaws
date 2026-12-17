# Simulate a smooth Poisson intensity and a separate smooth probability
# of structural zeros. Offsets and integer weights affect both predictors.
logmass <- function(y, eta) {
  lambda <- exp(eta[, 1L])
  pi <- plogis(eta[, 2L])
  pmf <- (1 - pi) * dpois(y, lambda)
  log(pmf + (y == 0) * pi)
}

set.seed(687)
n <- 480L
d <- data.frame(
  x = runif(n),
  z = runif(n),
  a = runif(n, -0.2, 0.2),
  b = runif(n, -0.2, 0.2),
  w = rep(c(1, 2, 1, 3), length.out = n)
)
lambda <- exp(1.2 + 0.7 * sin(2 * pi * d$x) + d$a)
zero <- plogis(-0.55 + 1.4 * cos(2 * pi * d$z) + d$b)
d$y <- rpois(n, lambda) * rbinom(n, 1L, 1 - zero)
d$w[5L] <- 0
form <- list(y ~ s(x, k = 6) + offset(a), ~ s(z, k = 6) + offset(b))
sat <- dpois(d$y, d$y, log = TRUE)

# Check each selection method against the independent mixture mass.
# Both components contribute to the marginal mean and variance.
check_zip_fit <- function(method) {
  fit <- gam(form, family = zipoisson(), data = d, weights = w, method = method)
  expect_identical(fit$method, method, info = method)
  expect_true(fit$outer.info$conv == "full convergence", info = method)
  expect_length(fit$sp, 2L, info = method)
  expect_true(all(is.finite(fit$sp)), info = method)
  expect_true(all(fit$sp > 0), info = method)
  expect_true(is.finite(fit$gcv.ubre), info = method)
  expect_true(all(is.finite(vcov(fit))), info = method)
  if (method != "REML") {
    expect_identical(fit$family$qapprox, method == "QNCV", info = method)
    expect_true(is.finite(fit$NCV), info = method)
  }

  eta <- predict(fit, type = "link")
  pars <- fitted(fit)
  expect_identical(colnames(pars), c("lambda", "pi"), info = method)
  expect_scaled_equal(
    pars,
    cbind(exp(eta[, 1L]), plogis(eta[, 2L])),
    tolerance = 1e-6,
    info = method
  )
  expect_scaled_equal(
    pars,
    predict(fit, type = "response"),
    tolerance = 1e-6,
    info = method
  )
  expected <- pars[, 1L] * (1 - pars[, 2L])
  variance <- expected * (1 + pars[, 2L] * pars[, 1L])
  ll <- logmass(d$y, eta)
  expect_scaled_equal(
    as.numeric(logLik(fit)),
    sum(d$w * ll),
    tolerance = 1e-6,
    info = method
  )
  expect_scaled_equal(
    residuals(fit, "response"),
    d$y - expected,
    tolerance = 1e-6,
    info = method
  )
  expect_scaled_equal(
    residuals(fit, "pearson"),
    sqrt(d$w / variance) * (d$y - expected),
    tolerance = 1e-6,
    info = method
  )
  expect_scaled_equal(
    residuals(fit, "scaled.pearson"),
    residuals(fit, "pearson"),
    tolerance = 1e-6,
    info = method
  )
  dev <- ifelse(d$y < expected, -1, 1) * sqrt(2 * d$w * (sat - ll))
  expect_scaled_equal(
    residuals(fit, "deviance"),
    dev,
    tolerance = 1e-6,
    info = method
  )
  expect_scaled_equal(fit$deviance, sum(dev^2), tolerance = 1e-6, info = method)
  fit
}
