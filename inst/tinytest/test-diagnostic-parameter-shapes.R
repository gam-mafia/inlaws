source("helpers.R", local = TRUE)

# A single mean predictor can arrive as a vector or an n by 1 matrix.
# Compare both with the family's variance at a nondefault global parameter.
cases <- list(
  list(weibull, weibulls(), c(2.5, 1.5)),
  list(log_logistic, log_logisticls(), c(0.3, 0.1)),
  list(cgamma, cgammals(), c(0.4, 0.6)),
  list(clognormal, clognormalls(), c(0.5, 0.2))
)
for (case in cases) {
  theta <- case[[3L]]
  fixed <- case[[1L]](theta[1L])
  varying <- case[[2L]]
  mu <- c(1.25, 2.5)
  for (input in list(mu, cbind(mu), matrix(mu[1L]))) {
    d <- fixed$gratia_diagnostics(input, 1, 1, NULL, NULL)
    expect_numeric_equal(d$mean, input, 1e-12, info = fixed$family)
    expect_numeric_equal(d$variance, fixed$variance(as.numeric(input)),
                         1e-12, info = fixed$family)
  }

  # With two predictors the second column supplies row-specific parameters,
  # including for a single prediction row.
  expected <- c(fixed$variance(mu[1L]), case[[1L]](theta[2L])$variance(mu[2L]))
  for (i in list(1:2, 2L)) {
    pars <- cbind(mu, theta)[i, , drop = FALSE]
    d <- varying$gratia_diagnostics(pars, 1, 1, NULL, NULL)
    expect_numeric_equal(d$variance, expected[i], 1e-12, info = varying$family)
  }
}

# gratia supplies one-column matrices for draws of the fitted means.
if (requireNamespace("gratia", quietly = TRUE) &&
    "log_lik" %in% getNamespaceExports("gratia")) {
  set.seed(273)
  dat <- data.frame(x = runif(160))
  dat$y <- rweibull(nrow(dat), 3, exp(dat$x))
  for (f in list(weibull(), log_logistic())) {
    fit <- gam(y ~ x, data = dat, family = f, method = "REML")
    draws <- rbind(coef(fit), coef(fit) + 0.1)
    ll <- gratia::log_lik(fit, method = "user", draws = draws)
    expect_numeric_equal(sum(ll[1L, ]), logLik(fit), 1e-10, info = f$family)
    mu <- exp(drop(predict(fit, type = "lpmatrix") %*% draws[2L, ]))
    theta <- fit$family$getTheta(TRUE)
    expected <- if (f$family == "weibull") {
      dweibull(dat$y, theta, mu / gamma(1 + 1 / theta), log = TRUE)
    } else {
      location <- log(mu * sinpi(theta) / (pi * theta))
      dlogis(log(dat$y), location, theta, log = TRUE) - log(dat$y)
    }
    expect_numeric_equal(ll[2L, ], expected, 1e-10, info = f$family)
  }
}
