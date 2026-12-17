source("helpers.R", local = TRUE)

source("helpers-zipoisson.R", local = TRUE)

# Estimate both penalties by REML. Keep the fit for the null model
# and the comparison of predictions on the link and response scales.
reml <- check_zip_fit("REML")

# Hold the offsets fixed while independently maximizing the weighted null model.
null <- optim(
  c(1, -0.5),
  function(beta) {
    -sum(d$w * logmass(d$y, cbind(beta[1L] + d$a, beta[2L] + d$b)))
  },
  method = "BFGS",
  control = list(reltol = 1e-12)
)
expect_true(null$convergence == 0L)
expect_scaled_equal(
  reml$null.deviance,
  2 * (sum(d$w * sat) + null$value),
  tolerance = 1e-6
)

# Formula offsets must reach both predictors for new data and their uncertainties.
nd <- d[1:9, ]
pr <- predict(reml, nd, type = "response", se.fit = TRUE)
lp <- predict(reml, nd, type = "link", se.fit = TRUE)
expect_scaled_equal(
  pr$fit,
  cbind(exp(lp$fit[, 1L]), plogis(lp$fit[, 2L])),
  tolerance = 1e-6
)
expect_scaled_equal(
  pr$se.fit,
  lp$se.fit * cbind(pr$fit[, 1L], pr$fit[, 2L] * (1 - pr$fit[, 2L])),
  tolerance = 1e-6
)
nd$a <- nd$a + 0.7
nd$b <- nd$b - 0.4
expect_scaled_equal(
  predict(reml, nd, type = "link"),
  sweep(lp$fit, 2L, c(0.7, -0.4), "+"),
  tolerance = 1e-6
)
expect_identical(
  dim(predict(reml, nd[1L, , drop = FALSE], type = "response")),
  c(1L, 2L)
)

# Integer prior weights are equivalent to replicating observations with a fixed basis.
parametric <- list(y ~ x + offset(a), ~ z + offset(b))
weighted <- gam(
  parametric,
  data = d,
  family = zipoisson(),
  weights = w,
  method = "REML"
)
replicated <- gam(
  parametric,
  data = d[rep(seq_len(n), d$w), ],
  family = zipoisson(),
  method = "REML"
)
expect_scaled_equal(coef(weighted), coef(replicated), tolerance = 1e-5)
expect_scaled_equal(
  as.numeric(logLik(weighted)),
  as.numeric(logLik(replicated)),
  tolerance = 1e-6
)

# An overflowing fitted mean on a zero-weight row has no weighted residual contribution.
overflow <- d
overflow$a[5L] <- 1000
inactive <- gam(
  parametric,
  data = overflow,
  family = zipoisson(),
  weights = w,
  method = "REML"
)
expect_scaled_equal(coef(inactive), coef(weighted), tolerance = 1e-5)
expect_true(is.infinite(fitted(inactive)[5L, 1L]))
for (type in c("deviance", "pearson")) {
  r <- residuals(inactive, type)
  expect_true(r[5L] == 0, info = type)
  expect_scaled_equal(
    r,
    residuals(weighted, type),
    tolerance = 1e-5,
    info = type
  )
}

# Missing values in either predictor and the response preserve alignment.
d$z[2L] <- NA
d$y[3L] <- NA
incomplete <- gam(
  parametric,
  data = d,
  weights = w,
  family = zipoisson(),
  method = "REML",
  na.action = na.exclude
)
complete <- gam(
  parametric,
  data = d[-c(2, 3), ],
  weights = w,
  family = zipoisson(),
  method = "REML"
)
expect_scaled_equal(coef(incomplete), coef(complete), tolerance = 1e-5)
r <- residuals(incomplete, "response")
expect_identical(which(is.na(r)), c(2L, 3L))
expect_scaled_equal(
  r[-c(2, 3)],
  residuals(complete, "response"),
  tolerance = 1e-6
)

source("helpers-zipoisson-ncv.R", local = TRUE)

# Reconstruct the exact and quadratic held-out criteria at fixed
# smoothing parameters. Gamma inflates the change after deletion.
for (quad in c(FALSE, TRUE)) {
  fit <- fit_at(rho, score = "NCV", quad = quad)
  eta_cv <- attr(fit$NCV, "eta.cv")
  eta <- fit$linear.predictors[nei$d, , drop = FALSE]
  delta <- eta_cv - eta
  full <- logmass(d$y[nei$d], eta)
  if (quad) {
    # A directional Taylor approximation using independently evaluated masses.
    h <- 0.01
    minus <- logmass(d$y[nei$d], eta - h * delta)
    plus <- logmass(d$y[nei$d], eta + h * delta)
    change <- (plus - minus) / (2 * h) + (plus + minus - 2 * full) / (2 * h^2)
  } else {
    change <- logmass(d$y[nei$d], eta_cv) - full
  }
  expect_scaled_equal(
    as.numeric(fit$NCV),
    -sum(d$w[nei$d] * (full + gamma * change)),
    tolerance = 1e-8,
    info = paste("quad", quad)
  )
}
