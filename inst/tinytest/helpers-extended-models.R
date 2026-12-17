# Use the same dispersion for data generation and for the fixed fits.
# Gamma uses reciprocal shape and log-normal uses the SD of log(Y).
# CMP with nu > 1 is underdispersed and GP-1 with phi > 1 is overdispersed.
extended_families <- list(
  cgamma = list(family = cgamma, theta = 0.4),
  clognormal = list(family = clognormal, theta = 0.5),
  cmp = list(family = cmp, theta = 1.5),
  gpoisson = list(family = gpoisson, theta = 2)
)

# A nonlinear log mean exercises smoothing parameter selection. The offset
# shifts the mean and the case weights multiply likelihood contributions.
extended_data <- function(name) {
  spec <- extended_families[[name]]
  # This GP-1 sample gives an interior dispersion estimate under NCV.
  set.seed(if (name == "gpoisson") 83 else 1843)
  n <- 96L
  dat <- data.frame(
    x = runif(n),
    mean_offset = runif(n, -0.2, 0.2),
    case_weight = rep(c(0.5, 1, 2, 1), length.out = n)
  )
  mu <- exp(0.5 + sin(6 * dat$x) + dat$mean_offset)
  family <- spec$family(spec$theta)
  y <- family$rd(mu, rep(1, n), 1)
  dat$y <- y

  if (name %in% c("cgamma", "clognormal")) {
    # Equal endpoints denote an exact observation. The second endpoint
    # encodes the censoring direction for observations beyond a threshold.
    group <- seq_len(n) %% 4L
    left <- group == 1L & y < 1
    right <- group == 2L & y > 2
    interval <- group == 3L
    dat$y <- cbind(y, y)
    dat$y[left, ] <- cbind(rep(1, sum(left)), rep(-Inf, sum(left)))
    dat$y[right, ] <- cbind(rep(2, sum(right)), rep(Inf, sum(right)))
    dat$y[interval, ] <- cbind(0.9 * y[interval], 1.1 * y[interval])

    # Require all four observation types in each censored sample.
    expect_true(any(left), info = paste(name, "left censoring"))
    expect_true(any(right), info = paste(name, "right censoring"))
    expect_true(any(interval), info = paste(name, "interval censoring"))
    expect_true(any(group == 0L), info = paste(name, "exact observations"))
  }
  dat
}

# Check the requested fitting method, convergence and the one smooth.
# The additional likelihood scale is always one, even when the family's
# dispersion parameter is estimated.
check_extended_fit <- function(fit, dat, method, theta, label) {
  expect_identical(fit$method, method, info = label)
  expect_true(isTRUE(fit$converged), info = label)
  if (!is.null(fit$outer.info$conv)) {
    expect_identical(fit$outer.info$conv, "full convergence", info = label)
  }
  expect_true(all(is.finite(coef(fit))), info = label)
  expect_true(all(is.finite(fit$Vp)), info = label)
  expect_length(fit$sp, 1L, info = label)
  expect_true(all(is.finite(fit$sp) & fit$sp > 0), info = label)
  expect_true(is.finite(fit$gcv.ubre), info = label)

  # A supplied theta must survive fitting unchanged. Otherwise the model
  # must estimate one positive dispersion parameter on its natural scale.
  dispersion <- fit$family$getTheta(TRUE)
  expect_true(is.finite(dispersion) && dispersion > 0, info = label)
  expect_equal(fit$family$n.theta, as.integer(is.null(theta)), info = label)
  if (!is.null(theta)) {
    expect_numeric_equal(dispersion, theta, tolerance = 1e-6, info = label)
  }

  # The response prediction is the arithmetic mean, including the offset.
  prediction <- predict(fit, type = "response", se.fit = TRUE)
  expect_numeric_equal(
    prediction$fit, fitted(fit), tolerance = 1e-6, info = label
  )
  expect_numeric_equal(
    prediction$fit, exp(predict(fit, type = "link")),
    tolerance = 1e-6,
    info = label
  )
  expect_true(all(is.finite(prediction$se.fit)), info = label)
  expect_true(all(prediction$se.fit >= 0), info = label)

  # Recompute the weighted deviance and likelihood from the fitted family.
  # Its aic() callback returns minus twice the log likelihood at scale one.
  deviance <- fit$family$dev.resids(dat$y, fitted(fit), dat$case_weight)
  expect_numeric_equal(
    fit$deviance, sum(deviance), tolerance = 1e-6, info = label
  )
  log_likelihood <- -fit$family$aic(
    dat$y, fitted(fit), wt = dat$case_weight, dev = 0
  ) / 2
  reported <- logLik(fit)
  expect_numeric_equal(reported, log_likelihood, tolerance = 1e-6, info = label)
  expect_numeric_equal(
    AIC(fit), -2 * log_likelihood + 2 * attr(reported, "df"),
    tolerance = 1e-6,
    info = label
  )
}
