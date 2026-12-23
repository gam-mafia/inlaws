source("helpers.R", local = TRUE)
source("helpers-zinb.R", local = TRUE)

prediction <- getFromNamespace(".zinb_prediction", "inlaws")
columns <- c("mu", "p", "theta", "mean", "variance", "p0")

# Preserve the shape of the result, including one-row prediction matrices.
expect_prediction <- function(actual, expected, tolerance = 1e-7, info) {
  expect_identical(dim(actual), dim(expected), info = info)
  expect_scaled_equal(actual, expected, tolerance, info = info)
}

# Differentiate all six response columns once per coefficient. The same
# Jacobian works with conditional and unconditional coefficient covariance.
prediction_gradient <- function(predict_at, beta, n, h = 1e-5) {
  gradient <- array(0, c(n, length(columns), length(beta)))
  for (j in seq_along(beta)) {
    step <- numeric(length(beta))
    step[j] <- h
    gradient[, , j] <- (
      predict_at(beta + step) - predict_at(beta - step)
    ) / (2 * h)
  }
  gradient
}

standard_errors <- function(gradient, covariance) {
  sqrt(rowSums((gradient %*% covariance) * gradient))
}

# These families rely on the default mgcv prediction method. The censored
# generalised gamma needs its own transformation of the linear predictors.
defaults <- list(
  beta_binomial, betals, cgamma, cgammals, clognormal, clognormalls,
  cmp, gpoisson, log_logistic, log_logisticls, nbls, pig
)
expect_true(all(vapply(defaults, function(f) is.null(f()$predict), logical(1))))
expect_true(is.function(cgen_gammalss()$predict))

for (name in names(zinb_families)) {
  family <- zinb_families[[name]]()
  hurdle <- name == "hurdle"

  # Recover the three marginal responses by summing the negative binomial
  # mass directly. This checks predictions independently of residuals.
  for (case in list(c(0.001, 0.3, 0.1), c(3, 0.7, 2), c(20, 0.9, 10))) {
    label <- paste(name, "mu", case[1])
    eta <- matrix(c(log(case[1]), qlogis(case[2]), log(case[3])), 1)
    result <- prediction(eta, hurdle)
    counts <- 0:5000
    mass <- zinb_mass(counts, case[1], case[2], case[3], hurdle)
    average <- sum(counts * mass)
    target <- c(average, sum((counts - average)^2 * mass), mass[1])
    expect_prediction(result$fit[1, 4:6], target, info = label)
    expect_identical(colnames(result$fit), columns, info = label)
    expect_prediction(
      family$predict(family, eta = eta)$fit, result$fit, info = label
    )
  }

  # Evaluate the gradient at extreme logits and sizes and on both sides
  # of the small-mean expansion. Vary one linear predictor at a time.
  eta <- as.matrix(expand.grid(
    log_mu = c(-12, log(0.00999), log(0.01001), 0, 3),
    logit = c(-25, -0.3, 25),
    log_theta = c(-3, 0, 20)
  ))
  result <- prediction(eta, hurdle)
  for (j in 1:3) {
    step <- matrix(0, nrow(eta), ncol(eta))
    step[, j] <- 1e-5
    plus <- prediction(eta + step, hurdle)$fit
    minus <- prediction(eta - step, hurdle)$fit
    expect_prediction(
      result$gradient[, , j], (plus - minus) / 2e-5, 2e-6,
      info = paste(name, "gradient", colnames(eta)[j])
    )
  }

  if (hurdle) {
    # As mu approaches zero, a positive count concentrates at one. Thus
    # the marginal distribution approaches Bernoulli(p).
    tiny <- matrix(c(log(1e-16), qlogis(0.3), log(2)), 1)
    result <- prediction(tiny, TRUE)
    expect_prediction(result$fit[1, 4:6], c(0.3, 0.21, 0.7), 1e-14, info = name)

    # At p near one, the positive variance mu * (1 + 1/theta) / 2 remains
    # visible alongside the tiny probability of a zero.
    tiny[1, 2] <- 40
    result <- prediction(tiny, TRUE)
    dist <- zanb()$gratia_diagnostics(result$fit[, 1:3, drop = FALSE], 1, 1, 1, tiny)
    expect_prediction(dist$variance / result$fit[1, 5], 1, 1e-13, info = name)
    # At size one the positive component is a shifted geometric variate.
    # Use relative errors since a zero variance would pass an absolute check.
    pars <- cbind(1e-18, 1, 1)
    dist <- zanb()$gratia_diagnostics(pars, 1, 1, 1, NULL)
    expect_prediction(dist$variance / 1e-18, 1, 1e-13, info = name)
    held <- list(family = zanb(), fitted.values = pars, y = 2,
                 prior.weights = 1, linear.predictors = matrix(0, 1, 3))
    expect_prediction(held$family$residuals(held, "pearson") / 1e9, 1, 1e-13, info = name)
    expect_prediction(
      result$fit[1, 5] / (7.5e-17 + plogis(-40)), 1, 1e-13, info = name
    )
    expect_prediction(result$gradient[1, 4, 1] / 7.5e-17, 1, 1e-13, info = name)
    expect_prediction(
      result$gradient[1, 4, 3] / -2.5e-17, 1, 1e-13, info = name
    )

    # The same limit must remain finite even when mu / theta underflows.
    tiny[1, c(1, 3)] <- c(log(1e-200), log(1e200))
    expect_true(all(is.finite(prediction(tiny, TRUE)$fit)), info = name)
  }

  # A very large size gives the corresponding Poisson moments. Even when
  # p rounds to one, the derivative of the inverse logit is still positive.
  eta <- rbind(c(log(2), qlogis(0.7), log(1e12)), c(0, -40, 0), c(0, 40, 0))
  result <- prediction(eta, hurdle)
  normaliser <- if (hurdle) -expm1(-2) else 1
  average <- 0.7 * 2 / normaliser
  variance <- 0.7 * (2 + 4) / normaliser - average^2
  zero <- if (hurdle) 0.3 else 0.3 + 0.7 * exp(-2)
  expect_prediction(
    result$fit[1, 4:6], c(average, variance, zero), 1e-11, info = name
  )
  expect_true(all(is.finite(result$gradient)), info = name)
  expect_true(result$gradient[3, 2, 2] > 0, info = name)

  # Synthetic design with the second coefficient in all three predictors.
  # Each response standard error must include cross-covariance terms.
  design <- cbind(1, c(-0.5, 0.3, 0.8), c(0.2, -0.4, 0.1), 1)
  attr(design, "lpi") <- list(1:2, 2:3, c(2L, 4L))
  beta <- c(0.4, 0.2, -0.3, 0.7)
  offsets <- list(c(0.1, -0.2, 0.05), 0.15, c(-0.1, 0.1, 0.2))
  A <- matrix(c(
    1, 0.4, -0.3, 0.2,
    0.2, 1, 0.5, -0.4,
    -0.1, 0.3, 1, 0.2,
    0.4, -0.2, 0.3, 1
  ), 4)
  V <- crossprod(A) / 20
  response <- family$predict(
    family, TRUE, X = design, beta = beta, off = offsets, Vb = V
  )
  expect_identical(colnames(response$se.fit), columns, info = name)
  predict_at <- function(b) {
    family$predict(family, X = design, beta = b, off = offsets)$fit
  }
  gradient <- prediction_gradient(predict_at, beta, nrow(design))
  for (k in seq_along(columns)) {
    expect_prediction(
      response$se.fit[, k], standard_errors(gradient[, k, ], V), 2e-7,
      info = paste(name, "shared design", columns[k])
    )
  }
}

# Predictions from fitted models ------------------------------------------

# Perturb the fitted coefficients while leaving the basis and offsets alone.
fitted_gradient <- function(fit, new_data) {
  predict_at <- function(beta) {
    fit$coefficients <- beta
    predict(fit, new_data, type = "response")
  }
  prediction_gradient(predict_at, coef(fit), nrow(new_data))
}

set.seed(180)
dat <- data.frame(x = runif(300, -1, 1), z = runif(300, -1, 1))
dat$o1 <- 0.1 * dat$x
dat$o2 <- -0.2 * dat$z
dat$o3 <- 0.1 * dat$z
for (name in names(zinb_families)) {
  family <- zinb_families[[name]]()
  hurdle <- name == "hurdle"
  dat$y <- family$rd(cbind(
    exp(0.7 + dat$x), plogis(0.8 + 0.2 * dat$z), exp(1 + 0.2 * dat$z)
  ))

  # The probability and size now share covariate z but have separate
  # coefficients. Predict unordered rows with all offsets and no response.
  fit <- gam(
    list(y ~ s(x, k = 5) + offset(o1), ~ z + offset(o2), ~ z + offset(o3)),
    data = dat, family = family, method = "REML"
  )
  new_data <- dat[c(7, 2, 9, 1, 3), setdiff(names(dat), "y")]
  response <- predict(fit, new_data, type = "response", se.fit = TRUE)
  eta <- predict(fit, new_data, type = "link")
  parameters <- cbind(exp(eta[, 1]), plogis(eta[, 2]), exp(eta[, 3]))
  expect_prediction(response$fit, prediction(eta, hurdle)$fit, info = name)
  expect_prediction(response$fit[, 1:3], parameters, info = name)

  # Prediction blocks must preserve order, dimensions and standard errors.
  for (size in c(1, 2, 100)) {
    label <- paste(name, "block size", size)
    block <- predict(
      fit, new_data, type = "response", se.fit = TRUE, block.size = size
    )
    expect_prediction(block$fit, response$fit, info = label)
    expect_prediction(block$se.fit, response$se.fit, info = label)
  }
  one <- predict(
    fit, new_data[1, , drop = FALSE], type = "response", se.fit = TRUE
  )
  expect_identical(dim(one$fit), c(1L, 6L), info = name)
  expect_identical(dim(one$se.fit), c(1L, 6L), info = name)

  # Including smoothing parameter uncertainty changes the coefficient
  # covariance. The Jacobian of the point predictions stays the same.
  gradient <- fitted_gradient(fit, new_data)
  for (unconditional in c(FALSE, TRUE)) {
    result <- predict(
      fit, new_data, type = "response", se.fit = TRUE,
      unconditional = unconditional
    )
    V <- vcov(fit, unconditional = unconditional)
    for (k in seq_along(columns)) {
      expect_prediction(
        result$se.fit[, k], standard_errors(gradient[, k, ], V), 2e-6,
        info = paste(name, columns[k], "unconditional", unconditional)
      )
    }
  }

  # Verify that ignoring covariances would measurably change the result.
  mean_gradient <- gradient[, 4, ]
  full <- standard_errors(mean_gradient, V)
  diagonal <- standard_errors(mean_gradient, diag(diag(V)))
  expect_true(max(abs(full - diagonal)) > 1e-5, info = name)

  # Omitting the smooth on both scales should give compatible predictions.
  excluded <- predict(fit, new_data, type = "response", exclude = "s(x)")
  link <- predict(fit, new_data, type = "link", exclude = "s(x)")
  expect_prediction(excluded, prediction(link, hurdle)$fit, info = name)

  # A missing covariate in a single prediction block affects only that row.
  new_data$x[2] <- NA
  missing <- predict(
    fit, new_data, type = "response", se.fit = TRUE, block.size = 1
  )
  expect_true(all(is.na(missing$fit[2, ])), info = name)
  expect_true(all(is.na(missing$se.fit[2, ])), info = name)
  expect_prediction(missing$fit[-2, ], response$fit[-2, ], info = name)

  # With na.exclude, predictions from a linear fit must reinsert rows
  # removed for either a missing count or a missing covariate.
  incomplete <- dat
  incomplete$y[2] <- NA
  incomplete$x[3] <- NA
  omitted <- gam(
    list(y ~ x + offset(o1), ~ z + offset(o2), ~ z + offset(o3)),
    data = incomplete, family = family, method = "REML", na.action = na.exclude
  )
  restored <- predict(omitted, type = "response", se.fit = TRUE)
  expect_identical(nrow(restored$fit), nrow(dat), info = name)
  expect_true(all(is.na(restored$fit[2:3, ])), info = name)
  expect_true(all(is.na(restored$se.fit[2:3, ])), info = name)
  expect_identical(ncol(fitted(omitted)), 3L, info = name)

  # A single slope for x now enters both log mean and log size. Verify
  # uncertainty in all three derived quantities on the complete rows.
  shared <- gam(
    list(y ~ 1 + offset(o1), ~ z + offset(o2), ~ z + offset(o3), 1 + 3 ~ x - 1),
    data = dat, family = family, method = "REML"
  )
  complete <- new_data[-2, ]
  result <- predict(shared, complete, type = "response", se.fit = TRUE)
  expect_true(all(is.finite(result$se.fit)), info = name)
  gradient <- fitted_gradient(shared, complete)
  for (k in 4:6) {
    expect_prediction(
      result$se.fit[, k], standard_errors(gradient[, k, ], vcov(shared)), 2e-6,
      info = paste(name, "shared slope", columns[k])
    )
  }
}
