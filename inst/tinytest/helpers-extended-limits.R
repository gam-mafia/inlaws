# The same weighted counts are used by both Poisson-limit comparisons.
# Leave out offsets so the native Poisson NCV score uses the same predictor.
extended_poisson_data <- function() {
  set.seed(371)
  dat <- data.frame(
    x = runif(90),
    case_weight = rep(c(0.5, 1, 2), 30)
  )
  dat$y <- rpois(nrow(dat), exp(0.5 + sin(6 * dat$x)))
  dat
}

# Use the same design and an offset for both positive response families.
# Generate log-normal observations with arithmetic mean mu and log SD 0.5.
extended_uncensored_data <- function() {
  dat <- extended_poisson_data()
  dat$mean_offset <- runif(nrow(dat), -0.2, 0.2)
  mu <- exp(0.5 + sin(6 * dat$x) + dat$mean_offset)

  gamma_data <- dat
  gamma_data$y <- rgamma(nrow(dat), shape = 1 / 0.4, scale = mu * 0.4)
  lognormal_data <- dat
  lognormal_data$y <- rlnorm(nrow(dat), log(mu) - 0.5^2 / 2, 0.5)
  lognormal_data$log_response <- log(lognormal_data$y)
  list(cgamma = gamma_data, clognormal = lognormal_data)
}

# At dispersion one, both count families have the Poisson probability mass.
# Fit the ordinary Poisson model once per method and compare both the fitted
# response means and the full likelihood, including its normaliser.
check_poisson_limit <- function(fit_model, method) {
  reference <- fit_model(poisson())
  families <- list(cmp = cmp(1), gpoisson = gpoisson(1))
  for (name in names(families)) {
    candidate <- fit_model(families[[name]])
    label <- paste(name, "versus Poisson under", method)
    expect_numeric_equal(
      fitted(candidate), fitted(reference),
      tolerance = 5e-5,
      info = paste(label, "fitted means")
    )
    expect_numeric_equal(
      logLik(candidate), logLik(reference),
      tolerance = 1e-5,
      info = paste(label, "log likelihood")
    )
  }
}

# Compare each BAM fit with the ordinary Poisson fit for the same method
# and discretisation. Both fitted means and log likelihoods must agree.
check_bam_limit <- function(counts, method, discrete) {
  fit_model <- function(family) {
    bam(
      y ~ s(x, k = 5),
      data = counts,
      weights = case_weight,
      family = family,
      method = method,
      scale = 1,
      chunk.size = 31,
      discrete = discrete,
      nthreads = 1
    )
  }
  engine <- if (isFALSE(discrete)) "bam" else "discrete bam"
  check_poisson_limit(fit_model, paste(engine, method))
}

# With every observation exact, the censored families should reproduce
# ordinary Gamma and log-normal fits. Keep the weights, offset and block
# size the same in each pair so only the likelihood representation differs.
check_uncensored_limits <- function(method) {
  dat <- extended_uncensored_data()
  model <- y ~ s(x, k = 5) + offset(mean_offset)
  fit_model <- function(formula, data, family, scale) {
    bam(
      formula,
      data = data,
      weights = case_weight,
      family = family,
      method = method,
      scale = scale,
      chunk.size = 31,
      nthreads = 1
    )
  }

  # cgamma() includes dispersion in the family. For the standard Gamma
  # fit, pass that same dispersion to bam() as the scale parameter.
  gamma_fit <- fit_model(model, dat$cgamma, cgamma(0.4), scale = 1)
  gamma_reference <- fit_model(model, dat$cgamma, Gamma("log"), scale = 0.4)
  expect_numeric_equal(
    fitted(gamma_fit), fitted(gamma_reference),
    tolerance = 2e-5,
    info = paste("Uncensored cgamma versus Gamma under bam", method)
  )

  # The Gaussian reference estimates E[log(Y)] with log-scale SD 0.5.
  # Add half of Var[log(Y)] before exponentiation to recover E[Y].
  lognormal_fit <- fit_model(model, dat$clognormal, clognormal(0.5), scale = 1)
  gaussian_reference <- fit_model(
    log_response ~ s(x, k = 5) + offset(mean_offset),
    dat$clognormal,
    gaussian(),
    scale = 0.5^2
  )
  expected_mean <- exp(fitted(gaussian_reference) + 0.5^2 / 2)
  expect_numeric_equal(
    fitted(lognormal_fit), expected_mean,
    tolerance = 2e-5,
    info = paste("Uncensored clognormal versus log-Gaussian under bam", method)
  )
}
