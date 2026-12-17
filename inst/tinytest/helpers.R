# These comparisons concern numerical values only. Test dimensions, names and
# other attributes separately when they are part of the interface.
expect_numeric_equal <- function(actual, expected, tolerance,
                                 info = NA_character_) {
  expect_equal(
    as.numeric(actual),
    as.numeric(expected),
    tolerance = tolerance,
    info = info
  )
}

# Independently normalise the hyper-Poisson mass on a fixed, wide support.
# Root-finding on the log rate recovers the requested mean without calling
# the family's adaptive summation, derivatives or mean inversion routines.
hp_reference <- function(mu, sigma, max_count = 1500L, tolerance = 1e-13,
                         lower = -40, margin = 4) {
  counts <- 0:max_count
  log_factor <- lgamma(sigma) - lgamma(sigma + counts)
  probabilities <- function(log_rate) {
    log_weights <- counts * log_rate + log_factor
    weights <- exp(log_weights - max(log_weights))
    weights / sum(weights)
  }

  upper <- log((mu + 1) * (sigma + 1)) + margin
  log_rate <- uniroot(
    function(rate) sum(counts * probabilities(rate)) - mu,
    interval = c(lower, upper),
    tol = tolerance
  )$root
  probability <- probabilities(log_rate)

  list(
    log_rate = log_rate,
    probability = probability,
    mean = sum(counts * probability),
    variance = sum((counts - mu)^2 * probability)
  )
}

# Compute each probability by summing the mass on a wide grid, independently
# of the family likelihood used for fitting.
hp_log_mass <- function(y, eta) {
  vapply(seq_along(y), function(i) {
    ref <- hp_reference(exp(eta[i, 1]), exp(eta[i, 2]))
    log(ref$probability[y[i] + 1L])
  }, numeric(1))
}

# Separate covariates and offsets for the log mean (x) and log dispersion
# (z) expose accidental swaps between the two linear predictors.
hp_data <- function(n, dispersion_intercept = 1, dispersion_slope = 0.5) {
  set.seed(407)
  dat <- data.frame(
    x = runif(n),
    z = runif(n),
    mean_offset = runif(n, -0.1, 0.1),
    dispersion_offset = runif(n, -0.1, 0.1)
  )
  mu <- exp(1 + 0.5 * sin(6 * dat$x) + dat$mean_offset)
  sigma <- exp(
    dispersion_intercept + dispersion_slope * dat$z + dat$dispersion_offset
  )
  dat$y <- hyper_poissonls()$rd(cbind(mu, sigma))
  dat
}
