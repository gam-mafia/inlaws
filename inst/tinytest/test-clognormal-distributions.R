source("helpers.R", local = TRUE)

# Quantiles and probabilities on both scales ------------------------------

family <- clognormal(theta = 0.7)
mu <- c(0.5, 1, 3)
p <- c(0.01, 0.4, 0.99)
q <- c(0.2, 1, 5)

# The callbacks must use the current SD of log(Y), including any update
# made after construction. Base R expects the mean of log(Y) as location.
for (sigma in c(0.7, 1.2)) {
  family$putTheta(log(sigma))
  location <- log(mu) - sigma^2 / 2
  for (lower in c(TRUE, FALSE)) {
    for (logged in c(FALSE, TRUE)) {
      label <- sprintf("sigma %g, lower tail %s, log %s", sigma, lower, logged)
      probability <- if (logged) log(p) else p
      quantile <- family$qf(
        probability, mu, lower.tail = lower, log.p = logged
      )
      expect_numeric_equal(
        quantile,
        qlnorm(
          probability, location, sigma, lower.tail = lower, log.p = logged
        ),
        tolerance = 1e-12, info = label
      )
      expect_numeric_equal(
        family$cdf(q, mu, logp = logged, lower.tail = lower),
        plnorm(q, location, sigma, lower.tail = lower, log.p = logged),
        tolerance = 1e-12, info = label
      )
      expect_numeric_equal(
        family$cdf(quantile, mu, logp = logged, lower.tail = lower),
        probability, tolerance = 1e-12, info = label
      )
    }
  }

  # The fifth positional CDF argument still requests log probabilities.
  # Neither case weights nor an external scale changes the distribution.
  label <- paste("sigma", sigma)
  expect_numeric_equal(
    family$qf(p, mu), qlnorm(p, location, sigma),
    tolerance = 1e-12, info = label
  )
  expect_numeric_equal(
    family$cdf(q, mu), plnorm(q, location, sigma),
    tolerance = 1e-12, info = label
  )
  expect_numeric_equal(
    family$cdf(q, mu, 1, 1, TRUE), plnorm(q, location, sigma, log.p = TRUE),
    tolerance = 1e-12, info = label
  )
  expect_numeric_equal(
    family$qf(p, mu, wt = c(0, 2, 5), scale = 4), family$qf(p, mu),
    tolerance = 1e-12, info = label
  )
  expect_numeric_equal(
    family$cdf(q, mu, wt = c(0, 2, 5), scale = 4), family$cdf(q, mu),
    tolerance = 1e-12, info = label
  )
}

# Extreme tails and endpoints --------------------------------------------

# With unit sigma and mu = exp(1/2), the log response is standard normal.
# Subtracting the CDF from one loses the entire upper tail at exp(10).
family <- clognormal(theta = 1)
mu <- exp(0.5)
expect_true(1 - family$cdf(exp(10), mu) == 0)
upper <- family$cdf(exp(10), mu, lower.tail = FALSE)
expect_true(upper > 0)
expect_numeric_equal(
  upper / pnorm(10, lower.tail = FALSE), 1, tolerance = 1e-12
)

# The probability at exp(-40) underflows, but its logarithm is finite.
expect_true(family$cdf(exp(-40), mu) == 0)
log_lower <- family$cdf(exp(-40), mu, logp = TRUE)
expect_true(is.finite(log_lower))
expect_numeric_equal(log_lower, pnorm(-40, log.p = TRUE), tolerance = 1e-12)
log_upper <- family$cdf(exp(40), mu, lower.tail = FALSE, logp = TRUE)
expect_numeric_equal(log_upper, log_lower, tolerance = 1e-12)

# A tiny upper-tail probability rounds to one when subtracted from one.
# Passing it directly to the upper-tail quantile preserves the information.
expect_true(is.infinite(family$qf(1 - 1e-20, mu)))
upper_quantile <- family$qf(1e-20, mu, lower.tail = FALSE)
expect_true(is.finite(upper_quantile))
expect_numeric_equal(
  family$cdf(upper_quantile, mu, lower.tail = FALSE) / 1e-20,
  1, tolerance = 1e-12
)

for (lower in c(TRUE, FALSE)) {
  label <- if (lower) "lower tail" else "upper tail"
  quantile <- family$qf(-1000, mu, lower.tail = lower, log.p = TRUE)
  expect_true(is.finite(quantile) && quantile > 0, info = label)
  expect_numeric_equal(
    family$cdf(quantile, mu, lower.tail = lower, logp = TRUE),
    -1000, tolerance = 1e-12, info = label
  )
  endpoint <- if (lower) c(0, Inf) else c(Inf, 0)
  expect_numeric_equal(
    family$qf(c(0, 1), mu, lower.tail = lower),
    endpoint, tolerance = 1e-12, info = label
  )
  expect_numeric_equal(
    family$qf(c(-Inf, 0), mu, lower.tail = lower, log.p = TRUE),
    endpoint, tolerance = 1e-12, info = label
  )
  probability <- if (lower) c(0, 1) else c(1, 0)
  expect_numeric_equal(
    family$cdf(c(0, Inf), mu, lower.tail = lower),
    probability, tolerance = 1e-12, info = label
  )
  expect_numeric_equal(
    family$cdf(c(0, Inf), mu, lower.tail = lower, logp = TRUE),
    log(probability), tolerance = 1e-12, info = label
  )
}

# The callback installed by mgcv must retain the extended interface.
expect_numeric_equal(
  mgcv::fix.family.qf(family)$qf(1e-20, mu, lower.tail = FALSE),
  upper_quantile, tolerance = 1e-12
)

# Parameter state and simulated responses --------------------------------

# Each family has its own sigma, which should survive serialisation.
family <- clognormal(theta = 0.7)
other <- clognormal()
other$putTheta(log(2))
expect_numeric_equal(family$getTheta(TRUE), 0.7, tolerance = 1e-6)
restored <- unserialize(serialize(family, NULL))
expect_numeric_equal(restored$getTheta(TRUE), 0.7, tolerance = 1e-6)

# Check the median and arithmetic variance, including the positional
# weight and scale arguments used by mgcv.
mu <- c(1.2, 1.4, 0.8, 1.1, 0.9, 1, 1)
weights <- c(1, 2, 0.5, 3, 1, 0.7, 1)
expect_numeric_equal(
  family$qf(0.5, mu, weights, 1), exp(log(mu) - 0.7^2 / 2), tolerance = 1e-6
)
expect_numeric_equal(
  family$cdf(family$qf(0.3, mu, weights, 1), mu, weights, 1),
  rep(0.3, length(mu)), tolerance = 1e-6
)
expect_numeric_equal(family$variance(mu), mu^2 * expm1(0.7^2), tolerance = 1e-6)
set.seed(921)
simulated <- family$rd(rep(2, 50000), 1, 1)
expect_true(abs(mean(simulated) - 2) < 0.03)
