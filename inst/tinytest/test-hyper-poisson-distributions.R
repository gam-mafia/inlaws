source("helpers.R", local = TRUE)

family <- hyper_poissonls()
moments <- getFromNamespace(".hp_moments", "inlaws")
log_mass <- getFromNamespace(".hp_logmass", "inlaws")

# Compare the adaptive normalizer and mean inversion with an independent sum
# over counts 0 to 4000, across underdispersion, Poisson and overdispersion.
grid <- expand.grid(
  mu = c(0.01, 0.5, 2, 20, 100),
  sigma = c(0.01, 0.3, 1, 3, 100)
)
results <- moments(grid$mu, grid$sigma, family$control)
for (i in seq_len(nrow(grid))) {
  mu <- grid$mu[i]
  sigma <- grid$sigma[i]
  label <- sprintf("mu = %g, sigma = %g", mu, sigma)
  reference <- hp_reference(
    mu, sigma, max_count = 4000L, lower = -50, margin = 5
  )
  result <- results[[i]]
  rate <- exp(result$a)

  expect_numeric_equal(
    result$a, reference$log_rate, tolerance = 1e-9, info = label
  )
  expect_numeric_equal(result$mean, mu, tolerance = 1e-9, info = label)
  expect_numeric_equal(
    result$variance, reference$variance, tolerance = 1e-8, info = label
  )
  expect_numeric_equal(
    result$variance,
    rate + (rate - sigma + 1) * mu - mu^2,
    tolerance = 1e-7,
    info = label
  )

  counts <- 0:200
  probability <- exp(vapply(counts, log_mass, numeric(1), z = result))
  expect_numeric_equal(
    probability, reference$probability[counts + 1L], tolerance = 1e-9,
    info = label
  )

  # Adjacent probabilities have a known ratio. Exclude pairs too small
  # for stable division in the tails.
  current <- head(probability, -1L)
  following <- probability[-1L]
  use <- current > 1e-280 & following > 1e-280
  expected_ratio <- rate / (sigma + head(counts, -1L))
  expect_numeric_equal(
    following[use] / current[use], expected_ratio[use], tolerance = 1e-8,
    info = label
  )

  thresholds <- c(-1, 0, 0.5, 2, 10, 100, Inf)
  parameters <- cbind(rep(mu, length(thresholds)), sigma)
  expected <- vapply(thresholds, function(q) {
    sum(reference$probability[(0:4000) <= q])
  }, numeric(1))
  lower <- family$cdf(thresholds, parameters)
  upper <- family$cdf(thresholds, parameters, lower.tail = FALSE)
  expect_numeric_equal(lower, expected, tolerance = 1e-9, info = label)
  expect_numeric_equal(
    lower + upper, rep(1, length(thresholds)), tolerance = 1e-12, info = label
  )
}

# At sigma = 1, even tiny nonzero means must survive the Poisson reduction.
for (mu in c(1e-20, 1e-16, 1e-10)) {
  label <- sprintf("Poisson limit, mu = %g", mu)
  result <- moments(mu, 1, family$control)[[1]]
  deviance <- family$dev.resids(0, matrix(c(mu, 1), nrow = 1), 1)
  expect_numeric_equal(
    log_mass(0, result) / (-mu), 1, tolerance = 1e-12, info = label
  )
  expect_numeric_equal(deviance / (2 * mu), 1, tolerance = 1e-12, info = label)
}

# At very large dispersion the variance approaches the geometric limit.
# The summation window should stay small when the mean is small.
large <- moments(2, 1e12, family$control)[[1]]
expect_numeric_equal(large$mean, 2, tolerance = 1e-9)
expect_numeric_equal(large$variance, 6, tolerance = 1e-8)
expect_true(length(large$y) < 1000L)

# Compare both Poisson tails, including counts beyond the normalizer support.
parameters <- cbind(c(0.01, 2, 100), 1)
thresholds <- c(5, 100, 300)
for (lower in c(TRUE, FALSE)) {
  for (log_p in c(TRUE, FALSE)) {
    label <- sprintf("Poisson limit, lower.tail = %s, log.p = %s", lower, log_p)
    expect_numeric_equal(
      family$cdf(thresholds, parameters, lower.tail = lower, logp = log_p),
      ppois(thresholds, parameters[, 1], lower.tail = lower, log.p = log_p),
      tolerance = 1e-9,
      info = label
    )
    p <- c(0.01, 0.4, 0.99999)
    if (log_p) {
      p <- log(p)
    }
    expect_numeric_equal(
      family$qf(p, parameters, lower.tail = lower, log.p = log_p),
      qpois(p, parameters[, 1], lower.tail = lower, log.p = log_p),
      tolerance = 1e-7,
      info = label
    )
  }
}
log_tail <- c(-1000, -100, -10)
expect_numeric_equal(
  family$qf(log_tail, parameters, lower.tail = FALSE, log.p = TRUE),
  qpois(log_tail, parameters[, 1], lower.tail = FALSE, log.p = TRUE),
  tolerance = 1e-7
)

# A rounding error exactly at a CDF step can advance a quantile by one.
# Check the native Poisson conventions at every step, including tiny tails.
counts <- 0:200
for (mu in c(0.01, 0.5, 2, 20, 100)) {
  parameters <- cbind(rep(mu, length(counts)), 1)
  for (lower in c(TRUE, FALSE)) {
    for (log_p in c(TRUE, FALSE)) {
      label <- sprintf(
        "Poisson steps, mu = %g, lower.tail = %s, log.p = %s",
        mu, lower, log_p
      )
      p <- ppois(counts, mu, lower.tail = lower, log.p = log_p)
      expect_numeric_equal(
        family$cdf(counts, parameters, lower.tail = lower, logp = log_p),
        p,
        tolerance = 1e-13,
        info = label
      )
      expect_numeric_equal(
        family$qf(p, parameters, lower.tail = lower, log.p = log_p),
        qpois(p, mu, lower.tail = lower, log.p = log_p),
        tolerance = 1e-13,
        info = label
      )
    }
  }
}

# Away from the Poisson limit, inverting a log CDF step recovers the count.
counts <- 0:100
parameters <- cbind(rep(20, length(counts)), 20)
for (lower in c(TRUE, FALSE)) {
  p <- family$cdf(counts, parameters, lower.tail = lower, logp = TRUE)
  use <- p > log(0.001) & p < log(0.99)
  expect_numeric_equal(
    family$qf(
      p[use], parameters[use, , drop = FALSE], lower.tail = lower, log.p = TRUE
    ),
    counts[use],
    tolerance = 1e-7,
    info = sprintf("Log CDF steps, lower.tail = %s", lower)
  )
}

# A discrete quantile is the first count whose CDF reaches p.
p <- c(0.0001, 0.1, 0.5, 0.9, 0.9999)
for (sigma in c(0.1, 1, 10)) {
  label <- sprintf("Quantile bounds, sigma = %g", sigma)
  parameters <- cbind(rep(3, length(p)), sigma)
  quantiles <- family$qf(p, parameters)
  expect_true(all(family$cdf(quantiles, parameters) >= p - 1e-10), info = label)
  expect_true(
    all(family$cdf(quantiles - 1, parameters) < p + 1e-10), info = label
  )
}

# Check the point mass at zero, endpoints, recycling and missing parameters.
parameters <- cbind(c(0, 2, 3), c(0.1, 1, 3))
expect_numeric_equal(
  family$qf(c(1, 0, 1), parameters), c(0, 0, Inf), tolerance = 1e-7
)
expect_numeric_equal(
  family$cdf(c(-Inf, NA, Inf), parameters), c(0, NA, 1), tolerance = 1e-7
)
expect_numeric_equal(
  family$cdf(0, parameters), family$cdf(rep(0, 3), parameters), tolerance = 1e-7
)
missing_sigma <- parameters
missing_sigma[2, 2] <- NA
expect_true(is.na(family$cdf(1, missing_sigma)[2]))
expect_true(is.na(family$qf(0.5, missing_sigma)[2]))
expect_true(length(family$cdf(numeric(), parameters)) == 0L)
expect_true(length(family$qf(0.5, matrix(numeric(), 0, 2))) == 0L)

# Invalid parameters, probability arguments and numerical controls must fail.
invalid_parameters <- list(
  negative_mean = cbind(-1, 1),
  zero_dispersion = cbind(1, 0),
  infinite_mean = cbind(Inf, 1),
  wrong_columns = matrix(1, 2, 3)
)
for (case in names(invalid_parameters)) {
  expect_error(family$cdf(0, invalid_parameters[[case]]), info = case)
}
expect_error(family$cdf(1:2, parameters))
expect_error(family$qf(2, parameters))
expect_error(family$qf(0.1, parameters, log.p = TRUE))
expect_error(hyper_poissonls(link = list("identity", "log")))

invalid_controls <- list(
  unknown = list(bad = 1),
  loose_tolerance = list(sum_tol = 1),
  fractional_limit = list(max_terms = 1.2),
  missing_tolerance = list(mean_tol = NA)
)
for (case in names(invalid_controls)) {
  expect_error(hyper_poissonls(control = invalid_controls[[case]]), info = case)
}
one_iteration <- hyper_poissonls(control = list(max_iter = 1))$control
two_terms <- hyper_poissonls(control = list(max_terms = 2))$control
expect_error(moments(2, 3, one_iteration))
expect_error(moments(100, 1, two_terms))

# Native diagnostics use the same parameters and preserve discrete left limits.
diagnostics <- family$gratia_diagnostics(
  parameters, c(0, 0.5, 2), 1, c(0, 1, 5), NULL
)
expect_numeric_equal(diagnostics$mean, parameters[, 1], tolerance = 1e-7)
expect_numeric_equal(
  diagnostics$variance,
  c(0, 2, moments(3, 3, family$control)[[1]]$variance),
  tolerance = 1e-7
)
expect_identical(diagnostics$continuous, FALSE)
expect_true(is.function(diagnostics$rd))
expect_true(is.function(diagnostics$qf))
for (lower in c(TRUE, FALSE)) {
  for (log_p in c(TRUE, FALSE)) {
    label <- sprintf("Diagnostics, lower.tail = %s, log.p = %s", lower, log_p)
    expect_numeric_equal(
      diagnostics$cdf_left(c(0, 0.5, 2), log_p, lower),
      family$cdf(c(-1, 0, 1), parameters, logp = log_p, lower.tail = lower),
      tolerance = 1e-7,
      info = label
    )
    expect_numeric_equal(
      diagnostics$cdf(c(0, 1, 5), log_p, lower),
      family$cdf(c(0, 1, 5), parameters, logp = log_p, lower.tail = lower),
      tolerance = 1e-7,
      info = label
    )
  }
}
clone <- unserialize(serialize(family, NULL))
expect_numeric_equal(
  clone$gratia_diagnostics(parameters, 1, 1, NULL, NULL)$variance,
  diagnostics$variance,
  tolerance = 1e-7
)

# Weights and external scale do not change draws. Check simulated moments
# on both sides of the Poisson limit.
set.seed(23)
draw <- family$rd(parameters)
set.seed(23)
expect_numeric_equal(
  family$rd(parameters, wt = 100, scale = 3), draw, tolerance = 1e-7
)

set.seed(84)
for (sigma in c(0.2, 3)) {
  label <- sprintf("Simulated moments, sigma = %g", sigma)
  draws <- family$rd(cbind(rep(3, 4000), sigma))
  variance <- moments(3, sigma, family$control)[[1]]$variance
  mean_se <- sqrt(variance / length(draws))
  expect_true(abs(mean(draws) - 3) < 6 * mean_se, info = label)
  expect_true(abs(var(draws) - variance) < 0.15 * variance, info = label)
}
