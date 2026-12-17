source("helpers.R", local = TRUE)
source("helpers-zinb.R", local = TRUE)

log_jet <- getFromNamespace(".zinb_logjet", "inlaws")
moments <- getFromNamespace(".zinb_moments", "inlaws")
cases <- list(c(0.01, 0.3, 0.1), c(3, 0.7, 2), c(20, 0.9, 10))
counts <- 0:2000
probabilities <- seq(0.001, 0.999, length.out = 99)

set.seed(78)
for (name in names(zinb_families)) {
  family <- zinb_families[[name]]()
  hurdle <- name == "hurdle"

  # Missing parameters propagate only to the affected rows.
  incomplete <- cbind(c(1, NA, 2), c(0.5, 0.5, NA), c(2, 2, 2))
  quantiles <- family$qf(0.8, incomplete)
  draws <- family$rd(incomplete)
  expect_true(is.finite(quantiles[1]) && is.finite(draws[1]), info = name)
  expect_true(all(is.na(quantiles[-1])) && all(is.na(draws[-1])), info = name)

  for (case in cases) {
    label <- paste(name, "mu", case[1], "p", case[2], "theta", case[3])
    parameters <- matrix(rep(case, each = length(counts)), ncol = 3)
    eta <- cbind(
      log(parameters[, 1]), qlogis(parameters[, 2]), log(parameters[, 3])
    )

    # Compare each probability with a direct negative binomial calculation.
    # Summing the support also checks normalisation and both moments.
    mass <- exp(log_jet(counts, eta, hurdle)$l0)
    reference <- zinb_mass(counts, case[1], case[2], case[3], hurdle)
    expect_scaled_equal(mass, reference, 1e-10, info = label)
    expect_scaled_equal(sum(mass), 1, 1e-6, info = label)
    target <- moments(matrix(case, nrow = 1), hurdle)
    expect_scaled_equal(sum(counts * mass), target$mean, 1e-6, info = label)
    expect_scaled_equal(
      sum(counts^2 * mass) - target$mean^2, target$variance, 1e-6, info = label
    )
    expect_scaled_equal(
      family$cdf(counts, parameters), cumsum(mass), 1e-6, info = label
    )
    expect_scaled_equal(
      exp(family$cdf(counts, parameters, logp = TRUE)), cumsum(mass),
      1e-6, info = label
    )

    # A discrete quantile is the first integer reaching its probability.
    parameters <- matrix(rep(case, each = length(probabilities)), ncol = 3)
    q <- family$qf(probabilities, parameters)
    expect_true(
      all(family$cdf(q, parameters) >= probabilities - 1e-12), info = label
    )
    expect_true(
      all(family$cdf(q - 1, parameters) < probabilities), info = label
    )
    draws <- family$rd(matrix(rep(case, each = 20000), ncol = 3))
    expect_true(abs(mean(draws == 0) - reference[1]) < 0.015, info = label)
  }

  # At p = 1 a hurdle distribution with tiny mean concentrates at one.
  # At p = 0 every count is zero, even at the upper quantile endpoint.
  if (hurdle) {
    tiny <- cbind(mu = rep(1e-16, 1000), p = 1, theta = 2)
    expect_true(all(family$rd(tiny) == 1), info = name)
  }
  endpoints <- cbind(mu = 1, p = c(0, 1, 0.5), theta = 2)
  expect_identical(family$qf(c(1, 0, 1), endpoints), c(0, 0, Inf), info = name)
  expect_true(
    is.nan(family$qf(NA_real_, endpoints[3, , drop = FALSE])), info = name
  )
}

# At very large size, the count component is Poisson. For the hurdle model,
# mgcv's zipll() uses a complementary log-log link for positive probability.
zip_ll <- getFromNamespace("zipll", "mgcv")
y <- c(0, 1, 3, 8)
log_mu <- c(-2, 0, 1, 2)
logit <- c(-1, 0, 1, 2)
p <- plogis(logit)
eta <- cbind(log_mu, logit, log(1e12))
mixture <- ifelse(
  y == 0,
  log(1 - p + p * exp(-exp(log_mu))),
  log(p) + dpois(y, exp(log_mu), log = TRUE)
)
hurdle <- zip_ll(y, log_mu, log(-log1p(-p)))$l
expect_scaled_equal(log_jet(y, eta, FALSE)$l0, mixture, 1e-9)
expect_scaled_equal(log_jet(y, eta, TRUE)$l0, hurdle, 1e-9)
