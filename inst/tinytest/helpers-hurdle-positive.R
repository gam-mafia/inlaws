# Gamma and lognormal positive components use the same mean model.
# Compare each against the corresponding base R probability law.
cases <- list(
  phi = list(
    family = hurdle_gamma,
    positive = cgammals,
    density = function(y, mu, phi) {
      dgamma(y, shape = 1 / phi, scale = mu * phi, log = TRUE)
    },
    cdf = function(q, mu, phi) {
      pgamma(q, shape = 1 / phi, scale = mu * phi)
    },
    draw = function(n, mu, phi) {
      rgamma(n, shape = 1 / phi, scale = mu * phi)
    },
    variance = function(mu, phi) mu^2 * phi
  ),
  sigma = list(
    family = hurdle_lognormal,
    positive = clognormalls,
    density = function(y, mu, sigma) {
      dlnorm(y, log(mu) - sigma^2 / 2, sigma, log = TRUE)
    },
    cdf = function(q, mu, sigma) {
      plnorm(q, log(mu) - sigma^2 / 2, sigma)
    },
    draw = function(n, mu, sigma) {
      rlnorm(n, log(mu) - sigma^2 / 2, sigma)
    },
    variance = function(mu, sigma) mu^2 * expm1(sigma^2)
  )
)


# A common hurdle creates zeros independently of the positive responses.
# Generate both models from a fixed seed so fitting is independent of
# how many diagnostic simulations the primary suite requests.
simulate_hurdle <- function(case) {
  set.seed(231)
  n <- 240L
  dat <- data.frame(
    x = runif(n),
    z = runif(n),
    mean_offset = runif(n, -0.15, 0.15),
    scale_offset = runif(n, -0.12, 0.12),
    zero_offset = runif(n, -0.2, 0.2),
    weight = sample(1:3, n, replace = TRUE)
  )
  mu <- exp(0.4 + sin(2 * pi * dat$x) + dat$mean_offset)
  dispersion <- exp(-1 + 0.5 * dat$z + dat$scale_offset)
  p0 <- plogis(-0.15 + 1.2 * cos(2 * pi * dat$x) + dat$zero_offset)
  zero <- runif(n) < p0
  dat$y <- case$draw(n, mu, dispersion)
  dat$y[zero] <- 0
  # Exercise both the positive and zero likelihood branches with zero weights.
  dat$weight[1:2] <- 1
  dat$weight[c(which(zero)[3L], which(!zero)[3L])] <- 0
  dat$y[1] <- NA_real_
  dat$scale_offset[2] <- NA_real_
  dat
}

# Separate intercepts, covariates and offsets for the positive mean,
# dispersion and log odds of a structural zero.
forms <- list(
  y ~ x + offset(mean_offset),
  ~ z + offset(scale_offset),
  ~ z + offset(zero_offset)
)

# A zero contributes only the Bernoulli mass. Each positive observation
# contributes that of clearing the hurdle and the conditional density.
check_log_likelihood <- function(model, source, case) {
  probabilities <- predict(model, newdata = source, type = "response")
  positive <- source$y > 0
  log_lik <- dbinom(!positive, size = 1, prob = probabilities[, 3L], log = TRUE)
  log_lik[positive] <- log_lik[positive] +
    case$density(
      source$y[positive],
      probabilities[positive, 1L],
      probabilities[positive, 2L]
    )
  expect_numeric_equal(
    logLik(model),
    sum(source$weight * log_lik),
    tolerance = 1e-7
  )
}
