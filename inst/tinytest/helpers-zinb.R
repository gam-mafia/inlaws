# For zinb(), p is the probability of drawing from a negative binomial
# that can produce zeros. For zanb(), p is the probability of crossing a
# hurdle, after which the count must be positive.
zinb_families <- list(mixture = zinb, hurdle = zanb)

# Build the count mass from the ordinary negative binomial. The hurdle
# removes its zero mass and rescales every positive probability.
zinb_mass <- function(y, mu, p, theta, hurdle) {
  nb <- dnbinom(y, mu = mu, size = theta)
  zero <- dnbinom(0, mu = mu, size = theta)
  if (hurdle) {
    ifelse(y == 0, 1 - p, p * nb / (1 - zero))
  } else {
    ifelse(y == 0, 1 - p + p * zero, p * nb)
  }
}

# Select a single smoothing parameter for the count mean. The probability
# and size have different linear effects, and all three links have offsets.
zinb_model <- list(
  y ~ s(x, k = 6) + offset(mean_offset),
  ~ x + offset(probability_offset),
  ~ z + offset(size_offset)
)

# Use the same data in both suites, independently of other simulations.
zinb_data <- function(family) {
  set.seed(78)
  n <- 650L
  dat <- data.frame(
    x = runif(n),
    z = runif(n),
    mean_offset = runif(n, -0.15, 0.15),
    probability_offset = runif(n, -0.1, 0.1),
    size_offset = runif(n, -0.1, 0.1)
  )
  parameters <- cbind(
    exp(1 + 0.6 * sin(6 * dat$x) + dat$mean_offset),
    plogis(0.5 + 0.3 * dat$x + dat$probability_offset),
    exp(0.6 + 0.5 * dat$z + dat$size_offset)
  )
  dat$y <- family$rd(parameters)
  dat
}
