source("helpers.R", local = TRUE)
source("helpers-count-ncv.R", local = TRUE)

# The Poisson-inverse Gaussian model lets theta vary by row. This changes
# the excess variance theta * mu^2 independently of the log mean smooth.
family <- pigls()
dat <- count_ncv_data(family, n = 450L, intercept = -0.3, slope = 1.5)

# Evaluate the log mass from the scaled Bessel K function independently of
# the recurrence used by the family. Scaling cancels the leading exponential.
pig_log_mass <- function(y, eta) {
  mu <- exp(eta[, 1])
  theta <- exp(eta[, 2])
  s <- sqrt(1 + 2 * mu * theta)
  scaled <- besselK(s / theta, y - 0.5, expon.scaled = TRUE)
  0.5 * log(2 / (pi * theta)) + y * log(mu) - (y - 0.5) * log(s) -
    lgamma(y + 1) - 2 * mu / (1 + s) + log(scaled)
}

check_count_ncv(dat, family, pig_log_mass)
