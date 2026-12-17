source("helpers.R", local = TRUE)
source("helpers-count-ncv.R", local = TRUE)

# The Conway-Maxwell-Poisson model gives each row its own mean and nu.
# Positive log nu favours underdispersion relative to a Poisson model.
family <- cmpls()
dat <- count_ncv_data(family, n = 90L, intercept = 0.3, slope = 0.6)

# Normalise the mass on a wide fixed support. Solve for the log rate whose
# mean matches the first predictor, independently of the family's inversion
# and adaptive summation routines.
cmp_log_mass <- function(y, eta) {
  counts <- 0:500
  vapply(seq_along(y), function(i) {
    mu <- exp(eta[i, 1])
    nu <- exp(eta[i, 2])
    probabilities <- function(log_rate) {
      log_weights <- counts * log_rate - nu * lgamma(counts + 1)
      weights <- exp(log_weights - max(log_weights))
      weights / sum(weights)
    }
    log_rate <- uniroot(
      function(rate) sum(counts * probabilities(rate)) - mu,
      interval = c(-20, 20),
      tol = 1e-12
    )$root
    log(probabilities(log_rate)[y[i] + 1L])
  }, numeric(1))
}

check_count_ncv(dat, family, cmp_log_mass)
