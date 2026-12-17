source("helpers.R", local = TRUE)

# mgcv first needs the score and curvature for fitting. Optimising the
# smoothing parameters can then require third and fourth derivatives at
# exactly the same means. Repeated means exercise the shared CMP solutions.
y <- c(0, 1, 4, 12, 3)
mu <- c(0.2, 1.5, 1.5, 5, 0.2)
weights <- c(0.5, 1, 2, 1, 0)
theta <- log(0.7)

for (new_family in list(cmp, pig)) {
  family <- new_family()
  full <- new_family()$Dd(y, mu, theta, weights, level = 2)
  # Request increasing orders, then return to the cheaper evaluation.
  # A cached result must contain all the derivatives needed at each step.
  for (level in c(0, 1, 2, 0)) {
    current <- family$Dd(y, mu, theta, weights, level = level)
    expect_equal(
      current, full[names(current)], tolerance = 1e-12,
      info = paste(family$family, "level", level)
    )
  }
}

# With separate log-mean and log-dispersion predictors, equal means need
# different normalisers when dispersion varies. Supply the predictors
# directly so these checks require no model fit.
eta <- log(cbind(mu, c(0.5, 1, 2, 1.5, 0.5)))
design <- matrix(1, nrow = length(y), ncol = 2L)
for (family in list(cmpls(), hyper_poissonls(), pigls())) {
  evaluate <- function(deriv) {
    family$ll(
      y, design, c(0, 0), weights, family, eta = eta, deriv = deriv, ncv = TRUE
    )
  }
  full <- evaluate(4L)
  for (deriv in 0:2) {
    current <- evaluate(deriv)
    # The likelihood-only call returns l0. The next two calls return
    # derivatives through orders two and three respectively.
    order <- c(0L, 2L, 3L)[deriv + 1L]
    for (field in paste0("l", 0:order)) {
      expect_scaled_equal(
        current[[field]], full[[field]], tolerance = 1e-12,
        info = paste(family$family, "deriv", deriv, field)
      )
    }
  }
}

# Only identical parameter pairs should share an inversion. The first
# two rows agree, then each parameter changes separately. Check against
# evaluating each row in isolation so any erroneous reuse is visible.
parameters <- cbind(mu = c(2, 2, 2, 3), dispersion = c(0.5, 0.5, 2, 0.5))
for (family in list(cmpls(), hyper_poissonls())) {
  separate <- vapply(seq_len(nrow(parameters)), function(i) {
    family$cdf(1, parameters[i, , drop = FALSE])
  }, numeric(1))
  expect_numeric_equal(
    family$cdf(1, parameters), separate, tolerance = 1e-12,
    info = paste(family$family, "repeated parameter pairs")
  )
}
