source("helpers.R", local = TRUE)

# Estimate the smoothness of both predictors by REML -----------------------

# Each predictor has its own offset and smooth. Fit once on a small sample
# and reuse the fit for diagnostics and predictions. The secondary suite
# compares optimisers and estimates smoothness by NCV and QNCV.
dat <- hp_data(80L)
family <- hyper_poissonls()
model <- list(
  y ~ s(x, k = 5) + offset(mean_offset),
  ~ s(z, k = 4) + offset(dispersion_offset)
)
reml_fit <- gam(
  model,
  data = dat,
  family = family,
  method = "REML"
)

expect_identical(reml_fit$outer.info$conv, "full convergence")
expect_length(reml_fit$sp, 2L)
expect_true(all(is.finite(reml_fit$sp) & reml_fit$sp > 0))
expect_true(all(is.finite(reml_fit$Vp)))
expect_identical(colnames(fitted(reml_fit)), c("mu", "sigma"))

# The mean determines the response residuals. Pearson residuals also need
# the variance implied by the fitted dispersion at each observation.
diagnostics <- family$gratia_diagnostics(
  fitted(reml_fit),
  reml_fit$prior.weights,
  1,
  dat$y,
  reml_fit$linear.predictors
)
response_error <- dat$y - fitted(reml_fit)[, "mu"]
expect_numeric_equal(
  residuals(reml_fit, "response"), response_error, tolerance = 1e-5
)
expect_numeric_equal(
  residuals(reml_fit, "pearson"),
  response_error / sqrt(diagnostics$variance),
  tolerance = 1e-5
)
expect_numeric_equal(
  reml_fit$deviance,
  sum(residuals(reml_fit, "deviance")^2),
  tolerance = 1e-5
)
log_likelihood <- logLik(reml_fit)
expect_numeric_equal(
  AIC(reml_fit),
  -2 * as.numeric(log_likelihood) + 2 * attr(log_likelihood, "df"),
  tolerance = 1e-5
)

# Both links are logarithmic. The delta method scales the link standard
# errors by the corresponding inverse-link derivative, exp(eta).
new_data <- dat[1:7, ]
link <- predict(reml_fit, newdata = new_data, type = "link", se.fit = TRUE)
response <- predict(
  reml_fit, newdata = new_data, type = "response", se.fit = TRUE
)
expect_numeric_equal(response$fit, exp(link$fit), tolerance = 1e-5)
expect_numeric_equal(
  response$se.fit, response$fit * link$se.fit, tolerance = 1e-5
)

# A single prediction must keep both columns. A saved model must retain
# enough information to reproduce the fitted values after reloading.
one_row <- predict(
  reml_fit, newdata = dat[1, , drop = FALSE], type = "response"
)
expect_identical(dim(one_row), c(1L, 2L))
restored <- unserialize(serialize(reml_fit, NULL))
expect_numeric_equal(
  predict(restored, type = "response"), fitted(reml_fit), tolerance = 1e-5
)

# Estimate one dispersion parameter for all observations ------------------

# Keep the mean smooth and its offset. With ~ 1 for dispersion, only the
# mean needs a smoothing parameter. Every fitted sigma must be the same
# exponentiated intercept, even though the simulated dispersion varies.
constant_fit <- gam(
  list(y ~ s(x, k = 5) + offset(mean_offset), ~ 1),
  data = dat,
  family = family,
  method = "REML"
)
expect_identical(constant_fit$outer.info$conv, "full convergence")
expect_length(constant_fit$sp, 1L)

# The second entry of lpi gives the coefficient indices for log(sigma).
dispersion_column <- attr(model.matrix(constant_fit), "lpi")[[2L]]
expect_length(dispersion_column, 1L)
log_sigma <- coef(constant_fit)[dispersion_column]
sigma <- fitted(constant_fit)[, "sigma"]
expect_true(all(is.finite(sigma) & sigma > 0))
expect_numeric_equal(sigma, rep(exp(log_sigma), nrow(dat)), tolerance = 1e-10)

# Score repeated and reordered predictions at fixed smoothness -------------

# Holding the REML smoothing parameters fixed isolates the two scoring
# rules. Delete rows 4:6 twice and score row 5 in both neighbourhoods.
neighbours <- list(
  a = c(4, 5, 6, 10, 11, 12, 4, 5, 6),
  ma = c(3, 6, 9),
  d = c(5, 11, 12, 5),
  md = c(1, 3, 4),
  jackknife = FALSE
)
setup <- gam(model, data = dat, family = family, method = "REML", fit = FALSE)
for (method in c("NCV", "QNCV")) {
  scored <- gam(
    G = setup,
    sp = reml_fit$sp,
    method = method,
    nei = neighbours,
    gamma = 1.2
  )
  expect_identical(scored$method, method, info = method)
  expect_identical(
    isTRUE(scored$family$qapprox), method == "QNCV", info = method
  )
  expect_true(is.finite(scored$gcv.ubre), info = method)
  expect_true(all(is.finite(coef(scored))), info = method)

  # Follow the line from the training predictors (t = 0) to the reported
  # held-out predictors (t = 1). Sum probabilities on a wide grid to avoid
  # using the family's likelihood or its derivatives as the reference.
  index <- neighbours$d
  training <- scored$linear.predictors[index, , drop = FALSE]
  held_out <- attr(scored$gcv.ubre, "eta.cv")
  log_mass_at <- function(t) {
    eta <- training + t * (held_out - training)
    sum(hp_log_mass(dat$y[index], eta))
  }

  baseline <- log_mass_at(0)
  if (method == "NCV") {
    change <- log_mass_at(1) - baseline
  } else {
    # QNCV uses the quadratic Taylor expansion at t = 0. Moving both log
    # predictors together includes the mixed derivative. Five-point central
    # differences estimate the slope and curvature along that direction.
    h <- 0.01
    minus_two <- log_mass_at(-2 * h)
    minus <- log_mass_at(-h)
    plus <- log_mass_at(h)
    plus_two <- log_mass_at(2 * h)
    slope <- (minus_two - 8 * minus + 8 * plus - plus_two) / (12 * h)
    curvature <- (
      -minus_two + 16 * minus - 30 * baseline + 16 * plus - plus_two
    ) / (12 * h^2)
    change <- slope + curvature / 2
  }

  # gamma scales the change in log likelihood for both criteria.
  expected <- -baseline - 1.2 * change
  expect_numeric_equal(
    scored$gcv.ubre, expected, tolerance = 1e-8, info = method
  )
}

# With one neighbourhood per row, omission removes a whole neighbourhood.
# Check that the remaining rows can be reindexed before optimisation.
missing_data <- dat
missing_data$x[2] <- NA
rows <- seq_len(nrow(dat))
singletons <- list(a = rows, ma = rows, d = rows, md = rows)
complete_setup <- gam(
  model,
  data = missing_data,
  family = family,
  method = "NCV",
  nei = singletons,
  fit = FALSE
)
expect_inherits(complete_setup, "gam.prefit")

# Reject unsupported smoothing parameter maps before fitting --------------

# EFS cannot select one smoothing parameter while the other is fixed at 2.
partly_fixed <- setup
partly_fixed$L <- matrix(c(1, 0), 2, 1)
partly_fixed$sp <- setup$sp[1]
partly_fixed$lsp0 <- c(0, log(2))
expect_error(
  gam(G = partly_fixed, optimizer = "efs", method = "REML"),
  "all smoothing parameters"
)

# Giving the two mean smooths the same id links their penalties. Only the
# outer optimiser can use this reduced map (tested in the secondary suite).
linked <- gam(
  list(y ~ s(x, k = 5, id = 1) + s(z, k = 5, id = 1), ~ s(z, k = 4)),
  data = dat,
  family = family,
  method = "REML",
  fit = FALSE
)
expect_error(
  gam(G = linked, optimizer = "efs", method = "REML"),
  "all smoothing parameters"
)

# Invalid counts, weights, response models and fitting methods ------------

linear <- list(y ~ x + offset(mean_offset), ~ z + offset(dispersion_offset))
intercepts <- list(y ~ 1, ~ 1)
expect_error(
  gam(intercepts, data = data.frame(y = c(0, 0.5)), family = family),
  "integer responses"
)
expect_error(
  gam(intercepts, data = data.frame(y = c(0, 0)), family = family),
  "all-zero"
)
expect_error(
  gam(linear, data = dat, family = family, weights = rep(0, nrow(dat))),
  "positive total"
)
expect_error(
  gam(linear, data = dat, family = family, weights = rep(-1, nrow(dat))),
  "nonnegative"
)
expect_error(gam(y ~ x, data = dat, family = family), "two linear predictors")
expect_error(
  gam(linear, data = dat, family = family, method = "ML"),
  "supports REML"
)
expect_error(
  bam(model, data = dat, family = family, method = "REML"),
  "general|gam\\(\\)"
)
