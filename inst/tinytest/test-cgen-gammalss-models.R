source("helpers.R", local = TRUE)
source("helpers-gen-gammalss.R", local = TRUE)

# Fit a smooth mean to a mixture of exact observations and three kinds of
# censoring. Each of the scale and transformed shape predictors has an
# intercept and a known offset. Larger optimiser comparisons run weekly.
dat <- cgen_gamma_data(100L)
family <- cgen_gammalss(observe = censoring_process(1, 2))
fit <- gam(cgen_gamma_formula, data = dat, family = family, method = "REML")
expect_length(fit$sp, 1L)
check_gamma_fit(fit, dat, "REML", "Censored mean smooth")
check_gamma_scores(cgen_gamma_formula, dat, family, fit$sp)

# The saved model must retain its offsets and observation rule.
restored <- unserialize(serialize(fit, NULL))
expect_numeric_equal(
  predict(restored, dat[2:8, ], type = "response"),
  predict(fit, dat[2:8, ], type = "response"),
  tolerance = 1e-5
)

# The distribution describes uncensored responses. Only the diagnostic
# observation rule should censor simulated observations at 1 and 2.
parameters <- cbind(c(1, 2, 3), 0.7, c(0.4, 1, 2))
ordinary <- gen_gammalss()
values <- c(0.5, 1, 2)
probabilities <- c(0.1, 0.5, 0.9)
expect_numeric_equal(
  family$cdf(values, parameters), ordinary$cdf(values, parameters), 1e-5
)
expect_numeric_equal(
  family$qf(probabilities, parameters),
  ordinary$qf(probabilities, parameters),
  tolerance = 1e-5
)
set.seed(1)
draw <- family$rd(parameters)
set.seed(1)
expect_numeric_equal(draw, ordinary$rd(parameters), 1e-5)

diagnostics <- restored$family$gratia_diagnostics(
  parameters, 1, 1, c(1, 2, 3), NULL
)
reference <- ordinary$gratia_diagnostics(parameters, 1, 1, NULL, NULL)
expect_numeric_equal(diagnostics$mean, parameters[, 1], 1e-5)
expect_numeric_equal(diagnostics$variance, reference$variance, 1e-5)
expect_true(diagnostics$continuous)
expect_false(diagnostics$variance_available)
expect_true(diagnostics$reference_available)
observed <- diagnostics$observe(c(0.1, 1.5, 4))
expect_numeric_equal(observed, c(1, 1.5, 2), 1e-5)
expect_numeric_equal(attr(observed, "censor"), c(-Inf, 1.5, Inf), 1e-5)
expect_numeric_equal(diagnostics$bounds(observed)$upper, c(1, 1.5, Inf), 1e-5)
unknown <- cgen_gammalss()$gratia_diagnostics(parameters, 1, 1, NULL, NULL)
expect_false(unknown$reference_available)

# A zero-weight observation with extreme predictors and an observation
# spanning the full support must both contribute zero through fourth order.
design <- matrix(1, 3, 3)
attr(design, "lpi") <- as.list(1:3)
bounds <- cbind(c(.Machine$double.xmax, 0, 1), c(Inf, Inf, 1))
eta <- matrix(0, 3, 3)
eta[1, ] <- 1000
likelihood <- family$ll(
  bounds, design, numeric(3), c(0, 1, 1), family,
  eta = eta, deriv = 4, ncv = TRUE
)
expect_true(all(likelihood$l0[1:2] == 0))
expect_true(all(likelihood$l1[1:2, ] == 0))
expect_true(all(likelihood$l4[1:2, ] == 0))

# Use the full 200 observations for the two inexpensive comparisons below.
# With no censoring the two families must estimate the same model from
# the same vector of underlying observations.
dat <- cgen_gamma_data()
exact <- dat
exact$y <- dat$underlying
original <- gam(
  cgen_gamma_formula, data = exact, family = ordinary, method = "REML"
)
uncensored <- gam(
  cgen_gamma_formula, data = exact, family = cgen_gammalss(), method = "REML"
)
expect_numeric_equal(coef(original), coef(uncensored), 1e-9)
expect_numeric_equal(logLik(original), logLik(uncensored), 1e-10)
expect_numeric_equal(residuals(original), residuals(uncensored), 1e-5)
expect_numeric_equal(original$null.deviance, uncensored$null.deviance, 1e-5)

# Check the weighted likelihood of a linear mean and constant sigma and r
# against physical replication and a direct four-parameter optimisation.
linear <- list(y ~ x, ~ 1, ~ 1)
dat$count <- rep(c(0, 1, 2, 1), length.out = nrow(dat))
predictors <- function(beta) {
  cbind(beta[1] + beta[2] * dat$x, beta[3], beta[4])
}
check_gamma_weights(linear, dat, family, predictors)

# Invalid thresholds, intervals, case weights and unsupported GAM routes.
invalid <- list(
  zero = cbind(0, 0),
  threshold = cbind(0, -Inf),
  reversed = cbind(2, 1),
  columns = matrix(1, 2, 3)
)
for (case in names(invalid)) {
  expect_error(
    family$prepare.response(invalid[[case]]),
    "positive exact observations|two-column response",
    info = case
  )
}
expect_error(cgen_gammalss(link = list("identity", "log", "log")), "log")
expect_error(cgen_gammalss(observe = 1), "observe must be a function")
check_gamma_errors(cgen_gamma_formula, linear, dat, family)
