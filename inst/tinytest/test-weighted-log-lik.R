source("helpers.R", local = TRUE)

# Mix excluded rows, fractional weights and replicated observations.
# Vary trial totals independently of case weights, including an empty group.
set.seed(123)
n <- 240L
dat <- data.frame(
  x = runif(n),
  w = rep(c(0, 0.5, 1, 3), length.out = n),
  m = rep(10:14, length.out = n)
)
dat$angle <- von_mises()$rd(cbind(sin(dat$x), 3))
dat$y <- rbinom(n, dat$m, rbeta(n, 3, 7)) * rbinom(n, 1, 0.75)
dat$m[3] <- 0
dat$y[3] <- 0
models <- list(
  gam(list(angle ~ x, ~ 1), family = von_mises(),
      data = dat, weights = w, method = "REML"),
  gam(list(cbind(y, m - y) ~ x, ~ 1, ~ 1), family = zibeta_binomial(),
      data = dat, weights = w, method = "REML")
)

have_log_lik <- requireNamespace("gratia", quietly = TRUE) &&
  "log_lik" %in% getNamespaceExports("gratia")
for (fit in models) {
  f <- fit$family
  wt <- fit$prior.weights
  d <- f$gratia_diagnostics(fitted(fit), wt, 1, fit$y, fit$linear.predictors)
  ll <- d$log_lik(fit$y)
  expect_true(all(ll[wt == 0] == 0), info = f$family)
  expect_numeric_equal(sum(ll), logLik(fit), 1e-10, info = f$family)
  expect_numeric_equal(d$diagnostic_residuals(fit$y, "deviance"),
                       residuals(fit, "deviance"), 1e-9, info = f$family)

  # Compare every row with the likelihood used by the fitter, both at
  # the fitted coefficients and at two other sets of distribution parameters.
  X <- predict(fit, type = "lpmatrix")
  draws <- rbind(coef(fit), coef(fit) + 0.2, coef(fit) - 0.15)
  expected <- t(apply(draws, 1, function(b) f$ll(fit$y, X, b, wt, f)$l0))
  expect_scaled_equal(ll, expected[1, ], 1e-10, info = f$family)
  if (have_log_lik) {
    actual <- gratia::log_lik(fit, method = "user", draws = draws)
    expect_identical(dim(actual), dim(expected), info = f$family)
    expect_scaled_equal(actual, expected, 1e-10, info = f$family)
    expect_numeric_equal(rowSums(actual), rowSums(expected), 1e-10, info = f$family)
  }
}

# Impossible observations contribute zero only when excluded. For zero
# successes the saturated log mass is zero, so the squared deviance residual
# should equal minus twice the weighted log mass.
counts <- cbind(c(1, 1, 0), c(5, 5, 6))
pars <- cbind(0.5, 2, c(1, 1, 0.25))
z <- zibeta_binomial()$gratia_diagnostics(pars, c(0, 1, 3), 1, counts, NULL)
ell <- z$log_lik(counts[, 1])
expect_identical(z$log_lik(counts), ell)
expect_true(ell[1] == 0 && ell[2] == -Inf)
# The beta(1, 1) component is uniform on the seven possible counts.
log_p0 <- log(0.25 + 0.75 / 7)
expect_numeric_equal(ell[3], 3 * log_p0, 1e-12)
expect_numeric_equal(z$diagnostic_residuals(rep(0, 3), "deviance")[3],
                     -sqrt(-6 * log_p0), 1e-12)
unweighted <- zibeta_binomial()$gratia_diagnostics(pars, NULL, 1, counts, NULL)
expect_numeric_equal(unweighted$log_lik(0)[3], log_p0, 1e-12)

# At the antipode, twice the concentration can exceed the double range.
vm <- von_mises()
sharp <- cbind(0, c(1e308, 1e308))
expect_identical(vm$gratia_diagnostics(sharp, c(0, 1))$log_lik(c(pi, pi)),
                 c(0, -Inf))

# At the cut both tan-half directions round to -pi. Their displacements
# of +/-2e-150 still cost two log-density units at concentration 1e300.
eta <- cbind(c(1e150, -1e150), log(1e300))
mu <- cbind(2 * atan(eta[, 1]), exp(eta[, 2]))
peak <- (log(1e300) - log(2 * pi)) / 2
cut <- vm$gratia_diagnostics(mu, c(0.5, 2), eta = eta)
expect_numeric_equal(cut$log_lik(c(-pi, pi)), c(0.5, 2) * (peak - 2), 1e-12)

# The identity link already gives an angle, even beyond one full turn.
vm <- von_mises(link = c("identity", "log"))
eta <- cbind(c(0.5, 2 * pi + 0.5), log(3))
mu <- cbind(c(0.5, 0.5), 3)
ell <- 3 * cos(0.5) - log(2 * pi * besselI(3, 0))
expect_numeric_equal(vm$gratia_diagnostics(mu, 2, eta = eta)$log_lik(0),
                     rep(2 * ell, 2), 1e-12)
expect_numeric_equal(vm$gratia_diagnostics(mu, NULL)$log_lik(0),
                     rep(ell, 2), 1e-12)
