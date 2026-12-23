source(system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
       local = TRUE)

set.seed(42)
n <- 60L
dat <- data.frame(x = runif(n), m = sample(10:30, n, replace = TRUE))
dat$z <- rbeta(n, 2, 4)
dat$k <- rbinom(n, dat$m, dat$z)
dat$w <- rep(c(0, 0.5, 1, 2), length.out = n)
models <- list(
  betals = gam(list(z ~ x, ~ 1), family = betals(),
               data = dat, weights = w, method = "REML"),
  betabinomial = gam(list(cbind(k, m - k) ~ x, ~ 1), family = beta_binomial(),
                     data = dat, weights = w, method = "REML")
)

have_gratia <- requireNamespace("gratia", quietly = TRUE) &&
  exists("extend_family_distribution", envir = asNamespace("gratia"), inherits = FALSE)

for (name in names(models)) {
  fit <- models[[name]]
  mu <- fitted(fit)[, 1]
  phi <- fitted(fit)[, 2]
  a <- mu * phi
  b <- (1 - mu) * phi

  # At y = 1/2 the saturated beta mean is 1/2 by symmetry. For zero
  # successes the saturated beta-binomial probability is one.
  if (name == "betals") {
    draw <- rep(0.5, n)
    log_ratio <- dbeta(draw, phi / 2, phi / 2, log = TRUE) -
      dbeta(draw, a, b, log = TRUE)
    reference <- sign(draw - mu) * sqrt(2 * dat$w * log_ratio)
  } else {
    draw <- numeric(n)
    reference <- -sqrt(2 * dat$w * (lbeta(a, b) - lbeta(a, b + dat$m)))
  }

  factory <- fit$family$gratia_diagnostics
  d <- factory(fitted(fit), fit$prior.weights, 1, fit$y, fit$linear.predictors)
  expect_true(is.function(d$diagnostic_residuals), info = name)
  changed <- fit
  changed$y <- draw
  expect_numeric_equal(residuals(changed), reference, 1e-7, info = name)
  if (!have_gratia) next

  # Hold the reference draws fixed, leaving the observed response alone.
  # Each envelope then collapses to the sorted residuals of the draw.
  # The worm plot subtracts its theoretical quantiles from both limits.
  fit$family$gratia_diagnostics <- function(...) {
    out <- factory(...)
    out$rd <- function() draw
    out
  }
  qq <- gratia::qq_plot(fit, type = "deviance", method = "simulate",
                        n_simulate = 3L, seed = 12)$data
  worm <- gratia::worm_plot(fit, type = "deviance", method = "simulate",
                            n_simulate = 3L, seed = 12)$data
  for (bound in c("lower", "upper")) {
    expect_numeric_equal(qq[[bound]], sort(reference), 1e-7,
                         info = paste(name, "QQ", bound))
    expect_numeric_equal(worm[[bound]] + worm$theoretical, sort(reference),
                         1e-7, info = paste(name, "worm", bound))
  }
}
