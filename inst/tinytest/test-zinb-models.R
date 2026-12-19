source("helpers.R", local = TRUE)
source("helpers-zinb.R", local = TRUE)

moments <- getFromNamespace(".zinb_moments", "inlaws")
log_jet <- getFromNamespace(".zinb_logjet", "inlaws")
intercepts <- list(y ~ 1, ~ 1, ~ 1)

# A nearly certain positive count can put the saturated mean at the upper
# endpoint. Rounding exp(log(y)) down used to make postprocessing fail.
set.seed(1)
high <- data.frame(x = runif(100), y = rbinom(100, 1, .6) *
                   rnbinom(100, mu = 80, size = 35))
high_fit <- gam(intercepts, data = high, family = zanb(), method = "REML")
expect_true(is.finite(high_fit$deviance))
expect_scaled_equal(high_fit$deviance, high_fit$null.deviance, 1e-7)

# At size one the truncated geometric mean is mu + 1. Check also a tiny
# size against a direct maximisation of the truncated NB log mass.
saturated <- getFromNamespace(".zinb_saturated", "inlaws")
counts <- c(0, 1, 2, 80, 120, 4)
sizes <- c(2, 1e-14, 1, 35, 40, 1e-14)
tiny <- optimize(function(u) {
  dnbinom(4, size = 1e-14, mu = exp(u), log = TRUE) -
    pnbinom(0, size = 1e-14, mu = exp(u), lower.tail = FALSE, log.p = TRUE)
}, c(-45, -15), maximum = TRUE, tol = 1e-9)
reference <- c(0, 0, log(0.25), dnbinom(counts[4:5], size = sizes[4:5],
               mu = counts[4:5], log = TRUE), tiny$objective)
expect_scaled_equal(saturated(counts, sizes, TRUE), reference, 1e-9)

# A sample of ones lacks both zeros and variation among the positives.
# Initialisation must report both problems before attempting a fit.
initial_warnings <- function(family) {
  design <- matrix(1, 2, 3)
  attr(design, "lpi") <- list(1, 2, 3)
  messages <- character()
  withCallingHandlers(
    family$init(
      c(1, 1), design, matrix(0, 0, 3), c(1, 1), NULL, c(0, 0, 0), family
    ),
    warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  messages
}

for (name in names(zinb_families)) {
  family <- zinb_families[[name]]()
  hurdle <- name == "hurdle"
  dat <- zinb_data(family)

  # Fit the count smooth by REML, with separate offsets for count mean,
  # component probability and size. Reuse this fit for all diagnostics.
  fit <- gam(
    zinb_model, data = dat, family = family, method = "REML",
    optimizer = c("outer", "newton")
  )
  expect_identical(fit$outer.info$conv, "full convergence", info = name)
  expect_length(fit$sp, 1L, info = name)
  expect_true(all(is.finite(fit$Vp)), info = name)
  expect_identical(colnames(fitted(fit)), c("mu", "p", "theta"), info = name)
  likelihood <- logLik(fit)
  rows <- log_jet(dat$y, fit$linear.predictors, hurdle)$l0
  expect_scaled_equal(as.numeric(likelihood), sum(rows), 1e-6, info = name)
  expect_scaled_equal(
    AIC(fit), -2 * as.numeric(likelihood) + 2 * attr(likelihood, "df"),
    1e-6, info = name
  )
  expect_scaled_equal(
    fit$deviance, sum(residuals(fit, "deviance")^2), 1e-6, info = name
  )

  # Residuals use the marginal mean and variance, including the zero
  # process. The negative binomial component alone gives different values.
  target <- moments(fitted(fit), hurdle)
  error <- dat$y - target$mean
  expect_scaled_equal(residuals(fit, "response"), error, 1e-6, info = name)
  expect_scaled_equal(
    residuals(fit, "pearson"), error / sqrt(target$variance), 1e-6, info = name
  )
  expect_scaled_equal(
    residuals(fit, "scaled.pearson"), residuals(fit, "pearson"),
    1e-6, info = name
  )

  # For its NCV jackknife, mgcv replaces fitted.values while leaving the
  # original linear.predictors in place. Check against the held-out mass.
  # At y = 1 the saturated hurdle mass tends to one as the NB mean tends
  # to zero. The saturated mixture is an ordinary NB with mean one.
  held <- list(
    family = family, y = c(0, 1, 0), prior.weights = c(2, 0.5, 0),
    fitted.values = cbind(c(2, 0.8, 1), c(0.7, 0.3, 0.4), c(1, 2, 3)),
    linear.predictors = matrix(0, 3, 3)
  )
  pars <- held$fitted.values
  mass <- zinb_mass(held$y, pars[, 1], pars[, 2], pars[, 3], hurdle)
  saturated <- c(1, if (hurdle) 1 else dnbinom(1, mu = 1, size = 2), 1)
  reference <- c(-1, 1, -1) * sqrt(2 * held$prior.weights * log(saturated / mass))
  expect_scaled_equal(family$residuals(held), reference, 1e-10, info = name)
  # A zero-weight size that underflows must never reach the saturated
  # hurdle likelihood solver. Unrelated CV predictors cannot override mu.
  held$y[3] <- 3
  held$fitted.values[3, 3] <- 0
  held$gcv.ubre <- structure(0, eta.cv = matrix(1, 3, 3))
  expect_scaled_equal(family$residuals(held), reference, 1e-10, info = name)

  # Recovering the logit from p = 0 would give an infinite residual.
  # Keep a matching finite predictor for both full and held-out fits.
  rare <- list(
    family = family, y = 1, prior.weights = 1,
    fitted.values = matrix(c(1, 0, 1), 1),
    linear.predictors = matrix(c(0, -800, 0), 1)
  )
  reference <- sqrt(2 * (800 + if (hurdle) log(2) else 0))
  expect_scaled_equal(family$residuals(rare), reference, 1e-10, info = name)
  rare$gcv.ubre <- structure(0, eta.cv = rare$linear.predictors)
  rare$linear.predictors[1, 2] <- 0
  expect_scaled_equal(family$residuals(rare), reference, 1e-10, info = name)

  # The first three columns apply inverse links and the delta method. The
  # last three give the marginal mean, variance and probability of zero.
  new_data <- dat[1:7, ]
  response <- predict(fit, new_data, type = "response", se.fit = TRUE)
  link <- predict(fit, new_data, type = "link", se.fit = TRUE)
  parameters <- response$fit[, 1:3]
  expected <- cbind(
    exp(link$fit[, 1]), plogis(link$fit[, 2]), exp(link$fit[, 3])
  )
  expect_scaled_equal(parameters, expected, 1e-6, info = name)
  slopes <- cbind(
    parameters[, 1], parameters[, 2] * (1 - parameters[, 2]), parameters[, 3]
  )
  expect_scaled_equal(
    response$se.fit[, 1:3], link$se.fit * slopes, 1e-6, info = name
  )
  expect_scaled_equal(response$fit[, 4], target$mean[1:7], 1e-6, info = name)
  expect_scaled_equal(
    response$fit[, 5], target$variance[1:7], 1e-6, info = name
  )
  expect_scaled_equal(
    response$fit[, 6], family$cdf(0, parameters), 1e-6, info = name
  )
  one <- predict(fit, new_data[1, , drop = FALSE], type = "response")
  expect_identical(dim(one), c(1L, 6L), info = name)

  # The sampler must invert the CDF using one uniform draw per row.
  set.seed(1)
  draws <- family$rd(parameters)
  set.seed(1)
  expected <- family$qf(runif(nrow(parameters)), parameters)
  expect_scaled_equal(draws, expected, 1e-6, info = name)
  expect_length(draws, 7L, info = name)
  expect_true(all(draws >= 0 & draws == floor(draws)), info = name)
  expect_length(family$rd(parameters[1, , drop = FALSE]), 1L, info = name)
  for (p in c(0.2, 0.8)) {
    label <- paste(name, "fitted quantile", p)
    q <- family$qf(p, parameters)
    expect_true(all(family$cdf(q, parameters) >= p - 1e-12), info = label)
    expect_true(all(family$cdf(q - 1, parameters) < p + 1e-12), info = label)
  }

  # With three intercepts there is no smoothing penalty. Direct maximisation
  # of the count probabilities must reproduce all three coefficients.
  constant <- gam(intercepts, data = dat, family = family, method = "REML")
  negative_log_likelihood <- function(beta) {
    mu <- exp(beta[1])
    p <- plogis(beta[2])
    theta <- exp(beta[3])
    zero <- dnbinom(0, mu = mu, size = theta)
    log_mass <- dnbinom(dat$y, mu = mu, size = theta, log = TRUE)
    log_zero <- if (hurdle) log1p(-p) else log(1 - p + p * zero)
    correction <- if (hurdle) log1p(-zero) else 0
    -sum(ifelse(dat$y == 0, log_zero, log(p) + log_mass - correction))
  }
  optimum <- optim(
    coef(constant) + 0.05, negative_log_likelihood,
    method = "BFGS", control = list(reltol = 1e-12)
  )
  expect_identical(optimum$convergence, 0L, info = name)
  expect_scaled_equal(coef(constant), optimum$par, 5e-4, info = name)

  if (hurdle) {
    # The hurdle likelihood factors into a Bernoulli event and a truncated
    # negative binomial for positive observations. Fit each part separately.
    expect_scaled_equal(
      plogis(coef(constant)[2]), mean(dat$y > 0), 1e-6, info = name
    )
    positive <- dat$y[dat$y > 0]
    truncated <- function(beta) {
      mu <- exp(beta[1])
      theta <- exp(beta[2])
      log_mass <- dnbinom(positive, mu = mu, size = theta, log = TRUE)
      zero <- dnbinom(0, mu = mu, size = theta)
      -sum(log_mass - log1p(-zero))
    }
    optimum <- optim(
      coef(constant)[c(1, 3)] + 0.05, truncated,
      method = "BFGS", control = list(reltol = 1e-12)
    )
    expect_identical(optimum$convergence, 0L, info = name)
    expect_scaled_equal(coef(constant)[c(1, 3)], optimum$par, 5e-4, info = name)
  }

  # Reject non-count responses, unidentified all-zero samples, missing
  # predictors and weights that remove every observation.
  expect_error(
    gam(intercepts, data = data.frame(y = c(0, 0.5)), family = family),
    "integer counts", info = name
  )
  expect_error(
    gam(intercepts, data = data.frame(y = c(0, 0)), family = family),
    "all-zero", info = name
  )
  expect_error(
    gam(y ~ x, data = dat, family = family), "three linear predictors",
    info = name
  )
  expect_error(
    gam(intercepts, data = dat, weights = rep(0, nrow(dat)), family = family),
    "positive-weight", info = name
  )
  warnings <- initial_warnings(family)
  expect_length(warnings, 2L, info = name)
  expect_true(any(grepl("no observed zeros", warnings)), info = name)
  expect_true(any(grepl("positive counts are all one", warnings)), info = name)
}
expect_error(zinb(list("identity", "logit", "log")), "links")
expect_error(zanb(list("log", "log")), "links")
