source("helpers.R", local = TRUE)
source("helpers-clognormal.R", local = TRUE)

dat <- clognormalls_data()
n <- nrow(dat)

# Constant versus varying log SD -----------------------------------------

# A second formula of ~ 1 estimates a single log SD. With a linear mean
# and no smoothing parameters, the uncensored fit should agree with ML
# estimation of sigma as the extended family's parameter.
exact <- dat
exact$y <- exact$raw
constant <- gam(
  list(y ~ x + offset(off1), ~ 1), data = exact,
  family = clognormalls(), method = "REML"
)
extended <- gam(
  y ~ x + offset(off1), data = exact, family = clognormal(), method = "ML"
)
expect_numeric_equal(fitted(constant)[, 1], fitted(extended), tolerance = 1e-4)
expect_numeric_equal(
  fitted(constant)[, 2], rep(extended$family$getTheta(TRUE), n),
  tolerance = 1e-4
)
expect_numeric_equal(logLik(constant), logLik(extended), tolerance = 1e-5)

# Estimate separate smooths for log mean and log SD, each with its own
# offset. Use all four censoring patterns and reuse the fit for diagnostics,
# scoring and simulation. The weekly suite selects smoothness by NCV.
reml <- gam(
  clognormalls_model, data = dat, family = clognormalls(), method = "REML"
)
check_clognormalls_fit(reml, dat$y, "REML", "two smooths with offsets")

# Reconstruct the NCV criterion and its derivative ------------------------

# Reverse the prediction rows in each group of four. Re-evaluating the
# reported predictors with the same reordered censoring limits exposes
# index errors even when fitted values on the original rows are correct.
family <- clognormalls()
family$qapprox <- FALSE
setup <- gam(clognormalls_model, data = dat, family = family, fit = FALSE)
neighbours <- clognormalls_neighbours(n)
X <- predict(reml, type = "lpmatrix")
beta <- coef(reml)
weights <- rep(1, n)
direction <- matrix(seq(-0.05, 0.05, length.out = length(beta)), ncol = 1)

# Supply an identity penalty and recompute the likelihood curvature as
# coefficients move. Only the analytic derivative requires third derivatives.
score <- function(step, gamma = 1, gradient = FALSE) {
  b <- beta + step * direction[, 1]
  likelihood <- family$ll(
    dat$y, X, b, weights, family, offset = setup$offset,
    deriv = if (gradient) 3 else 1,
    d1b = if (gradient) direction else NULL, ncv = TRUE
  )
  likelihood$gamma <- gamma
  hessian <- -likelihood$lbb + diag(1, length(b))
  family$ncv(
    X, dat$y, weights, neighbours, b, family, likelihood,
    R = chol(hessian), offset = setup$offset, dH = likelihood$d1H,
    db = if (gradient) direction else NULL, deriv = gradient
  )
}
cv <- score(0)
rows <- neighbours$d
held_out <- attr(cv$NCV, "eta.cv")
observations <- dat$y[rows, , drop = FALSE]
held_out_loglik <- sum(lognormal_log_likelihood(observations, held_out))
expect_numeric_equal(cv$NCV, -held_out_loglik, tolerance = 1e-6)

# Gamma inflates the held-out loss relative to the full-data loss. The
# latter must include both offsets and use the same prediction rows.
training <- predict(reml)[rows, , drop = FALSE]
training_loglik <- sum(lognormal_log_likelihood(observations, training))
inflated <- score(0, gamma = 1.3)
expect_numeric_equal(
  inflated$NCV, -1.3 * held_out_loglik + 0.3 * training_loglik,
  tolerance = 1e-6
)
gradient <- score(0, gradient = TRUE)
h <- 1e-4
expect_numeric_equal(
  gradient$NCV1, (score(h)$NCV - score(-h)$NCV) / (2 * h), tolerance = 1e-5
)

# Frequency weights and independent likelihood maximisation ---------------

# With one linear term per predictor, the four coefficients can be
# estimated by direct optimisation. First verify that frequency weights
# give the same estimates as omission and replication of complete rows.
linear <- list(y ~ x, ~ z)
dat$w <- rep(c(0, 1, 2), length.out = n)
weighted <- gam(
  linear, data = dat, weights = w, family = clognormalls(), method = "REML"
)
replicated <- dat[rep(seq_len(n), dat$w), ]
unweighted <- gam(
  linear, data = replicated, family = clognormalls(), method = "REML"
)
expect_numeric_equal(coef(weighted), coef(unweighted), tolerance = 1e-5)
expect_numeric_equal(logLik(weighted), logLik(unweighted), tolerance = 1e-5)

objective <- function(b) {
  eta <- cbind(b[1] + b[2] * dat$x, b[3] + b[4] * dat$z)
  -sum(lognormal_log_likelihood(dat$y, eta, dat$w))
}
optimum <- optim(
  as.numeric(coef(weighted)) + 0.01, objective,
  method = "BFGS", control = list(reltol = 1e-12)
)
expect_numeric_equal(coef(weighted), optimum$par, tolerance = 1e-4)
expect_numeric_equal(logLik(weighted), -optimum$value, tolerance = 1e-6)

# Missing rows, prediction and simulation --------------------------------

# Removing an incomplete row must also remove its censoring bounds.
# na.exclude restores that row's position when returning residuals.
dat$x[1] <- NA
omitted <- gam(
  linear, data = dat, family = clognormalls(),
  method = "REML", na.action = na.exclude
)
expect_true(nobs(omitted) == n - 1L)
expect_length(residuals(omitted), n)
expect_true(is.na(residuals(omitted)[1]))
selected <- gam(
  linear, data = dat, family = clognormalls(),
  method = "REML", subset = seq_len(n) > 4L
)
expect_true(nobs(selected) == n - 4L)

# Reloading the model should preserve predictions without a response.
restored <- unserialize(serialize(reml, NULL))
new_data <- dat[2:8, c("x", "z", "off1", "off2")]
expect_numeric_equal(
  predict(restored, new_data, type = "response"),
  predict(reml, new_data, type = "response"),
  tolerance = 1e-6
)

# Each row has its own mean and sigma. Check both tails, the median and
# the simulated values obtained with the same seed in base R.
parameters <- fitted(reml)
for (lower in c(TRUE, FALSE)) {
  quantile <- family$qf(-20, parameters, lower.tail = lower, log.p = TRUE)
  expect_numeric_equal(
    family$cdf(quantile, parameters, lower.tail = lower, logp = TRUE),
    rep(-20, n), tolerance = 1e-6, info = paste("lower tail", lower)
  )
}
location <- log(parameters[, 1]) - parameters[, 2]^2 / 2
expect_numeric_equal(
  family$qf(0.5, parameters), exp(location), tolerance = 1e-6
)
set.seed(10)
simulated <- reml$family$rd(parameters)
set.seed(10)
expect_numeric_equal(
  simulated, rlnorm(n, location, parameters[, 2]), tolerance = 1e-6
)

# Unsupported links, weights, shared coefficients and BAM ----------------

expect_error(clognormalls(link = "log"), "requires two")
expect_error(clognormalls(link = list("log", "identity")), "requires two")
expect_error(
  gam(linear, data = dat, weights = rep(-1, n), family = clognormalls())
)
expect_error(
  gam(linear, data = dat, weights = rep(0, n), family = clognormalls())
)
expect_error(
  gam(list(y ~ 1, ~ 1, 1 + 2 ~ x - 1), data = dat, family = clognormalls()),
  "shared predictor coefficients"
)
expect_error(bam(clognormalls_model, data = dat, family = clognormalls()))
