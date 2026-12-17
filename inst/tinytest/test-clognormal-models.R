source("helpers.R", local = TRUE)
source("helpers-clognormal.R", local = TRUE)

dat <- clognormal_data()
n <- nrow(dat)
model <- y ~ s(x, k = 7) + offset(off)

# Uncensored observations ------------------------------------------------

# With one smooth and an offset, the default constructor and theta = 0
# should both estimate sigma by REML and return the same coefficients.
exact <- dat
exact$y <- dat$raw
fit <- gam(model, data = exact, family = clognormal(), method = "REML")
zero <- gam(model, data = exact, family = clognormal(0), method = "REML")
sigma <- fit$family$getTheta(TRUE)
expect_numeric_equal(zero$family$getTheta(TRUE), sigma, tolerance = 1e-6)
expect_numeric_equal(coef(zero), coef(fit), tolerance = 1e-6)

# Gaussian regression of log(Y) estimates the log-scale location. Adding
# half its residual variance converts that location to the log mean of Y.
reference <- gam(
  log(y) ~ s(x, k = 7) + offset(off),
  data = exact, family = gaussian(), method = "REML"
)
expect_numeric_equal(sigma, sqrt(reference$sig2), tolerance = 1e-4)
expect_numeric_equal(
  predict(fit), predict(reference) + reference$sig2 / 2, tolerance = 1e-4
)
response <- predict(fit, type = "response", se.fit = TRUE)
link <- predict(fit, se.fit = TRUE)
expect_numeric_equal(
  fitted(fit), predict(fit, type = "response"), tolerance = 1e-6
)
expect_numeric_equal(
  response$se.fit, exp(link$fit) * link$se.fit, tolerance = 1e-6
)
expect_numeric_equal(
  logLik(fit),
  sum(dlnorm(dat$raw, log(fitted(fit)) - sigma^2 / 2, sigma, log = TRUE)),
  tolerance = 1e-6
)

# A linear mean with no offset gives just three parameters. Maximise the
# exact likelihood directly for the intercept, slope and log sigma.
linear <- gam(y ~ x, data = exact, family = clognormal(), method = "ML")
objective <- function(b) {
  location <- b[1] + b[2] * exact$x - exp(2 * b[3]) / 2
  -sum(dlnorm(exact$y, location, exp(b[3]), log = TRUE))
}
optimum <- optim(
  c(0.2, 0, log(0.5)), objective, method = "BFGS",
  control = list(reltol = 1e-12)
)
expect_numeric_equal(coef(linear), optimum$par[1:2], tolerance = 1e-4)
expect_numeric_equal(linear$family$getTheta(), optimum$par[3], tolerance = 1e-4)

# Mixed censoring --------------------------------------------------------

# Fit the same smooth to the original censoring limits and to log limits
# with mgcv's censored Gaussian family. Preserve the infinite markers.
dat$logged <- dat$y
finite <- is.finite(dat$logged)
dat$logged[finite] <- log(dat$logged[finite])
mixed <- gam(model, data = dat, family = clognormal(), method = "REML")
normal <- gam(
  logged ~ s(x, k = 7) + offset(off),
  data = dat, family = cnorm(), method = "REML"
)
normal_sigma <- normal$family$getTheta(TRUE)
expect_numeric_equal(
  mixed$family$getTheta(TRUE), normal_sigma, tolerance = 2e-3
)
expect_numeric_equal(
  predict(mixed), predict(normal) + normal_sigma^2 / 2, tolerance = 2e-3
)
censored <- dat$y[, 1] != dat$y[, 2]
expect_true(all(is.finite(residuals(mixed))))
expect_true(all(is.na(residuals(mixed, "response")[censored])))

# A frequency weight of zero removes a row and two duplicates it. Check
# the log likelihood at fixed sigma and the fitted sigma when estimated.
dat$w <- rep(c(0, 1, 2), length.out = n)
replicated <- dat[rep(seq_len(n), dat$w), ]
weighted <- gam(
  y ~ x, data = dat, weights = w, family = clognormal(0.5), method = "ML"
)
unweighted <- gam(
  y ~ x, data = replicated, family = clognormal(0.5), method = "ML"
)
expect_numeric_equal(coef(weighted), coef(unweighted), tolerance = 1e-5)
expect_numeric_equal(logLik(weighted), logLik(unweighted), tolerance = 1e-5)
expect_error(
  gam(y ~ x, data = dat, weights = rep(-1, n), family = clognormal())
)

# A negative theta supplies the starting sigma for estimation.
estimated <- gam(
  y ~ x, data = dat, weights = w, family = clognormal(-0.4), method = "ML"
)
repeated <- gam(y ~ x, data = replicated, family = clognormal(), method = "ML")
expect_numeric_equal(coef(estimated), coef(repeated), tolerance = 1e-5)
expect_numeric_equal(
  estimated$family$getTheta(), repeated$family$getTheta(), tolerance = 1e-5
)

# The omitted predictor is outside the subset. With na.exclude and the
# full data, its missing residual must be restored in the original row.
incomplete <- dat
incomplete$x[1] <- NA
selected <- gam(
  y ~ x, data = incomplete, subset = seq_len(n) > 5,
  family = clognormal(0.5), method = "ML"
)
expect_true(nobs(selected) == n - 5)
omitted <- gam(
  y ~ x, data = incomplete, family = clognormal(0.5),
  method = "ML", na.action = na.exclude
)
expect_length(residuals(omitted), n)
expect_true(is.na(residuals(omitted)[1]))

# With no intercept, the offset alone determines the null-model mean.
# The separate likelihood scale is always fixed at one.
no_intercept <- gam(
  y ~ 0 + x + offset(off), data = dat,
  family = clognormal(0.5), method = "REML"
)
expect_numeric_equal(
  no_intercept$null.deviance,
  sum(no_intercept$family$dev.resids(dat$y, exp(dat$off), 1)),
  tolerance = 1e-6
)
expect_error(
  gam(
    y ~ s(x, k = 6), data = dat, family = clognormal(),
    method = "REML", scale = 2
  ),
  "likelihood scale is fixed"
)
