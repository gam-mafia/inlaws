source("helpers.R", local = TRUE)

moments <- getFromNamespace(".cmp_moments", "inlaws")

# Independent sums, with support extended past the adaptive algorithm's support.
grid <- expand.grid(
  mu = c(1e-6, 0.01, 0.2, 1, 2.5, 10, 100),
  nu = c(0.1, 0.3, 1, 3, 10, 30)
)
for (i in seq_len(nrow(grid))) {
  m <- grid$mu[i]
  nu <- grid$nu[i]
  z <- moments(m, nu)[[1]]
  j <- 0:(max(z$y) + 100)
  lp <- j * z$a - nu * lgamma(j + 1)
  w <- exp(lp - max(lp))
  p <- w / sum(w)
  expect_true(abs(z$mean - m) <= 1e-9 * m, info = paste("index", i))
  expect_reference_equal(
    z$logZ,
    max(lp) + log(sum(w)),
    tolerance = 1e-7,
    info = paste("index", i)
  )
  expect_reference_equal(
    z$variance,
    sum(p * (j - m)^2),
    tolerance = 1e-7,
    info = paste("index", i)
  )
  expect_reference_equal(
    z$p,
    p[match(z$y, j)],
    tolerance = 1e-7,
    info = paste("index", i)
  )
}

# Observation-specific dispersion must work for the location-scale family.
expect_reference_equal(
  vapply(moments(c(0.1, 2, 10), c(0.2, 1, 5)), `[[`, numeric(1), "mean"),
  c(0.1, 2, 10),
  tolerance = 1e-7
)

# Analytic derivatives, checked by independent differencing of neighbouring
# likelihood values and lower-order analytic derivatives (not fourth differences).
f <- cmp(control = list(sum_tol = 1e-12, mean_tol = 1e-12))
y <- c(0, 1, 3, 8)
mu <- c(0.2, 0.8, 2.5, 10)
w <- c(0.5, 1, 2, 1)
for (nu in c(0.3, 1, 3)) {
  th <- log(nu)
  h <- 1e-5
  d <- f$Dd(y, mu, th, w, 2)
  plus <- f$Dd(y, mu + h, th, w, 2)
  minus <- f$Dd(y, mu - h, th, w, 2)
  tp <- f$Dd(y, mu, th + h, w, 2)
  tm <- f$Dd(y, mu, th - h, w, 2)
  checks <- list(
    Dmu = (f$dev.resids(y, mu + h, w, th) - f$dev.resids(y, mu - h, w, th)) /
      (2 * h),
    Dmu2 = (plus$Dmu - minus$Dmu) / (2 * h),
    Dmu3 = (plus$Dmu2 - minus$Dmu2) / (2 * h),
    Dmu4 = (plus$Dmu3 - minus$Dmu3) / (2 * h),
    Dth = (f$dev.resids(y, mu, w, th + h) - f$dev.resids(y, mu, w, th - h)) /
      (2 * h),
    Dth2 = (tp$Dth - tm$Dth) / (2 * h),
    Dmuth = (tp$Dmu - tm$Dmu) / (2 * h),
    Dmu2th = (tp$Dmu2 - tm$Dmu2) / (2 * h),
    Dmuth2 = (tp$Dmuth - tm$Dmuth) / (2 * h),
    Dmu2th2 = (tp$Dmu2th - tm$Dmu2th) / (2 * h),
    Dmu3th = (tp$Dmu3 - tm$Dmu3) / (2 * h)
  )
  for (nm in names(checks)) {
    expect_reference_equal(
      d[[nm]],
      checks[[nm]],
      tolerance = 2e-6,
      info = paste("nu", nu)
    )
  }
  s <- f$ls(y, w, th, 1)
  sp <- f$ls(y, w, th + h, 1)
  sm <- f$ls(y, w, th - h, 1)
  expect_reference_equal(
    s$lsth1,
    (sp$ls - sm$ls) / (2 * h),
    tolerance = 2e-6,
    info = paste("nu", nu)
  )
  expect_reference_equal(
    s$lsth2,
    (sp$lsth1 - sm$lsth1) / (2 * h),
    tolerance = 2e-6,
    info = paste("nu", nu)
  )
  expect_reference_equal(
    sum(s$LSTH1),
    s$lsth1,
    tolerance = 1e-7,
    info = paste("nu", nu)
  )
  expect_reference_equal(
    sum(f$dev.resids(y, mu, w, th)) / 2 - s$ls,
    f$aic(y, mu, theta = th, wt = w, dev = NULL) / 2,
    tolerance = 1e-7,
    info = paste("nu", nu)
  )
  # Expected curvature and its mixed derivative, averaging over an independent PMF.
  z <- moments(2, nu)[[1]]
  j <- z$y
  dj <- f$Dd(j, rep(2, length(j)), th, 1, 2)
  expect_reference_equal(
    sum(z$p * dj$Dmu),
    0,
    tolerance = 1e-7,
    info = paste("nu", nu)
  )
  expect_reference_equal(
    sum(z$p * dj$Dmu2),
    dj$EDmu2[1],
    tolerance = 1e-7,
    info = paste("nu", nu)
  )
  expect_reference_equal(
    sum(z$p * dj$Dmu3),
    dj$EDmu3[1],
    tolerance = 1e-7,
    info = paste("nu", nu)
  )
  expect_reference_equal(
    sum(z$p * dj$Dmu2th),
    dj$EDmu2th[1],
    tolerance = 1e-7,
    info = paste("nu", nu)
  )
}

# Poisson identity including offset, non-unit weights, smoothing and diagnostics.
set.seed(240925)
dat <- data.frame(x = runif(90), exposure = runif(90, 0.5, 2))
dat$mu <- exp(0.3 + sin(6 * dat$x)) * dat$exposure
dat$y <- rpois(90, dat$mu)
dat$w <- rep(c(0, 0.5, 1, 2, 1), length.out = 90)
form <- y ~ s(x, k = 6) + offset(log(exposure))
poisson_fit <- gam(
  form,
  data = dat,
  weights = w,
  family = poisson(),
  method = "REML"
)
cmp_fit <- gam(form, data = dat, weights = w, family = cmp(1), method = "REML")
expect_reference_equal(coef(cmp_fit), coef(poisson_fit), tolerance = 2e-5)
expect_reference_equal(cmp_fit$sp, poisson_fit$sp, tolerance = 2e-5)
expect_reference_equal(fitted(cmp_fit), fitted(poisson_fit), tolerance = 2e-5)
expect_reference_equal(
  as.numeric(logLik(cmp_fit)),
  as.numeric(logLik(poisson_fit)),
  tolerance = 2e-6
)
expect_reference_equal(cmp_fit$deviance, poisson_fit$deviance, tolerance = 2e-6)
expect_reference_equal(
  cmp_fit$null.deviance,
  poisson_fit$null.deviance,
  tolerance = 2e-6
)
expect_reference_equal(AIC(cmp_fit), AIC(poisson_fit), tolerance = 2e-6)
expect_reference_equal(
  residuals(cmp_fit, type = "deviance"),
  residuals(poisson_fit, type = "deviance"),
  tolerance = 2e-5
)
expect_reference_equal(
  predict(cmp_fit, newdata = dat[1:8, ], type = "response"),
  fitted(cmp_fit)[1:8],
  tolerance = 1e-7
)
expect_true(all(is.finite(predict(cmp_fit, se.fit = TRUE)$se.fit)))

# With no intercept, the null model predicts the exposure in every row.
no_intercept <- gam(
  y ~ x - 1 + offset(log(exposure)),
  data = dat,
  weights = w,
  family = cmp(1),
  method = "REML"
)
expect_reference_equal(
  no_intercept$null.deviance,
  sum(poisson()$dev.resids(dat$y, dat$exposure, dat$w)),
  tolerance = 1e-7
)
pp <- cmp(1)
expect_reference_equal(
  pp$variance(c(0.01, 1, 10)),
  c(0.01, 1, 10),
  tolerance = 1e-7
)
expect_length(pp$variance(numeric()), 0L)
expect_length(pp$qf(numeric(), 1), 0L)
expect_true(pp$aic(2, 1, wt = 0, dev = 0) == 0)
expect_reference_equal(
  pp$cdf(c(-1, 0, 3, Inf), c(0.1, 0.2, 2, 10)),
  ppois(c(-1, 0, 3, Inf), c(0.1, 0.2, 2, 10)),
  tolerance = 1e-7
)
expect_reference_equal(
  pp$cdf(3, 2, logp = TRUE),
  ppois(3, 2, log.p = TRUE),
  tolerance = 1e-7
)
expect_reference_equal(
  pp$qf(c(0.01, 0.5, 0.9), c(0.1, 2, 10)),
  qpois(c(0.01, 0.5, 0.9), c(0.1, 2, 10)),
  tolerance = 1e-7
)
expect_true(pp$qf(0, 2) == 0)
expect_true(is.infinite(pp$qf(1, 2)))
expect_true(pp$qf(1, 0) == 0)
expect_true(pp$cdf(0, 0) == 1)
expect_true(pp$cdf(-1, 0) == 0)
expect_true(is.na(pp$cdf(NA, 1)))
expect_reference_equal(
  pp$dev.resids(c(0, 1000), c(0.2, Inf), c(1, 0)),
  c(0.4, 0),
  tolerance = 1e-7
)
expect_true(all(vapply(
  pp$Dd(1000, Inf, 0, 0, 2),
  function(x) x == 0,
  logical(1)
)))
set.seed(2)
ss <- replicate(2, cmp_fit$family$rd(fitted(cmp_fit)))
expect_identical(dim(ss), c(90L, 2L))
expect_true(all(ss >= 0))
expect_true(all(ss == floor(ss)))

# A negative starting value asks for estimation. A positive value fixes nu.
expect_true(cmp(-2)$getTheta(TRUE) == 2)
expect_true(cmp(-2)$n.theta == 1L)
expect_true(cmp(2)$n.theta == 0L)
expect_true(cmp(0)$n.theta == 1L)

# Invalid control values and counts must fail before fitting.
expect_error(cmp(link = "identity"), "log link")
expect_error(cmp(theta = NA_real_), "finite")
expect_error(cmp(control = list(typo = 1)), "control")
expect_error(cmp(control = list(max_terms = 1.5)), "control")
expect_error(cmp(control = list(sum_tol = 0)), "control")
expect_error(cmp(control = list(max_terms = 5))$variance(20), "max_terms")
expect_error(cmp(2, control = list(max_iter = 1))$variance(2), "max_iter")
expect_error(cmp(1)$qf(1.2, 2), "probabilities")
expect_error(
  gam(c(0, 1, 2, 3, 4) ~ 1, family = cmp(1), method = "REML", scale = 2),
  "scale is fixed"
)
expect_error(
  gam(c(0, 0.5, 1) ~ 1, family = cmp(1), method = "REML"),
  "integers"
)
expect_error(gam(c(-1, 1, 2) ~ 1, family = cmp(1), method = "REML"), "integers")
expect_error(
  gam(c(0, 1, 2) ~ 1, weights = c(1, -1, 1), family = cmp(1), method = "REML"),
  "negative|nonnegative"
)
expect_error(
  gam(rep(0, 5) ~ 1, family = cmp(1), method = "REML"),
  "positive count"
)
