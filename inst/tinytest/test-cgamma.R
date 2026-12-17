source("helpers.R", local = TRUE)

# Richardson differentiation avoids a dependency on a differentiation package.
first <- function(f, x, h = 1e-4) {
  d1 <- (f(x + h) - f(x - h)) / (2 * h)
  d2 <- (f(x + h / 2) - f(x - h / 2)) / h
  (4 * d2 - d1) / 3
}
second <- function(f, x, h = 0.002) {
  d1 <- (f(x + h) - 2 * f(x) + f(x - h)) / h^2
  d2 <- (f(x + h / 2) - 2 * f(x) + f(x - h / 2)) / (h / 2)^2
  (4 * d2 - d1) / 3
}

# All censoring cases, including support endpoints, uninformative observations,
# a narrow interval, and a zero-weight row.
y <- cbind(
  c(0.8, 0.5, 3, 0.7, 0, 0, 1, 2),
  c(0.8, -Inf, Inf, 1.4, 0.2, Inf, 1 + 1e-9, -Inf)
)
mu <- c(0.9, 1.2, 2, 1, 1, 1, 0.8, 2)
w <- c(1, 0.3, 2, 1, 1, 1, 1, 0)
fam <- cgamma()
for (phi in c(0.1, 0.7, 3)) {
  th <- log(phi)
  d <- fam$Dd(y, mu, th, w, 2)
  expect_reference_equal(
    d$Dmu,
    first(function(e) fam$dev.resids(y, mu + e, w, th), 0),
    tolerance = 2e-6
  )
  expect_reference_equal(
    d$Dth,
    first(function(t) fam$dev.resids(y, mu, w, t), th),
    tolerance = 2e-6
  )
  for (pair in list(c("Dmu2", "Dmu"), c("Dmu3", "Dmu2"), c("Dmu4", "Dmu3"))) {
    expect_reference_equal(
      d[[pair[1]]],
      first(function(e) fam$Dd(y, mu + e, th, w, 2)[[pair[2]]], 0),
      tolerance = 2e-6,
      info = paste("pair", paste(pair, collapse = ","))
    )
  }
  for (pair in list(
    c("Dth2", "Dth"),
    c("Dmuth", "Dmu"),
    c("Dmuth2", "Dmuth"),
    c("Dmu2th", "Dmu2"),
    c("Dmu2th2", "Dmu2th"),
    c("Dmu3th", "Dmu3")
  )) {
    expect_reference_equal(
      d[[pair[1]]],
      first(function(t) fam$Dd(y, mu, t, w, 2)[[pair[2]]], th),
      tolerance = 2e-6,
      info = paste("pair", paste(pair, collapse = ","))
    )
  }
  sat <- fam$ls(y, w, th, 1)
  expect_reference_equal(
    sat$lsth1,
    first(function(t) fam$ls(y, w, t, 1)$ls, th),
    tolerance = 2e-6
  )
  expect_reference_equal(
    sat$lsth2,
    first(function(t) fam$ls(y, w, t, 1)$lsth1, th),
    tolerance = 2e-6
  )
  expect_reference_equal(
    sum(fam$dev.resids(y, mu, w, th)) / 2 - sat$ls,
    fam$aic(y, mu, th, w, 0) / 2,
    tolerance = 2e-6
  )
  expect_true(all(vapply(d, function(z) z[8] == 0, logical(1))))
}

# Independent derivatives of base-R gamma tail probabilities, including tails
# whose ordinary (non-log) probabilities underflow to zero.
tail_derivs <- getFromNamespace(".cg_tail", "inlaws")
for (k in c(0.03, 0.2, 1, 2, 10, 100, 1000)) {
  for (ratio in c(0.001, 0.1, 0.9, 1, 1.1, 2, 10, 100)) {
    for (lower in c(TRUE, FALSE)) {
      theta <- -log(k)
      got <- tail_derivs(k * ratio, k, lower)
      f <- function(t) {
        pgamma(exp(-t) * ratio, exp(-t), lower.tail = lower, log.p = TRUE)
      }
      expect_reference_equal(
        got[1, 1],
        f(theta),
        tolerance = 1e-12,
        info = paste("k", k, "lower", lower)
      )
      expect_reference_equal(
        got[1, 2],
        first(f, theta),
        tolerance = 1e-6,
        info = paste("k", k, "lower", lower)
      )
      expect_reference_equal(
        got[1, 3],
        second(f, theta),
        tolerance = 3e-5,
        info = paste("k", k, "lower", lower)
      )
    }
  }
}

# An independent integral check of shape derivatives: differentiate the density
# under the integral, instead of differentiating incomplete-gamma recurrences.
loglik <- getFromNamespace(".cg_loglik", "inlaws")
for (k in c(0.7, 2, 20)) {
  for (bounds in list(c(0, 0.2), c(0.3, 2), c(4, Inf))) {
    m <- 1.3
    lo <- bounds[1]
    hi <- bounds[2]
    response <- if (is.infinite(hi)) cbind(lo, Inf) else cbind(lo, hi)
    z <- loglik(response, m, -log(k))
    score <- function(y) -k * (log(k) + 1 - digamma(k) + log(y / m) - y / m)
    density <- function(y) {
      exp(dgamma(y, k, scale = m / k, log = TRUE) - z[1, 1])
    }
    s1 <- integrate(
      function(y) density(y) * score(y),
      lo,
      hi,
      rel.tol = 1e-8,
      subdivisions = 1000
    )$value
    s2 <- integrate(
      function(y) {
        density(y) *
          (score(y)^2 - score(y) + k - k^2 * trigamma(k))
      },
      lo,
      hi,
      rel.tol = 1e-8,
      subdivisions = 1000
    )$value -
      s1^2
    expect_reference_equal(
      z[1, 2:3],
      c(s1, s2),
      tolerance = 2e-6,
      info = paste("index", k)
    )
  }
}

# Far upper tails need a different mean-derivative evaluation: cancellations
# between probability ratios otherwise corrupt third and fourth derivatives.
for (k in c(0.03, 1, 2, 100, 1000)) {
  x <- max(101, 10 * k)
  for (upper in c(Inf, 1.001 * x / k, 2 * x / k)) {
    yy <- cbind(x / k, upper)
    th <- -log(k)
    d <- fam$Dd(yy, 1, th, 1, 2)
    for (pair in list(c("Dmu2", "Dmu"), c("Dmu3", "Dmu2"), c("Dmu4", "Dmu3"))) {
      expect_reference_equal(
        d[[pair[1]]],
        first(function(m) fam$Dd(yy, m, th, 1, 2)[[pair[2]]], 1),
        tolerance = 2e-6,
        info = paste(
          "k",
          k,
          "pair",
          paste(pair, collapse = ",")
        )
      )
    }
    for (pair in list(
      c("Dmuth", "Dmu"),
      c("Dmuth2", "Dmuth"),
      c("Dmu2th", "Dmu2"),
      c("Dmu2th2", "Dmu2th"),
      c("Dmu3th", "Dmu3")
    )) {
      expect_reference_equal(
        d[[pair[1]]],
        first(function(t) fam$Dd(yy, 1, t, 1, 2)[[pair[2]]], th),
        tolerance = 2e-6,
        info = paste(
          "k",
          k,
          "pair",
          paste(pair, collapse = ",")
        )
      )
    }
  }
}

# At shape two, Q(2,x) = exp(-x) * (1+x), giving a fully independent
# closed-form derivative oracle even when ordinary probabilities underflow.
d <- fam$Dd(cbind(50000, Inf), 1, -log(2), 1, 2)
for (r in 1:4) {
  reference <- -2 *
    ((-1)^(r + 1) *
      factorial(r) *
      1e5 +
      (-1)^(r - 1) * factorial(r - 1) * ((1 + 1e5)^(-r) - 1))
  expect_reference_equal(
    d[[c("Dmu", "Dmu2", "Dmu3", "Dmu4")[r]]],
    reference,
    tolerance = 1e-10,
    info = paste("r", paste(r, collapse = ","))
  )
}

# A narrow interval approaches density times width. Its derivatives approach
# those of an exact observation. Check all mean and mixed derivatives.
theta <- log(0.4)
yn <- cbind(1, 1 + 1e-10)
ye <- mean(yn)
dn <- fam$Dd(yn, 0.8, theta, 1, 2)
de <- fam$Dd(ye, 0.8, theta, 1, 2)
for (nm in setdiff(names(de), c("EDmu2", "EDmu2th"))) {
  expect_reference_equal(dn[[nm]], de[[nm]], tolerance = 1e-6)
}
expect_reference_equal(
  fam$aic(yn, 0.8, theta, 1, 0),
  -2 *
    (dgamma(ye, 2.5, scale = 0.8 / 2.5, log = TRUE) +
      log(diff(as.numeric(yn)))),
  tolerance = 1e-10
)

# Exact likelihood and deviance agree with the standard gamma formulas.
phi <- 0.4
ye <- c(0.2, 0.8, 2, 5)
me <- c(0.5, 0.9, 1, 3)
we <- c(0.5, 1, 2, 0)
expect_reference_equal(
  fam$aic(ye, me, log(phi), we, 0),
  -2 * sum(we * dgamma(ye, 1 / phi, scale = me * phi, log = TRUE)),
  tolerance = 2e-6
)
expect_reference_equal(
  fam$dev.resids(ye, me, we, log(phi)),
  Gamma()$dev.resids(ye, me, we) / phi,
  tolerance = 2e-6
)

# Fixed-dispersion smooth fits must reproduce ordinary gamma fits.
set.seed(402)
dat <- data.frame(x = runif(250))
dat$y <- rgamma(250, shape = 3, scale = exp(0.5 + sin(2 * pi * dat$x)) / 3)
standard <- mgcv::gam(
  y ~ s(x, k = 8),
  data = dat,
  family = Gamma(link = "log"),
  scale = 1 / 3,
  method = "REML"
)
fixed <- mgcv::gam(
  y ~ s(x, k = 8),
  data = dat,
  family = cgamma(theta = 1 / 3),
  method = "REML"
)
expect_reference_equal(coef(fixed), coef(standard), tolerance = 2e-5)

# Extended-family deviance includes inverse dispersion, so the smoothing
# parameter is expressed in different units.
expect_reference_equal(fixed$sp / 3, standard$sp, tolerance = 2e-5)
expect_reference_equal(
  predict(fixed, type = "response"),
  predict(standard, type = "response"),
  tolerance = 2e-5
)
expect_reference_equal(fixed$edf, standard$edf, tolerance = 2e-5)
expect_reference_equal(vcov(fixed), vcov(standard), tolerance = 2e-5)
expect_reference_equal(fixed$family$getTheta(TRUE), 1 / 3, tolerance = 2e-6)
expect_true(fixed$scale == 1)

# With no censoring and estimated dispersion, recover the ordinary Gamma
# model under both REML and ML. Check both accepted response encodings.

# Gamma stores its likelihood dispersion in reml.scale. The scale estimate
# uses the separate Fletcher estimator by default. Compare like with like.
dat$exact <- cbind(dat$y, dat$y)
prediction_data <- data.frame(x = seq(0, 1, length.out = 101))
for (method in c("REML", "ML")) {
  ordinary <- mgcv::gam(
    y ~ s(x, k = 8),
    data = dat,
    family = Gamma(link = "log"),
    method = method
  )
  for (response in c("y", "exact")) {
    candidate <- mgcv::gam(
      stats::reformulate("s(x, k = 8)", response),
      data = dat,
      family = cgamma(),
      method = method
    )
    phi <- candidate$family$getTheta(TRUE)
    expect_reference_equal(
      phi,
      ordinary$reml.scale,
      tolerance = 2e-5,
      info = paste("method", method)
    )
    expect_reference_equal(
      coef(candidate),
      coef(ordinary),
      tolerance = 2e-5,
      info = paste("method", method)
    )
    expect_reference_equal(
      fitted(candidate),
      fitted(ordinary),
      tolerance = 2e-5,
      info = paste("method", method)
    )
    expect_reference_equal(
      candidate$edf,
      ordinary$edf,
      tolerance = 2e-5,
      info = paste("method", method)
    )
    expect_reference_equal(
      candidate$sp * phi,
      ordinary$sp,
      tolerance = 2e-5,
      info = paste("method", method)
    )
    expect_reference_equal(
      candidate$gcv.ubre,
      ordinary$gcv.ubre,
      tolerance = 2e-7,
      info = paste("method", method)
    )
    expect_reference_equal(
      candidate$deviance * phi,
      ordinary$deviance,
      tolerance = 2e-5,
      info = paste("method", method)
    )
    expect_reference_equal(
      vcov(candidate),
      vcov(ordinary) * ordinary$reml.scale / ordinary$sig2,
      tolerance = 2e-5,
      info = paste("method", method)
    )
    p0 <- predict(ordinary, prediction_data, type = "response", se.fit = TRUE)
    p1 <- predict(candidate, prediction_data, type = "response", se.fit = TRUE)
    expect_reference_equal(
      p1$fit,
      p0$fit,
      tolerance = 2e-5,
      info = paste("method", method)
    )
    expect_reference_equal(
      p1$se.fit,
      p0$se.fit * sqrt(ordinary$reml.scale / ordinary$sig2),
      tolerance = 2e-5,
      info = paste("method", method)
    )
  }
}

# Independent MLE for a regression with mixed censoring, fitted using a plain
# base-R likelihood with density/CDF/survival terms, rather than family helpers.
dat$yc <- cbind(dat$y, dat$y)
il <- dat$y < 0.6
ir <- dat$y > 4
ii <- seq_len(nrow(dat)) %% 4 == 0 & !il & !ir
dat$yc[il, 1] <- 0.6
dat$yc[il, 2] <- -Inf
dat$yc[ir, 1] <- 4
dat$yc[ir, 2] <- Inf
dat$yc[ii, 1] <- floor(dat$y[ii] / 0.2) * 0.2
dat$yc[ii, 2] <- dat$yc[ii, 1] + 0.2
exact <- !(il | ir | ii)
nll <- function(par) {
  m <- exp(par[1] + par[2] * dat$x)
  k <- exp(-par[3])
  ll <- numeric(nrow(dat))
  ll[exact] <- dgamma(dat$y[exact], k, scale = m[exact] / k, log = TRUE)
  ll[il] <- pgamma(0.6, k, scale = m[il] / k, log.p = TRUE)
  ll[ir] <- pgamma(4, k, scale = m[ir] / k, lower.tail = FALSE, log.p = TRUE)
  ll[ii] <- log(
    pgamma(dat$yc[ii, 2], k, scale = m[ii] / k) -
      pgamma(dat$yc[ii, 1], k, scale = m[ii] / k)
  )
  -sum(ll)
}
fit <- mgcv::gam(yc ~ x, data = dat, family = cgamma(), method = "ML")
opt <- optim(c(0, 0, 0), nll, method = "BFGS", control = list(reltol = 1e-12))
expect_reference_equal(
  c(coef(fit), fit$family$getTheta()),
  opt$par,
  tolerance = 1e-5
)
expect_reference_equal(
  fit$family$aic(dat$yc, fitted(fit), wt = rep(1, nrow(dat)), dev = 0) / 2,
  opt$value,
  tolerance = 2e-6
)

# Distinct family instances must not share dispersion state.
f1 <- cgamma()
f2 <- cgamma()
f1$putTheta(log(0.2))
expect_reference_equal(f2$getTheta(TRUE), 1, tolerance = 2e-6)

# Smooth fits, offsets, predictions and matrix/attribute subsetting.
fit <- mgcv::gam(
  yc ~ s(x, k = 8) + offset(rep(0.2, nrow(dat))),
  data = dat,
  family = cgamma(),
  method = "REML"
)
expect_true(fit$converged)
expect_true(fit$family$getTheta(TRUE) > 0)
pr <- predict(fit, type = "response", se.fit = TRUE)
expect_reference_equal(
  pr$fit,
  exp(predict(fit, type = "link")),
  tolerance = 2e-6
)
expect_true(all(is.finite(pr$se.fit)))
expect_true(all(pr$se.fit >= 0))

# The null deviance must optimise the censored likelihood, not use the mean
# of the supplied censoring limits as an intercept estimate.
null <- optimize(
  function(eta) {
    sum(fit$family$dev.resids(
      dat$yc,
      rep(exp(eta + 0.2), nrow(dat)),
      rep(1, nrow(dat))
    ))
  },
  c(-5, 5)
)
expect_reference_equal(fit$null.deviance, null$objective, tolerance = 2e-6)
fitted_y <- fam$subsety(dat$yc, 1)
expect_identical(dim(fitted_y), c(1L, 2L))
ya <- dat$yc[, 1]
attr(ya, "censor") <- dat$yc[, 2]
expect_identical(attr(fam$subsety(ya, c(2, 4)), "censor"), dat$yc[c(2, 4), 2])

expect_error(cgamma(link = "identity"), "only the log link", fixed = TRUE)
expect_error(
  cgamma(theta = NA_real_),
  "finite numeric dispersion",
  fixed = TRUE
)
expect_error(cgamma(theta = c(1, 2)), "finite numeric dispersion", fixed = TRUE)
expect_error(fam$response(c(0, 1)), "positive exact", fixed = TRUE)
expect_error(fam$response(cbind(1, 0.5)), "ordered interval", fixed = TRUE)
expect_error(fam$response(cbind(0, -Inf)), "positive exact", fixed = TRUE)
expect_error(fam$response(matrix(1, 2, 3)), "two-column", fixed = TRUE)
expect_error(
  mgcv::gam(y ~ x, data = dat, weights = rep(0, nrow(dat)), family = cgamma()),
  "at least one positive",
  fixed = TRUE
)

# Censoring determines residual signs even when bounds cross the fitted mean.
rdat <- data.frame(x = seq_len(12L), off = rep(log(0.4), 12L))
values <- c(
  0.24,
  0.42,
  0.39,
  0.25,
  0.55,
  0.38,
  0.32,
  0.35,
  0.81,
  0.95,
  0.7,
  0.2
)
rdat$yc <- cbind(values, c(values[1:10], -Inf, Inf))
rfit <- gam(yc ~ 1, data = rdat, family = cgamma(0.4), method = "REML")
expect_true(residuals(rfit)[11] < 0)
expect_true(residuals(rfit)[12] > 0)
expect_true(all(is.na(residuals(rfit, "response")[11:12])))
expect_true(all(is.na(residuals(rfit, "pearson")[11:12])))
no_intercept <- gam(
  yc ~ 0 + x + offset(off),
  data = rdat,
  family = cgamma(0.4),
  method = "REML"
)
expect_reference_equal(
  no_intercept$null.deviance,
  sum(no_intercept$family$dev.resids(rdat$yc, exp(rdat$off), 1)),
  tolerance = 2e-6
)
expect_error(
  gam(
    y ~ s(x, k = 6),
    data = dat,
    family = cgamma(),
    method = "REML",
    scale = 2
  ),
  "likelihood scale is fixed",
  fixed = TRUE
)

# An unused extreme bound must never reach the upper-tail recurrence.
weighted <- rdat
weighted$yc[12L, ] <- c(.Machine$double.xmax, Inf)
weighted$w <- c(rep(1, 11), 0)
wfit <- gam(
  yc ~ 1,
  data = weighted,
  weights = w,
  family = cgamma(0.4),
  method = "REML"
)
dropped <- gam(
  yc ~ 1,
  data = weighted[-12, ],
  family = cgamma(0.4),
  method = "REML"
)
expect_reference_equal(coef(wfit), coef(dropped), tolerance = 2e-6)
expect_true(residuals(wfit)[12] == 0)
