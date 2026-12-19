source("helpers.R", local = TRUE)
source("helpers-betals.R", local = TRUE)

# Fit independent smooths by REML. Verify the inverse links for both
# predictors and the likelihood against the ordinary beta density.
reml <- gam(forms, data = dat, family = fam, method = "REML")
check(reml, "REML")

# NCV offset/subset handling and derivatives, independently recomputed.
G <- gam(forms, data = dat, family = betals(), fit = FALSE)
X <- predict(reml, type = "lpmatrix")
beta <- coef(reml)
yy <- dat$y
ll <- fam$ll(
  yy,
  X,
  beta,
  rep(1, n),
  fam,
  offset = G$offset,
  deriv = 1,
  ncv = TRUE
)
ll$gamma <- 1
cvfam <- fam
cvfam$qapprox <- FALSE
H <- -ll$lbb + diag(1, length(beta))
cv <- cvfam$ncv(
  X,
  yy,
  rep(1, n),
  nei,
  beta,
  cvfam,
  ll,
  R = chol(H),
  offset = G$offset
)
cveta <- attr(cv$NCV, "eta.cv")
expect_numeric_equal(cv$NCV, -sum(loglik(yy[nei$d], cveta)), tolerance = 1e-7)
llg <- ll
llg$gamma <- 1.3
cvg <- cvfam$ncv(
  X,
  yy,
  rep(1, n),
  nei,
  beta,
  cvfam,
  llg,
  R = chol(H),
  offset = G$offset
)
expect_numeric_equal(
  cvg$NCV,
  -1.3 *
    sum(loglik(yy[nei$d], cveta)) +
    0.3 * sum(loglik(yy[nei$d], predict(reml)[nei$d, ])),
  tolerance = 1e-7
)
direction <- matrix(seq(-0.05, 0.05, length.out = length(beta)), ncol = 1)
ll3 <- fam$ll(
  yy,
  X,
  beta,
  rep(1, n),
  fam,
  offset = G$offset,
  deriv = 3,
  d1b = direction,
  ncv = TRUE
)
ll3$gamma <- 1
cv3 <- cvfam$ncv(
  X,
  yy,
  rep(1, n),
  nei,
  beta,
  cvfam,
  ll3,
  R = chol(H),
  offset = G$offset,
  dH = ll3$d1H,
  db = direction,
  deriv = TRUE
)
score <- function(step) {
  b <- beta + step * direction[, 1]
  lr <- fam$ll(
    yy,
    X,
    b,
    rep(1, n),
    fam,
    offset = G$offset,
    deriv = 1,
    ncv = TRUE
  )
  lr$gamma <- 1
  cvfam$ncv(
    X,
    yy,
    rep(1, n),
    nei,
    b,
    cvfam,
    lr,
    R = chol(-lr$lbb + diag(1, length(beta))),
    offset = G$offset
  )$NCV
}
expect_numeric_equal(
  cv3$NCV1,
  (score(1e-4) - score(-1e-4)) / 2e-04,
  tolerance = 1e-5
)
# Sandwich must be the cross-product of the observation scores.
sm <- X
jj <- attr(X, "lpi")
for (k in 1:2) {
  sm[, jj[[k]]] <- X[, jj[[k]], drop = FALSE] * ll$l1[, k]
}
expect_numeric_equal(
  fam$sandwich(yy, X, beta, rep(1, n), fam, G$offset),
  crossprod(sm),
  tolerance = 1e-7
)

# Replication weights and a direct unpenalized maximum likelihood reference.
dat$w <- rep(c(0, 1, 2), length.out = n)
a <- gam(
  list(y ~ x, ~z),
  data = dat,
  weights = w,
  family = betals(),
  method = "REML"
)
b <- gam(
  list(y ~ x, ~z),
  data = dat[rep(seq_len(n), dat$w), ],
  family = betals(),
  method = "REML"
)
expect_numeric_equal(coef(a), coef(b), tolerance = 1e-5)
expect_numeric_equal(logLik(a), logLik(b), tolerance = 1e-5)
opt <- optim(
  coef(a) + 0.01,
  function(b) {
    -sum(loglik(yy, cbind(b[1] + b[2] * dat$x, b[3] + b[4] * dat$z), dat$w))
  },
  method = "BFGS",
  control = list(reltol = 1e-12)
)
expect_numeric_equal(coef(a), opt$par, tolerance = 1e-4)
expect_numeric_equal(logLik(a), -opt$value, tolerance = 1e-6)
# Constant precision uses the same likelihood as betar().
cst <- gam(list(y ~ x, ~1), data = dat, family = betals(), method = "REML")
mu <- fitted(cst)
f <- mgcv::betar(theta = mu[1, 2])
expect_numeric_equal(
  f$aic(yy, mu[, 1], wt = rep(1, n), dev = 0),
  -2 * as.numeric(logLik(cst)),
  tolerance = 1e-5
)

# Residuals and diagnostics agree with beta moments.
v <- mu[, 1] * (1 - mu[, 1]) / (1 + mu[, 2])
expect_numeric_equal(
  residuals(cst, type = "pearson"),
  (yy - mu[, 1]) / sqrt(v),
  tolerance = 1e-5
)
expect_numeric_equal(
  residuals(cst, type = "response"),
  yy - mu[, 1],
  tolerance = 1e-5
)
expect_numeric_equal(sum(residuals(cst)^2), deviance(cst), tolerance = 1e-5)
d <- cst$family$gratia_diagnostics(mu, rep(1, n), 1, yy, predict(cst))
expect_numeric_equal(d$mean, mu[, 1], tolerance = 1e-5)
expect_numeric_equal(d$variance, v, tolerance = 1e-5)
expect_true(d$continuous)

# qq.gam substitutes the response on the fitted object. Changing only
# weights, or removing the cache, must also produce the current deviance.
changed <- cst
changed$y <- rep(0.5, n)
expect_numeric_equal(residuals(changed), d$diagnostic_residuals(changed$y, "deviance"), 1e-8)
changed <- cst
changed$prior.weights <- rep(4, n)
expect_numeric_equal(residuals(changed), 2 * residuals(cst), 1e-8)
changed <- cst
changed$beta.deviance <- NULL
expect_numeric_equal(residuals(changed), residuals(cst), 1e-8)

# Omitted observations need NA residuals in their original positions.
# Saving and restoring a fitted model must preserve its predictions.
dat$x[1] <- NA
missing <- gam(
  list(y ~ x, ~z),
  data = dat,
  family = betals(),
  method = "REML",
  na.action = na.exclude
)
expect_true(nobs(missing) == n - 1L)
expect_length(residuals(missing), n)
expect_true(is.na(residuals(missing)[1]))
copy <- unserialize(serialize(reml, NULL))
nd <- dat[2:8, c("x", "z", "off1", "off2")]
expect_numeric_equal(
  predict(copy, nd, type = "response"),
  predict(reml, nd, type = "response"),
  tolerance = 1e-5
)

# Reject invalid weights, shared coefficients and unsupported fit routes.
for (bad_weight in list(rep(-1, n), rep(0, n))) {
  expect_error(
    gam(forms, data = dat, weights = bad_weight, family = betals()),
    info = paste("weight", bad_weight[1])
  )
}
expect_error(gam(list(y ~ 1, ~1, 1 + 2 ~ z - 1), data = dat, family = betals()))
expect_error(bam(forms, data = dat, family = betals()))
# Invalid data and links are rejected explicitly, including endpoints.
for (bad in list(
  c(0, 0.5),
  c(0.5, 1),
  c(-0.1, 0.5),
  c(0.5, Inf),
  matrix(0.5, 2, 2)
)) {
  expect_error(
    gam(list(y ~ 1, ~1), data = list(y = bad), family = betals()),
    info = paste("invalid", paste(bad, collapse = ", "))
  )
}
for (bad in list(
  list("log", "log"),
  list("logit"),
  list("logit", NA),
  list(1, "log")
)) {
  expect_error(
    betals(bad),
    info = paste("invalid", paste(bad, collapse = ", "))
  )
}
expect_true(gam(forms, data = dat, family = betals(), method = "QNCV")$family$qapprox)
expect_error(gam(y ~ x, data = dat, family = betals()))

# Distribution functions agree with base R, including log upper tails.
par <- cbind(c(0.02, 0.3, 0.8), c(0.2, 8, 100))
a <- par[, 1] * par[, 2]
b <- (1 - par[, 1]) * par[, 2]
for (lower in c(TRUE, FALSE)) {
  for (logp in c(TRUE, FALSE)) {
    p <- c(0.001, 0.3, 0.999)
    if (logp) {
      p <- log(p)
    }
    expect_numeric_equal(
      fam$qf(p, par, wt = 99, scale = 2, lower.tail = lower, log.p = logp),
      qbeta(p, a, b, lower.tail = lower, log.p = logp),
      tolerance = 1e-5,
      info = paste("lower", lower, "logp", logp)
    )
    q <- c(0.01, 0.4, 0.95)
    expect_numeric_equal(
      fam$cdf(q, par, wt = 99, scale = 2, lower.tail = lower, logp = logp),
      pbeta(q, a, b, lower.tail = lower, log.p = logp),
      tolerance = 1e-5,
      info = paste("lower", lower, "logp", logp)
    )
  }
}
expect_numeric_equal(
  fam$cdf(c(-Inf, 0, Inf), par),
  c(0, 0, 1),
  tolerance = 1e-5
)
set.seed(17)
simulated <- fam$rd(par)
set.seed(17)
expect_numeric_equal(simulated, rbeta(3, a, b), tolerance = 1e-5)
for (bad in list(c(0.5, 3), matrix(c(0, 3), 1), matrix(c(0.5, -1), 1))) {
  expect_error(
    fam$rd(bad),
    info = paste("invalid", paste(bad, collapse = ", "))
  )
}
set.seed(19)
draws <- fam$rd(cbind(rep(0.3, 30000), rep(8, 30000)))
expect_numeric_equal(mean(draws), 0.3, tolerance = 0.006)
expect_numeric_equal(var(draws), 0.3 * 0.7 / 9, tolerance = 0.04)

# Saturation holds precision fixed and generally differs from setting mu=y.
getdev <- getFromNamespace(".betals_deviance", "inlaws")
y <- c(0.02, 0.2, 0.5, 0.8, 0.98)
mu <- cbind(rep(0.4, 5), c(0.1, 2, 10, 100, 1e4))
dev <- getdev(y, mu, rep(1, 5))
reference <- vapply(
  seq_along(y),
  function(i) {
    phi <- mu[i, 2]
    sat <- optimize(
      function(a) dbeta(y[i], plogis(a) * phi, plogis(-a) * phi, log = TRUE),
      c(-25, 25),
      maximum = TRUE,
      tol = 1e-10
    )$objective
    2 * (sat - dbeta(y[i], mu[i, 1] * phi, (1 - mu[i, 1]) * phi, log = TRUE))
  },
  numeric(1)
)
expect_numeric_equal(dev, reference, tolerance = 1e-7)

# The upper and lower tails are mirror images. Include an extreme
# precision and a tiny shape where a trigamma step would overflow.
y <- c(.Machine$double.eps, 1e-12, 0.25)
phi <- c(1e16, 1e12, 1e-200)
upper <- 1 - y
lower <- 1 - upper
dev <- getdev(lower, cbind(lower, phi), rep(1, 3))
expect_true(all(is.finite(dev) & dev > 0))
expect_numeric_equal(getdev(upper, cbind(upper, phi), rep(1, 3)), dev, 1e-10)
