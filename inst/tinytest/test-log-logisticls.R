source("helpers.R", local = TRUE)
source("helpers-log-logisticls.R", local = TRUE)

# Use the REML fit to check held-out scores at fixed coefficients.
reml <- gam(forms, data = dat, family = fam, method = "REML")
check(reml, "REML")

# NCV offset/subset handling and derivatives, independently recomputed.
G <- gam(forms, data = dat, family = log_logisticls(), fit = FALSE)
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
  (score(1e-4) - score(-1e-4)) / 2e-4,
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
weighted <- gam(
  list(y ~ x, ~z),
  data = dat,
  weights = w,
  family = log_logisticls(),
  method = "REML"
)
replicated <- gam(
  list(y ~ x, ~z),
  data = dat[rep(seq_len(n), dat$w), ],
  family = log_logisticls(),
  method = "REML"
)
expect_numeric_equal(coef(weighted), coef(replicated), tolerance = 1e-5)
expect_numeric_equal(logLik(weighted), logLik(replicated), tolerance = 1e-5)
opt <- optim(
  coef(weighted) + 0.01,
  function(b) {
    -sum(loglik(yy, cbind(b[1] + b[2] * dat$x, b[3] + b[4] * dat$z), dat$w))
  },
  method = "BFGS",
  control = list(reltol = 1e-12)
)
expect_numeric_equal(coef(weighted), opt$par, tolerance = 1e-4)
expect_numeric_equal(logLik(weighted), -opt$value, tolerance = 1e-6)

# Constant scale uses the same likelihood as the extended family.
constant_scale <- gam(
  list(y ~ x, ~1),
  data = dat,
  family = log_logisticls(),
  method = "REML"
)
mu <- fitted(constant_scale)
f <- log_logistic(mu[1, 2])
expect_numeric_equal(
  f$aic(yy, mu[, 1], wt = rep(1, n), dev = 0),
  -2 * as.numeric(logLik(constant_scale)),
  tolerance = 1e-5
)

# Diagnostics, infinite variances, omission and prediction after serialization.
s <- mu[, 2]
v <- mu[, 1]^2 * (tan(pi * s) / (pi * s) - 1)
expect_numeric_equal(
  residuals(constant_scale, type = "pearson"),
  (yy - mu[, 1]) / sqrt(v),
  tolerance = 1e-5
)
restored <- constant_scale
restored$fitted.values[, 2] <- 0.7
expect_true(all(is.na(residuals(restored, type = "pearson"))))
expect_true(all(is.finite(residuals(restored))))
dat$x[1] <- NA

# Dropping a missing covariate must preserve the residual alignment.
missing <- gam(
  list(y ~ x, ~z),
  data = dat,
  family = log_logisticls(),
  method = "REML",
  na.action = na.exclude
)
expect_true(nobs(missing) == n - 1L)
expect_length(residuals(missing), n)
expect_true(is.na(residuals(missing)[1]))
restored <- unserialize(serialize(reml, NULL))
nd <- dat[2:8, c("x", "z", "off1", "off2")]
expect_numeric_equal(
  predict(restored, nd, type = "response"),
  predict(reml, nd, type = "response"),
  tolerance = 1e-5
)
for (bad_weight in list(rep(-1, n), rep(0, n))) {
  expect_error(gam(
    forms,
    data = dat,
    weights = bad_weight,
    family = log_logisticls()
  ))
}
expect_error(gam(
  list(y ~ 1, ~1, 1 + 2 ~ z - 1),
  data = dat,
  family = log_logisticls()
))
expect_error(bam(forms, data = dat, family = log_logisticls()))
