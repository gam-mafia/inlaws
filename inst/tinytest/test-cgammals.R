source("helpers.R", local = TRUE)

evaluate <- getFromNamespace(".cgammals_eval", "inlaws")
source("helpers-cgammals.R", local = TRUE)

# Check every mixed derivative through total order four. In particular the
# new third/fourth scale derivatives were not needed by cgamma().
y <- cbind(
  c(0.7, 1.2, 2, 0.8, 1.4, exp(10), exp(-10)),
  c(0.7, -Inf, Inf, 1.3, 1.40001, Inf, -Inf)
)
a <- c(0.1, -0.2, 0.3, 0.15, -0.3, 0, 0)
t <- log(c(0.6, 0.7, 0.8, 0.9, 1.1, 0.6, 0.6))
w <- c(1, 2, 0.5, 3, 1, 0.7, 1)
r <- evaluate(y, a, t, 4L)
take <- function(r, a, b) {
  r$ell[, which(r$powers[, 1] == a & r$powers[, 2] == b)] *
    factorial(a) *
    factorial(b)
}
expect_numeric_equal(r$ell[, 1], loglik(y, cbind(a, t)), tolerance = 1e-6)
h <- 2e-5
ap <- evaluate(y, a + h, t, 4L)
am <- evaluate(y, a - h, t, 4L)
tp <- evaluate(y, a, t + h, 4L)
tm <- evaluate(y, a, t - h, 4L)
for (k in 1:4) {
  for (b in 0:k) {
    aa <- k - b
    if (aa > 0) {
      expect_numeric_equal(
        take(r, aa, b),
        (take(ap, aa - 1, b) - take(am, aa - 1, b)) / (2 * h),
        tolerance = 1e-4,
        info = paste("index", k)
      )
    }
    if (b > 0) {
      expect_numeric_equal(
        take(r, aa, b),
        (take(tp, aa, b - 1) - take(tm, aa, b - 1)) / (2 * h),
        tolerance = 1e-4,
        info = paste("index", k)
      )
    }
  }
}

fam <- cgammals()

# Coefficient gradients/Hessians and the direct-eta NCV path, with offsets.
X <- cbind(1, seq(-1, 1, length.out = nrow(y)), 1)
attr(X, "lpi") <- list(1:2, 3L)
beta <- c(0.1, -0.2, log(0.8))
off <- list(rep(0.2, nrow(y)), seq(-0.1, 0.1, length.out = nrow(y)))
eta <- cbind(drop(X[, 1:2] %*% beta[1:2]) + off[[1]], beta[3] + off[[2]])
ll <- fam$ll(y, X, beta, w, fam, offset = off, deriv = 1, ncv = TRUE)
expect_numeric_equal(ll$l, sum(loglik(y, eta, w)), tolerance = 1e-6)
expect_numeric_equal(
  ll$l,
  fam$ll(y, X, beta, w, fam, offset = off, eta = eta)$l,
  tolerance = 1e-6
)
for (k in seq_along(beta)) {
  bm <- beta
  bp <- bm
  bp[k] <- bp[k] + h
  bm[k] <- bm[k] - h
  lp <- fam$ll(y, X, bp, w, fam, offset = off, deriv = 1)
  lm <- fam$ll(y, X, bm, w, fam, offset = off, deriv = 1)
  expect_numeric_equal(
    ll$lb[k],
    (lp$l - lm$l) / (2 * h),
    tolerance = 1e-5,
    info = paste("index", k)
  )
  expect_numeric_equal(
    ll$lbb[, k],
    (lp$lb - lm$lb) / (2 * h),
    tolerance = 1e-5,
    info = paste("index", k)
  )
}

# Fit the unmodified draws before comparing the censored response with
# its observed-data likelihood below.
uncensored <- dat
uncensored$y <- raw

# Same uncensored likelihood as mgcv, with unbounded log dispersion.
constant <- gam(
  list(y ~ x + offset(off1), ~1),
  data = uncensored,
  family = cgammals(),
  method = "REML"
)
reference <- gam(
  list(y ~ x + offset(off1), ~1),
  data = uncensored,
  family = mgcv::gammals(link = list("identity", "identity")),
  method = "REML"
)
expect_numeric_equal(
  fitted(constant)[, 1],
  fitted(reference)[, 1],
  tolerance = 1e-4
)
expect_numeric_equal(
  fitted(constant)[, 2],
  exp(fitted(reference)[, 2]),
  tolerance = 1e-4
)
expect_numeric_equal(
  as.numeric(logLik(constant)),
  as.numeric(logLik(reference)),
  tolerance = 1e-5
)

# The REML fit supplies the coefficients for independent NCV checks.
reml <- gam(forms, data = dat, family = cgammals(), method = "REML")
check_fit(reml, "REML")

# Different censor patterns must survive gamlss.ncv's reordered response
# subsets. Re-evaluate the reported CV predictors with an independent likelihood.
G <- gam(forms, data = dat, family = cgammals(), fit = FALSE)
X <- predict(reml, type = "lpmatrix")
beta <- coef(reml)
ll <- fam$ll(
  yc,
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
  yc,
  rep(1, n),
  nei,
  beta,
  cvfam,
  ll,
  R = chol(H),
  offset = G$offset
)
cveta <- attr(cv$NCV, "eta.cv")
expect_numeric_equal(
  as.numeric(cv$NCV),
  -sum(loglik(yc[nei$d, , drop = FALSE], cveta)),
  tolerance = 1e-6
)

# gamma's full-data score adjustment must include offsets as well.
ll_gamma <- ll
ll_gamma$gamma <- 1.3
cv_gamma <- cvfam$ncv(
  X,
  yc,
  rep(1, n),
  nei,
  beta,
  cvfam,
  ll_gamma,
  R = chol(H),
  offset = G$offset
)
expect_numeric_equal(
  as.numeric(cv_gamma$NCV),
  -1.3 *
    sum(loglik(yc[nei$d, , drop = FALSE], cveta)) +
    0.3 * sum(loglik(yc[nei$d, , drop = FALSE], predict(reml)[nei$d, ])),
  tolerance = 1e-6
)

# Differentiate the NCV score along a coefficient direction, including the
# corresponding change in the Hessian used for neighbourhood updates.
direction <- matrix(seq(-0.05, 0.05, length.out = length(beta)), ncol = 1)
ll3 <- fam$ll(
  yc,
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
  yc,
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
    yc,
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
    yc,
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

# Matrix responses keep their censoring state after missing-value removal,
# subsetting and serialization, including predictions without a response.
dat$x[1] <- NA
missing <- gam(
  list(y ~ x, ~z),
  data = dat,
  family = cgammals(),
  method = "REML",
  na.action = na.exclude
)
expect_true(nobs(missing) == n - 1L)
expect_length(residuals(missing), n)
expect_true(is.na(residuals(missing)[1]))
subset_fit <- gam(
  list(y ~ x, ~z),
  data = dat,
  family = cgammals(),
  method = "REML",
  subset = seq_len(n) > 4L
)
expect_true(nobs(subset_fit) == n - 4L)
copy <- unserialize(serialize(reml, NULL))
newdata <- dat[2:8, c("x", "z", "off1", "off2")]
expect_numeric_equal(
  predict(copy, newdata, type = "response"),
  predict(reml, newdata, type = "response"),
  tolerance = 1e-6
)

# Distribution components use row-specific means and phi, and retain the
# upper-tail/log-probability interface of cgamma().
mu <- fitted(reml)
for (lower in c(TRUE, FALSE)) {
  quant <- fam$qf(-20, mu, lower.tail = lower, log.p = TRUE)
  expect_numeric_equal(
    fam$cdf(quant, mu, lower.tail = lower, logp = TRUE),
    rep(-20, n),
    tolerance = 1e-6,
    info = paste("lower", lower)
  )
}
expect_numeric_equal(
  fam$qf(0.5, mu),
  qgamma(0.5, shape = 1 / mu[, 2], scale = mu[, 1] * mu[, 2]),
  tolerance = 1e-6
)
set.seed(10)
actual <- reml$family$rd(mu)
set.seed(10)
expect_numeric_equal(
  actual,
  rgamma(n, shape = 1 / mu[, 2], scale = mu[, 1] * mu[, 2]),
  tolerance = 1e-6
)

expect_error(cgammals(link = "log"))
expect_error(cgammals(link = list("log", "identity")))
expect_error(gam(
  list(y ~ x, ~z),
  data = dat,
  weights = rep(-1, n),
  family = cgammals()
))
expect_error(gam(
  list(y ~ x, ~z),
  data = dat,
  weights = rep(0, n),
  family = cgammals()
))
expect_error(gam(
  list(y ~ 1, ~1, 1 + 2 ~ x - 1),
  data = dat,
  family = cgammals()
))
expect_error(bam(forms, data = dat, family = cgammals()))

# Zero lower bounds and uninformative rows survive initialization and fitting.
endpoints <- dat
endpoints$x[1] <- 0.5
endpoints$y[1:4, ] <- rbind(c(0, 0.4), c(0, Inf), c(0.4, -Inf), c(2, Inf))
endpoint_fit <- gam(
  list(y ~ x, ~z),
  data = endpoints,
  family = cgammals(),
  method = "REML"
)
expect_true(all(is.finite(coef(endpoint_fit))))
expect_true(residuals(endpoint_fit)[2] == 0)
expect_numeric_equal(
  as.numeric(logLik(endpoint_fit)),
  sum(loglik(endpoints$y, predict(endpoint_fit))),
  tolerance = 1e-6
)

# Conditional deviance and Pearson scaling for exact responses.
rr <- residuals(constant, type = "deviance")
m <- fitted(constant)[, 1]
phi <- fitted(constant)[, 2]
expect_numeric_equal(
  rr^2,
  2 * ((raw - m) / m - log(raw / m)) / phi,
  tolerance = 1e-6
)
expect_numeric_equal(
  residuals(constant, type = "pearson"),
  (raw - m) / (m * sqrt(phi)),
  tolerance = 1e-6
)

# Sandwich is the cross-product of weighted row scores.
score_ll <- fam$ll(
  yc,
  X,
  beta,
  rep(1, n),
  fam,
  offset = G$offset,
  deriv = 1,
  ncv = TRUE
)
score_matrix <- X
jj <- attr(X, "lpi")
for (k in 1:2) {
  score_matrix[, jj[[k]]] <- X[, jj[[k]], drop = FALSE] * score_ll$l1[, k]
}
expect_numeric_equal(
  fam$sandwich(yc, X, beta, rep(1, n), fam, G$offset),
  crossprod(score_matrix),
  tolerance = 1e-6
)

# Callbacks ignore replication weights and external scale.
expect_numeric_equal(
  fam$qf(0.4, mu, wt = 3, scale = 5),
  fam$qf(0.4, mu),
  tolerance = 1e-6
)
expect_numeric_equal(
  fam$cdf(1, mu, wt = 3, scale = 5),
  fam$cdf(1, mu),
  tolerance = 1e-6
)
