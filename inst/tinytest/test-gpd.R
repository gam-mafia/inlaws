source("helpers.R", local = TRUE)

source("helpers-gpd.R", local = TRUE)

D <- getFromNamespace(".gpd_derivatives", "inlaws")

# Five-point numerical derivatives use a step chosen independently of the
# implementation. Differentiating each derivative order checks ALL mixed
# entries through order four, including the exponential limit and series seam.
fd <- function(f, x, j, h = 1e-4) {
  e <- numeric(length(x))
  e[j] <- h
  (f(x - 2 * e) - 8 * f(x - e) + 8 * f(x + e) - f(x + 2 * e)) / (12 * h)
}
for (xi in c(-0.49, -0.4, -1e-8, 0, 1e-8, 0.2, 0.5, 1.5)) {
  y <- c(0, 0.2, 1, 2)
  theta <- c(0.3, xi)
  for (ord in 1:4) {
    f <- function(p) {
      as.numeric(D(y, rep(p[1], 4), rep(p[2], 4), ord - 1)[[ord]])
    }
    actual <- D(y, rep(theta[1], 4), rep(theta[2], 4), ord)[[ord + 1L]]
    expect_numeric_equal(
      matrix(fd(f, theta, 1), nrow = 4),
      actual[, 1:ord],
      tolerance = 2e-06,
      info = paste("shape", xi, "order", ord)
    )
    expect_numeric_equal(
      matrix(fd(f, theta, 2), nrow = 4),
      actual[, 2:(ord + 1L)],
      tolerance = 2e-06,
      info = paste("shape", xi, "order", ord)
    )
  }
}
for (v in c(-0.50001, -0.5, -0.49999, 0.49999, 0.5, 0.50001, -0.95)) {
  theta <- c(0, v)
  for (ord in 1:4) {
    f <- function(p) as.numeric(D(1, p[1], p[2], ord - 1)[[ord]])
    actual <- D(1, theta[1], theta[2], ord)[[ord + 1L]]
    expect_numeric_equal(
      fd(f, theta, 1, 1e-5),
      actual[, 1:ord],
      tolerance = 1e-5,
      info = paste("shape", v, "order", ord)
    )
    expect_numeric_equal(
      fd(f, theta, 2, 1e-5),
      actual[, 2:(ord + 1L)],
      tolerance = 1e-5,
      info = paste("shape", v, "order", ord)
    )
  }
}

y <- c(0.1, 0.3, 1, 2)
for (xi in c(-0.4, 0, 0.2, 1.5)) {
  expect_numeric_equal(
    D(y, rep(0.3, 4), rep(xi, 4), 0)$l0,
    logdensity(y, exp(0.3), xi),
    tolerance = 1e-7,
    info = paste("shape", xi)
  )
}

# Link transformation and coefficient assembly, including weighted observations
# and offsets. Check transformed third/fourth derivatives separately as well.
X <- cbind(1, c(-0.5, -0.2, 0.1, 0.6), 1, c(0.2, -0.1, 0.3, -0.3))
attr(X, "lpi") <- list(1:2, 3:4)
wt <- c(0, 0.5, 2, 1)
off <- list(rep(0.15, 4), rep(-0.1, 4))
for (link in c("identity", "logshift")) {
  fam <- gpdlss(c("log", link))
  b <- c(0.3, 0.1, fam$linfo[[2]]$linkfun(0.1), 0.1)
  ll <- function(b, deriv = 0) fam$ll(y, X, b, wt, fam, off, deriv = deriv)
  d <- ll(b, 1)
  for (j in 1:4) {
    expect_numeric_equal(
      fd(function(b) ll(b)$l, b, j),
      d$lb[j],
      tolerance = 1e-6,
      info = paste(
        "link",
        paste(link, collapse = ","),
        "j",
        paste(j, collapse = ",")
      )
    )
    expect_numeric_equal(
      fd(function(b) ll(b, 1)$lb, b, j),
      d$lbb[, j],
      tolerance = 1e-6,
      info = paste(
        "link",
        paste(link, collapse = ","),
        "j",
        paste(j, collapse = ",")
      )
    )
  }
  transform <- function(p) {
    xi <- fam$linfo[[2]]$linkinv(p[2])
    sh <- fam$linfo[[2]]
    ds <- D(1.1, p[1], xi, 4)
    mgcv::gamlss.etamu(
      ds$l1,
      ds$l2,
      ds$l3,
      ds$l4,
      cbind(1, sh$mu.eta(p[2])),
      cbind(0, sh$d2link(xi)),
      cbind(0, sh$d3link(xi)),
      cbind(0, sh$d4link(xi)),
      fam$tri$i2,
      fam$tri$i3,
      fam$tri$i4,
      3
    )
  }
  for (shape in c(-0.4, 0, 0.3)) {
    p <- c(0.2, fam$linfo[[2]]$linkfun(shape))
    ds <- transform(p)
    for (ord in 2:4) {
      expect_numeric_equal(
        fd(function(p) as.numeric(transform(p)[[ord - 1]]), p, 1),
        ds[[ord]][, 1:ord],
        tolerance = 1e-6,
        info = paste(
          "link",
          paste(link, collapse = ","),
          "shape",
          paste(shape, collapse = ",")
        )
      )
      expect_numeric_equal(
        fd(function(p) as.numeric(transform(p)[[ord - 1]]), p, 2),
        ds[[ord]][, 2:(ord + 1L)],
        tolerance = 1e-6,
        info = paste(
          "link",
          paste(link, collapse = ","),
          "shape",
          paste(shape, collapse = ",")
        )
      )
    }
  }
}

fam <- gpdlss()
expect_identical(gpd, gpdlss)
expect_inherits(fam, "general.family")
expect_true(fam$nlp == 2L)
expect_true(is.function(fam$cdf))
expect_true(is.function(fam$qf))
expect_true(is.function(fam$rd))
for (bad in list(
  "log",
  c("identity", "identity"),
  c("log", "log"),
  list("log", NA_character_),
  list(c("log", "log"), "identity")
)) {
  expect_error(
    gpdlss(bad),
    "gpd requires links",
    fixed = TRUE,
    info = paste("invalid", paste(bad, collapse = ", "))
  )
}
mu <- cbind(c(0.5, 1, 2, 5, 1, 1), c(-0.4, 0, 1e-12, 0.2, 1, 2))
for (p in c(0, 1e-12, 0.01, 0.5, 0.99, 1 - 1e-12, 1)) {
  q <- fam$qf(p, mu)
  expect_numeric_equal(
    fam$cdf(q, mu),
    rep(p, nrow(mu)),
    tolerance = 1e-9,
    info = paste("probability", p)
  )
  expect_numeric_equal(
    exp(fam$cdf(q, mu, logp = TRUE)),
    rep(p, nrow(mu)),
    tolerance = 1e-9,
    info = paste("probability", p)
  )
}
expect_numeric_equal(
  fam$qf(c(0.2, 0.7), cbind(c(2, 3), 0)),
  qexp(c(0.2, 0.7), rate = 1 / c(2, 3)),
  tolerance = 1e-7
)
expect_numeric_equal(
  fam$cdf(c(0.2, 0.7), cbind(c(2, 3), 0)),
  pexp(c(0.2, 0.7), rate = 1 / c(2, 3)),
  tolerance = 1e-7
)
expect_numeric_equal(fam$qf(1, matrix(c(2, -0.4), 1)), 5, tolerance = 1e-7)
expect_numeric_equal(
  fam$cdf(c(-Inf, -1, 0, 5, 6, Inf), cbind(rep(2, 6), -0.4)),
  c(0, 0, 0, 1, 1, 1),
  tolerance = 1e-7
)
expect_numeric_equal(
  fam$cdf(1e+308, cbind(c(1e-200, 1e-200), c(0, 0.5))),
  c(1, 1),
  tolerance = 1e-7
)
expect_true(is.na(fam$qf(NA_real_, matrix(c(1, 0), 1))))
expect_true(is.na(fam$cdf(1, matrix(c(NA_real_, 0), 1))))
expect_warning(bad_q <- fam$qf(2, matrix(c(1, 0), 1)), "NaNs", fixed = TRUE)
expect_true(is.nan(bad_q))
expect_warning(bad_p <- fam$cdf(1, matrix(c(-1, 0), 1)), "NaNs", fixed = TRUE)
expect_true(is.nan(bad_p))
expect_error(fam$qf(c(0.2, 0.3, 0.4), mu), "one value per row", fixed = TRUE)
expect_error(fam$cdf(1, c(1, 0)), "matrix", fixed = TRUE)
set.seed(321)
u <- runif(nrow(mu))
set.seed(321)
expect_numeric_equal(fam$rd(mu), fam$qf(u, mu), tolerance = 1e-7)
expect_numeric_equal(
  fam$qf(0.5, mu, wt = 20, scale = 10),
  fam$qf(0.5, mu),
  tolerance = 1e-7
)

# The default log-shift link keeps the fitted shape above -1/2.
check_gpd_smooth("logshift")

# Integer likelihood weights agree with replicated observations. A zero-weight
# observation outside the fitted support cannot affect the result.
set.seed(832)
d <- data.frame(y = fam$rd(cbind(rep(1, 150), -0.25)), w = rep(1:3, 50))
b <- gam(list(y ~ 1, ~1), data = d, weights = w, family = fam, method = "REML")
br <- gam(
  list(y ~ 1, ~1),
  data = d[rep(seq_len(nrow(d)), d$w), ],
  family = fam,
  method = "REML"
)
expect_numeric_equal(coef(b), coef(br), tolerance = 1e-6)
dz <- rbind(d, data.frame(y = 1e10, w = 0))
bz <- gam(
  list(y ~ 1, ~1),
  data = dz,
  weights = w,
  family = fam,
  method = "REML"
)
expect_numeric_equal(coef(b), coef(bz), tolerance = 1e-6)
expect_true(tail(residuals(bz), 1) == 0)

# Starting at the solution should recover the same coefficients.
bs <- gam(
  list(y ~ 1, ~1),
  data = d,
  weights = w,
  family = fam,
  start = coef(b),
  method = "REML"
)
expect_numeric_equal(coef(b), coef(bs), tolerance = 1e-6)

# Known constant offsets should only shift the corresponding intercepts.
d$o1 <- 0.2
d$o2 <- -0.1
bo <- gam(
  list(y ~ 1 + offset(o1), ~ 1 + offset(o2)),
  data = d,
  weights = w,
  family = fam,
  method = "REML"
)
expect_numeric_equal(coef(bo) + c(0.2, -0.1), coef(b), tolerance = 1e-6)
expect_numeric_equal(
  predict(bo, type = "response"),
  b$fitted.values,
  tolerance = 1e-6
)
pm <- predict(bo, d[1:4, ], type = "response")
expect_numeric_equal(
  fam$cdf(fam$qf(0.5, pm), pm),
  rep(0.5, 4),
  tolerance = 1e-7
)

for (yy in list(c(-1, 1, 2), c(Inf, 1, 2), c(0, 0, 0))) {
  expect_error(
    gam(list(y ~ 1, ~1), data = data.frame(y = yy), family = fam),
    "gpd requires",
    fixed = TRUE,
    info = paste("response", paste(yy, collapse = ", "))
  )
}
expect_error(
  gam(list(y ~ 1, ~1), data = d, family = fam, weights = rep(0, nrow(d))),
  "weights",
  fixed = TRUE
)
expect_error(
  gam(list(y ~ 1, ~1), data = d, family = fam, weights = rep(-1, nrow(d))),
  "negative",
  fixed = TRUE
)
expect_error(
  gam(list(y ~ 1, ~1), data = d, family = fam, start = c(-10, -10)),
  "starting coefficients",
  fixed = TRUE
)

# Omitting a missing response should recover the original weighted fit.
dna <- rbind(d, d[1, ])
dna$y[nrow(dna)] <- NA
bn <- gam(
  list(y ~ 1, ~1),
  data = dna,
  family = fam,
  weights = w,
  method = "REML",
  na.action = na.omit
)
expect_numeric_equal(coef(bn), coef(b), tolerance = 1e-6)

# Residual conventions and warnings for nonexistent moments.
o <- list(
  y = c(0, 1, 2, 3),
  fitted.values = cbind(rep(2, 4), 0),
  prior.weights = c(1, 1, 2, 0)
)
r <- fam$residuals(o)
expect_true(r[1] == -Inf)
expect_true(r[3] == 0)
expect_true(r[4] == 0)
expect_numeric_equal(r[2], -sqrt(2 * (log(2) + 0.5 - 1)), tolerance = 1e-7)
expect_numeric_equal(fam$residuals(o, "response"), o$y - 2, tolerance = 1e-7)
expect_numeric_equal(
  fam$residuals(o, "pearson"),
  (o$y - 2) * sqrt(o$prior.weights) / 2,
  tolerance = 1e-7
)
o$fitted.values[, 2] <- c(0.6, 1, -1.1, 2)
expect_warning(r <- fam$residuals(o, "pearson"), "moments", fixed = TRUE)
expect_true(is.na(r[1]))
expect_true(is.na(r[2]))
expect_true(r[4] == 0)
expect_warning(r <- fam$residuals(o, "response"), "moments", fixed = TRUE)
expect_true(is.na(r[2]))
expect_true(is.na(r[4]))
expect_warning(r <- fam$residuals(o), "shape <= -1", fixed = TRUE)
expect_true(is.na(r[3]))

# Extreme but representable quantiles/CDFs must not overflow intermediate
# products. These references evaluate the defining equations on the log scale.
q <- fam$qf(1 - exp(-20), matrix(c(1e-200, 40), 1))
expect_true(is.finite(q))
expect_true(q > 0)
expect_numeric_equal(
  fam$cdf(q, matrix(c(1e-200, 40), 1)),
  1 - exp(-20),
  tolerance = 1e-7
)
expect_numeric_equal(
  fam$cdf(1e+308, matrix(c(1, 10000), 1)),
  -expm1(-(log(10000) + log(1e+308)) / 10000),
  tolerance = 1e-7
)
expect_numeric_equal(
  log(fam$qf(0.9, matrix(c(1, -1e+308), 1))),
  -log(1e+308),
  tolerance = 1e-7
)
expect_numeric_equal(
  log(fam$cdf(1e-200, matrix(c(1, 1e-308), 1))),
  -200 * log(10),
  tolerance = 1e-7
)

# Check the fourth-order REML trace when two predictors share coefficients.
set.seed(42)
XX <- matrix(rnorm(60), 15L)
attr(XX, "lpi") <- list(1:2, 2:4)
yy <- seq(0.3, 1.5, length.out = nrow(XX))
beta <- c(0.1, -0.2, 0.3, 0.6)
d1b <- matrix(c(0.1, 0.3, 0.2, 0.15), ncol = 1L)
d2b <- matrix(c(0.1, 0.2, 0.07, 0.05), ncol = 1L)
weights <- rep(1, length(yy))
tr <- function(h) {
  b <- beta + drop(h * d1b + h^2 * d2b / 2)
  sum(diag(fam$ll(yy, XX, b, weights, fam, deriv = 1)$lbb))
}
h <- 2e-4
actual <- fam$ll(
  yy,
  XX,
  beta,
  weights,
  fam,
  deriv = 4,
  d1b = d1b,
  d2b = d2b,
  fh = structure(diag(4), pivot = 1:4),
  D = rep(1, 4)
)$trHid2H
expect_numeric_equal(
  actual,
  (tr(h) + tr(-h) - 2 * tr(0)) / h^2,
  tolerance = 1e-6
)

# Changing response units changes fitted scales and delta-method errors.
set.seed(7)
small <- data.frame(x = runif(200))
small$y <- fam$rd(cbind(exp(-50 + 0.7 * sin(small$x)), 0.1))
fit <- gam(list(y ~ x, ~1), data = small, family = fam, method = "REML")
pr <- predict(fit, type = "response", se.fit = TRUE)
link <- predict(fit, type = "link", se.fit = TRUE)
expect_numeric_equal(
  pr$fit[, 1] / fitted(fit)[, 1],
  rep(1, nrow(small)),
  tolerance = 1e-7
)
expect_numeric_equal(
  pr$se.fit[, 1] / (pr$fit[, 1] * link$se.fit[, 1]),
  rep(1, nrow(small)),
  tolerance = 1e-7
)

# Observe held-out support failures without losing valid rows or offsets.
direct_eta <- cbind(log(c(0.1, 0.9)), rep(log(0.1), 2))
direct <- fam$ll(
  c(1, 1),
  X = NULL,
  coef = NULL,
  wt = c(1, 1),
  family = fam,
  eta = direct_eta,
  deriv = 1,
  ncv = TRUE
)
expect_identical(direct$l0[1], -Inf)
expect_true(all(is.na(direct$l1[1, ])))
expect_true(is.finite(direct$l0[2]))
expect_true(all(is.finite(direct$l1[2, ])))
expect_numeric_equal(direct$l0[2], logdensity(1, 0.9, -0.4), tolerance = 1e-7)
