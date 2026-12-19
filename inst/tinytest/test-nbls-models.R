source("helpers.R", local = TRUE)

source("helpers-nbls.R", local = TRUE)

# REML should recover the two simulated trends. Reuse this fit for
# prediction, likelihood and residual checks on the response scale.
fit <- gam(form, data = d, family = nbls(), method = 'REML', control = control)
check_nbls_fit(fit)
expect_true(cor(log(fit$fitted.values[, 1]), log(d$mu)) > 0.9)
expect_true(cor(log(fit$fitted.values[, 2]), log(d$theta)) > 0.8)

# Prediction standard errors agree with model-matrix covariance calculations.
nd <- d[1:11, ]
X <- predict(fit, nd, type = "lpmatrix")
lp <- predict(fit, nd, type = "link", se.fit = TRUE)
pr <- predict(fit, nd, type = "response", se.fit = TRUE)
for (j in 1:2) {
  ind <- attr(X, "lpi")[[j]]
  Xi <- X[, ind, drop = FALSE]
  se <- sqrt(rowSums((Xi %*% fit$Vp[ind, ind]) * Xi))
  expect_max_error(lp$se.fit[, j], se, tolerance = 1e-6, info = paste("j", j))
  expect_max_error(
    pr$fit[, j],
    exp(lp$fit[, j]),
    tolerance = 1e-6,
    info = paste("j", j)
  )
  expect_max_error(
    pr$se.fit[, j],
    pr$fit[, j] * se,
    tolerance = 1e-6,
    info = paste("j", j)
  )
}
expect_max_error(
  fit$deviance,
  sum(residuals(fit, type = "deviance")^2),
  tolerance = 1e-6
)
expect_max_error(
  residuals(fit, type = "response"),
  d$y - fit$fitted.values[, 1],
  tolerance = 1e-6
)
expect_max_error(
  residuals(fit, type = "pearson"),
  (d$y - fit$fitted.values[, 1]) /
    sqrt(
      fit$fitted.values[, 1] + fit$fitted.values[, 1]^2 / fit$fitted.values[, 2]
    ),
  tolerance = 1e-6
)
expect_max_error(
  residuals(fit, "scaled.pearson"),
  residuals(fit, "pearson"),
  tolerance = 1e-6
)
expect_max_error(as.numeric(logLik(fit)), fit$l, tolerance = 1e-6)
expect_max_error(
  AIC(fit),
  -2 * as.numeric(logLik(fit)) + 2 * attr(logLik(fit), "df"),
  tolerance = 1e-6
)
# The null model holds the fitted sizes and mean offset fixed.
# Only the intercept is optimised for the deviance comparison.
null <- optimize(
  function(a) {
    -sum(dnbinom(
      d$y,
      mu = exp(a + d$a),
      size = fit$fitted.values[, 2],
      log = TRUE
    ))
  },
  c(-10, 10),
  tol = 1e-9
)
sat <- sum(dnbinom(d$y, mu = d$y, size = fit$fitted.values[, 2], log = TRUE))
expect_max_error(
  fit$null.deviance,
  2 * (sat + null$objective),
  tolerance = 1e-6
)

# Distribution callbacks at fitted and predicted mean/size parameters.
fam <- fit$family
expect_max_error(
  fam$cdf(nd$y, pr$fit),
  pnbinom(nd$y, mu = pr$fit[, 1], size = pr$fit[, 2]),
  tolerance = 1e-6
)
expect_max_error(
  fam$cdf(nd$y, pr$fit, logp = TRUE),
  pnbinom(nd$y, mu = pr$fit[, 1], size = pr$fit[, 2], log.p = TRUE),
  tolerance = 1e-6
)
for (p in c(0.2, 0.8)) {
  expect_max_error(
    fam$qf(p, pr$fit),
    qnbinom(p, mu = pr$fit[, 1], size = pr$fit[, 2]),
    tolerance = 1e-6,
    info = paste("probability", p)
  )
}
set.seed(1)
a <- fam$rd(fitted(fit))
set.seed(1)
expect_max_error(
  a,
  rnbinom(n, mu = fitted(fit)[, 1], size = fitted(fit)[, 2]),
  tolerance = 1e-6
)
expect_length(fam$rd(pr$fit[1, , drop = FALSE]), 1L)

# Constant predictors give the joint MLE, independent of nb()'s REML treatment.
constant <- gam(list(y ~ 1, ~1), data = d, family = nbls(), method = "REML")
mle <- optim(
  coef(constant) + 0.1,
  function(b) {
    -sum(dnbinom(d$y, mu = exp(b[1]), size = exp(b[2]), log = TRUE))
  },
  method = "BFGS",
  control = list(reltol = 1e-12)
)
expect_max_error(coef(constant), mle$par, tolerance = 1e-5)

# Integer likelihood weights equal replication. Zero-weight observations are
# omitted. These parametric models avoid changing data-dependent spline bases.
d$w <- sample(0:3, n, replace = TRUE)
weighted <- gam(
  list(y ~ x + offset(a), ~ z + offset(b)),
  data = d,
  weights = w,
  family = nbls(),
  method = "REML"
)
replicated <- gam(
  list(y ~ x + offset(a), ~ z + offset(b)),
  data = d[rep(seq_len(n), d$w), ],
  family = nbls(),
  method = "REML"
)
expect_max_error(coef(weighted), coef(replicated), tolerance = 1e-5)
omitted <- gam(
  list(y ~ x + offset(a), ~ z + offset(b)),
  data = d[d$w > 0, ],
  weights = w,
  family = nbls(),
  method = "REML"
)
expect_max_error(coef(weighted), coef(omitted), tolerance = 1e-5)
expect_max_error(
  residuals(weighted, "pearson"),
  sqrt(d$w) *
    (d$y - weighted$fitted.values[, 1]) /
    sqrt(
      weighted$fitted.values[, 1] +
        weighted$fitted.values[, 1]^2 / weighted$fitted.values[, 2]
    ),
  tolerance = 1e-6
)

# An explicit start must pass through the initialiser unchanged.
provided <- c(1, 0.2, 0.5, 0.3)
init <- getFromNamespace(".nbls_initialize", "inlaws")
X <- cbind(1, d$x, 1, d$z)
attr(X, "lpi") <- list(1:2, 3:4)
expect_identical(
  init(d$y, X, matrix(0, 0, 4), rep(1, n), NULL, provided, nbls()),
  provided
)

# Input validation and invalid line-search trials.
for (links in list(
  "log",
  list("log", "identity"),
  list("inverse", "log"),
  list(NA_character_, "log")
)) {
  expect_error(
    nbls(links),
    "two links",
    info = paste("links", paste(links, collapse = ", "))
  )
}
expect_error(
  init(c(-1, 1), X[1:2, ], matrix(0, 0, 4), c(1, 1), NULL, NULL, nbls()),
  "counts"
)
expect_error(
  init(c(0.5, 1), X[1:2, ], matrix(0, 0, 4), c(1, 1), NULL, NULL, nbls()),
  "counts"
)
expect_error(
  init(d$y, X, matrix(0, 0, 4), rep(-1, n), NULL, NULL, nbls()),
  "weights"
)
expect_error(
  init(d$y, X, matrix(0, 0, 4), rep(Inf, n), NULL, NULL, nbls()),
  "weights"
)
expect_error(
  init(d$y, X, matrix(0, 0, 4), rep(0, n), NULL, NULL, nbls()),
  "positive-weight"
)
expect_error(
  gam(list(y ~ 1, ~1), data = data.frame(y = rep(0, 20)), family = nbls()),
  "all-zero"
)
expect_error(gam(y ~ x, data = d, family = nbls()), "linear predictors")
for (link in c("log", "identity", "sqrt")) {
  fam <- nbls(list(link, "log"))
  eta <- cbind(rep(if (link == "log") 1000 else -1, n), rep(0, n))
  bad <- fam$ll(d$y, X, provided, rep(1, n), fam, eta = eta, deriv = 1)
  expect_identical(bad$l, -Inf, info = paste("link", link))
}

# An extrapolated mean must stay on the positive branch used during fitting.
set.seed(419)
ex <- data.frame(x = runif(200))
ex$y <- rnbinom(nrow(ex), mu = 2 + 5 * ex$x, size = 3)
nd <- data.frame(x = c(0.5, -10))
for (lnk in c("identity", "sqrt")) {
  f <- nbls(list(lnk, "log"))
  model <- gam(list(y ~ x, ~ 1), family = f, method = "REML", data = ex)
  lp <- predict(model, nd, type = "link", se.fit = TRUE)
  pr <- predict(model, nd, type = "response", se.fit = TRUE)
  expect_true(lp$fit[1, 1] > 0 && lp$fit[2, 1] < 0)
  expect_true(is.na(pr$fit[2, 1]) && is.na(pr$se.fit[2, 1]))
  expect_true(all(is.finite(pr$fit[, 2])) && all(is.finite(pr$se.fit[, 2])))
  expect_equal(predict(model, nd, type = "response"), pr$fit)
  power <- if (lnk == "sqrt") 2 else 1
  expect_numeric_equal(pr$fit[1, 1], lp$fit[1, 1]^power, 1e-10)
  expect_numeric_equal(pr$se.fit[1, 1],
    lp$se.fit[1, 1] * power * lp$fit[1, 1]^(power - 1), 1e-10)
  expect_true(is.na(f$linfo[[1]]$linkinv(0)) && is.na(f$linfo[[1]]$mu.eta(0)))
  expanded <- rbind(ex, data.frame(y = 0, x = -10))
  expanded$w <- c(rep(1, nrow(ex)), 0)
  refit <- gam(list(y ~ x, ~ 1), family = f, method = "REML",
               data = expanded, weights = w)
  expect_numeric_equal(deviance(refit), deviance(model), 1e-7)
}
