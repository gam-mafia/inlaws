source("helpers-beta-nb.R", local = TRUE)

from_stan <- function(p) {
  cbind(
    mu = p[, 1L] * p[, 3L] / (p[, 2L] - 1),
    size = p[, 1L],
    shape = p[, 2L] - 1
  )
}

differentiate <- function(f, x, direction, h = 1e-4) {
  step <- h * direction
  (f(x - 2 * step) - 8 * f(x - step) + 8 * f(x + step) - f(x + 2 * step)) /
    (12 * h)
}

f <- beta_nb()
y <- c(0, 1, 5, 28, 300, 17)
pars <- cbind(
  mu = c(1.4, 5.2, 5, 5.3, 17, 0.14),
  size = c(0.4, 2.5, 1, 3.1, 13, 0.2),
  shape = c(1e-8, 0.07, 0.4, 2.3, 9, 14)
)
eta <- log(pars)
w <- c(0.7, 1.2, 0, 3, 2, 0.4)
X <- matrix(1, nrow(pars), 3L)
attr(X, "lpi") <- as.list(1:3)
offset <- as.list(as.data.frame(eta))
b <- numeric(3)
ll <- function(b, deriv = 1L, ...) {
  f$ll(y, X, b, w, f, offset = offset, deriv = deriv, ...)
}
reference <- function(b) {
  p <- to_stan(exp(sweep(eta, 2L, b, `+`)))
  w * stan_log_mass(y, p[, 1L], p[, 2L], p[, 3L])
}

# The weighted likelihood uses the full Stan mass. Check derivatives on the
# predictor scale, including mixed derivatives needed by smoothness selection.
d <- ll(b)
expect_close(d$l, sum(reference(b)))
for (j in seq_along(b)) {
  expect_close(
    d$lb[j],
    differentiate(function(x) sum(reference(x)), b, diag(3)[, j]),
    info = paste("column", j)
  )
  expect_close(
    d$lbb[, j],
    differentiate(function(x) ll(x)$lb, b, diag(3)[, j]),
    info = paste("column", j)
  )
}
directions <- cbind(c(0.4, -0.2, 0.1), c(0.1, 0.3, -0.5))
second <- cbind(c(0.3, 0.1, -0.1), c(0.2, -0.2, 0.5), c(-0.1, 0.3, 0.4))
V <- matrix(c(2, 0.3, 0.2, 0.3, 3, 0.1, 0.2, 0.1, 1), 3L)
higher <- ll(
  b,
  4L,
  d1b = directions,
  d2b = second,
  fh = chol(solve(V), pivot = TRUE),
  D = rep(1, length(b))
)
contracted <- ll(b, 2L, d1b = directions, fh = V)
for (j in 1:2) {
  delta <- differentiate(function(x) ll(x)$lbb, b, directions[, j])
  expect_close(higher$d1H[[j]], delta, info = paste("column", j))
  expect_close(contracted$d1H[j], sum(V * delta), info = paste("column", j))
}
column <- 0L
for (j in 1:2) {
  for (k in j:2) {
    column <- column + 1L
    delta <- differentiate(
      function(x) ll(x, 3L, d1b = directions)$d1H[[j]],
      b,
      directions[, k]
    ) +
      differentiate(function(x) ll(x)$lbb, b, second[, column])
    expect_close(
      higher$trHid2H[column],
      sum(V * delta),
      info = paste("j", j, "k", k)
    )
  }
}

# Check the CDF against independent numerical integration of the mixture.
q <- c(0, 5, 55, 555)
p <- cbind(
  size = c(2, 0.7, 3.4, 2.6),
  alpha = c(3.5, 1.08, 2.6, 1.3),
  beta = c(4.2, 1.1, 5.8, 3.1)
)
for (lower in c(TRUE, FALSE)) {
  expected <- vapply(
    seq_along(q),
    function(i) {
      integrate(
        function(s) {
          pnbinom(q[i], size = p[i, 1L], prob = s, lower.tail = lower) *
            dbeta(s, p[i, 2L], p[i, 3L])
        },
        0,
        1,
        rel.tol = 1e-10
      )$value
    },
    numeric(1)
  )
  expect_close(
    f$cdf(q, from_stan(p), lower.tail = lower),
    expected,
    info = paste("lower", lower)
  )
  expect_close(
    f$cdf(q, from_stan(p), lower.tail = lower, logp = TRUE),
    log(expected),
    info = paste("lower", lower)
  )
  expect_close(
    f$cdf(q, from_stan(p[, c(3, 2, 1)]), lower.tail = lower),
    expected,
    info = paste("lower", lower)
  )
}

# A geometric likelihood with Beta(alpha, 1) mixing has a closed survival
# function, including when the ordinary CDF rounds to one.
alpha <- 1.03
heavy <- from_stan(cbind(size = 1, alpha = alpha, beta = 1))
log_survival <- function(q, alpha) lbeta(alpha, q + 2) - lbeta(alpha, 1)
q <- c(0, 2, 2.4, 1e3, 1e8, 1e17, 1e60)
expect_close(
  f$cdf(q, heavy, logp = TRUE, lower.tail = FALSE),
  log_survival(floor(q), alpha),
  1e-9
)
expect_true(f$cdf(1e+60, heavy) == 1)
expect_true(f$cdf(1e+60, heavy, lower.tail = FALSE) > 0)
# With arbitrary mixing shapes the leading survival term is C * q^(-alpha).
# Check log tails beyond the underflow threshold of ordinary probabilities.
p <- cbind(size = c(2.7, 8.5), alpha = c(1.12, 8.5), beta = c(0.45, 6.2))
tail_constant <- lgamma(p[, 1L] + p[, 2L]) -
  lgamma(p[, 1L]) -
  log(p[, 2L]) -
  lbeta(p[, 2L], p[, 3L])
expect_close(
  f$cdf(1e200, from_stan(p), logp = TRUE, lower.tail = FALSE),
  tail_constant - p[, 2L] * log(1e200),
  1e-10
)
log_tail <- log(c(0.35, 3e-4, 1e-9))
q <- f$qf(log_tail, heavy, log.p = TRUE, lower.tail = FALSE)
expect_true(all(is.finite(q)))
expect_true(max(q) > 1e+07)
expect_true(all(q == floor(q)))
expect_true(all(log_survival(q, alpha) <= log_tail + 1e-12))
expect_true(all(log_survival(q - 1, alpha) > log_tail - 1e-12))
expect_close(f$qf(-expm1(log_tail), heavy), q, 1e-7)
geometric <- from_stan(cbind(size = 1, alpha = 1.3, beta = 0.03))
small_log_tail <- lbeta(1.3, 0.03 + 1:2 + 1) - lbeta(1.3, 0.03)
expect_true(
  f$qf(mean(small_log_tail), geometric, log.p = TRUE, lower.tail = FALSE) == 2
)
expect_identical(f$qf(c(0, 1), heavy), c(0, Inf))
expect_true(f$qf(-50, heavy, log.p = TRUE, lower.tail = FALSE) == Inf)
expect_identical(f$cdf(c(-Inf, -1, Inf), heavy), c(0, 0, 1))
expect_true(is.na(f$cdf(NA_real_, heavy)))

# The first parameter is the arithmetic mean throughout the model domain.
# The variance exists only for shape > 1.
y <- c(0, 2, 3, 4, 5)
p <- cbind(mu = c(3, 2, 4, 6, 2), size = 2, shape = c(exp(-40), 0.3, 0.8, 1, 3))
stan <- to_stan(p)
w <- seq(0.5, 1.5, length.out = length(y))
diagnostics <- f$gratia_diagnostics(p, w, 1, y, log(p))
expect_true(!diagnostics$continuous)
expect_true(diagnostics$mean_available)
expect_true(!diagnostics$variance_available)
expect_true(all(is.na(diagnostics$variance[1:4])))
expect_close(diagnostics$mean, p[, 1L])
# At this shape, alpha rounds to one. The rare nonzero probability remains
# first order in Stan's beta, with coefficient digamma(alpha + size) - digamma(alpha).
thin_tail <- log(stan[1L, 3L]) + log(digamma(3) - digamma(1))
expect_close(
  f$cdf(0, p[1L, , drop = FALSE], logp = TRUE, lower.tail = FALSE),
  thin_tail,
  1e-10
)
odds <- stan[5L, 3L] / (stan[5L, 2L] - 1)
odds2 <- odds * (stan[5L, 3L] + 1) / (stan[5L, 2L] - 2)
expect_close(diagnostics$variance[5L], 2 * odds + 6 * odds2 - 4 * odds^2)
expect_close(diagnostics$cdf_left(y + .5), diagnostics$cdf(y))
expect_close(diagnostics$cdf_left(y), f$cdf(y - 1, p))
expect_close(
  diagnostics$cdf_left(y, log_p = TRUE, lower_tail = FALSE),
  f$cdf(y - 1, p, logp = TRUE, lower.tail = FALSE)
)
expect_close(diagnostics$qf(.4), f$qf(.4, p))
response <- diagnostics$diagnostic_residuals(y, "response")
pearson <- diagnostics$diagnostic_residuals(y, "pearson")
expect_true(all(is.na(pearson[1:4])))
expect_close(response, y - p[, 1L])
expect_close(
  pearson[5L],
  sqrt(w[5L]) * response[5L] / sqrt(diagnostics$variance[5L])
)
deviance <- diagnostics$diagnostic_residuals(y, "deviance")
expect_close(
  deviance^2,
  2 *
    w *
    (dpois(y, y, log = TRUE) -
      stan_log_mass(y, stan[, 1L], stan[, 2L], stan[, 3L]))
)
set.seed(842)
sim <- f$rd(from_stan(cbind(size = rep(1, 8000L), alpha = 1.1, beta = 1)))
expect_true(all(is.finite(sim)))
expect_true(all(sim >= 0 & sim == floor(sim)))
expect_close(mean(sim > 3), exp(log_survival(3, 1.1)), .02)
known_mean <- 1.25
sim <- f$rd(cbind(mu = rep(known_mean, 8000L), size = 2, shape = 8))
expect_close(mean(sim), known_mean, .04)
expect_true(all(diagnostics$rd() >= 0))

# Check all three inverse links and the delta-method standard errors.
reml <- fit_model("REML")
lp <- predict(reml, type = "link", se.fit = TRUE)
p <- predict(reml, type = "response", se.fit = TRUE)
expect_identical(dim(p$fit), c(n, 3L))
expect_true(all(is.finite(p$se.fit)))
expect_identical(colnames(fitted(reml)), c("mu", "size", "shape"))
expect_close(p$fit, exp(lp$fit))
expect_close(p$se.fit, p$fit * lp$se.fit)
expect_close(
  predict(reml, newdata = dat[2:4, ], type = "response"),
  p$fit[2:4, ]
)
expect_close(predict(reml, newdata = dat[2L, ], type = "response"), p$fit[2L, ])
stan <- to_stan(p$fit)
expect_close(
  as.numeric(logLik(reml)),
  sum(dat$w * stan_log_mass(dat$y, stan[, 1L], stan[, 2L], stan[, 3L]))
)
expect_close(residuals(reml, type = "response"), dat$y - p$fit[, 1L])
infinite_var <- p$fit[, 3L] <= 1
expect_true(any(infinite_var))
expect_true(all(is.na(residuals(reml, type = "pearson")[infinite_var])))

# The smooth and intercept-only fits share the same null model. All three
# offsets and the case weights must be retained when fitting that reference.
null_fit <- gam(
  list(y ~ offset(ob), ~ offset(os), ~ offset(oa)),
  data = dat, weights = w, family = beta_nb(), method = "REML"
)
expect_close(reml$null.deviance, deviance(null_fit))
expect_close(null_fit$null.deviance, deviance(null_fit))
expect_close(summary(null_fit)$dev.expl, 0)
expect_close(summary(reml)$dev.expl, 1 - deviance(reml) / deviance(null_fit))

# Remove the mean intercept in the formula and the shape intercept during
# setup. Only the size intercept remains free. Independently maximise its
# weighted Stan mass against the saturated Poisson log likelihood.
mixed <- gam(
  list(y ~ 0 + x + offset(ob), ~ offset(os), ~ ob + offset(oa)),
  drop.intercept = c(FALSE, FALSE, TRUE),
  data = dat, weights = w, family = beta_nb(), method = "REML"
)
null_deviance <- function(size = 0, shape = 0) {
  p <- to_stan(exp(cbind(dat$ob, dat$os + size, dat$oa + shape)))
  ll <- stan_log_mass(dat$y, p[, 1L], p[, 2L], p[, 3L])
  2 * sum(dat$w * (dpois(dat$y, dat$y, log = TRUE) - ll))
}
size_fit <- optimize(null_deviance, c(-4, 4), tol = 1e-9)
expect_close(mixed$null.deviance, size_fit$objective)

# When the fitted log shape varies widely, starting at its average can
# leave the null fit in a flat tail. Check the optimum on the log scale.
shape_only <- gam(
  list(y ~ 0 + x + offset(ob), ~ 0 + x + offset(os), ~ x + offset(oa)),
  data = dat, weights = w, family = beta_nb(), method = "REML"
)
shape_fit <- optimize(
  function(b) null_deviance(shape = b), c(-4, 4), tol = 1e-9
)
expect_close(shape_only$null.deviance, shape_fit$objective)

# No intercepts leave just the three offsets, with no optimisation.
no_intercepts <- gam(
  list(y ~ 0 + x + offset(ob), ~ 0 + oa + offset(os), ~ 0 + ob + offset(oa)),
  data = dat, weights = w, family = beta_nb(), method = "REML"
)
expect_close(no_intercepts$null.deviance, null_deviance())

# Without offsets, a size-only null has mean and shape one. Interchanging
# size and 1/size preserves the mass, so log size zero is stationary. Here
# the maxima lie on either side of zero. Search just the negative half.
set.seed(222)
size_data <- data.frame(x = runif(200, 0.8, 1.2), z = runif(200, -1, 1))
size_data$y <- f$rd(cbind(exp(log(10) * size_data$x), 6, exp(0.5 * size_data$z)))
size_only <- gam(
  list(y ~ 0 + x, ~ 1, ~ 0 + z),
  data = size_data, family = f, method = "REML"
)
size_loglik <- function(b) sum(stan_log_mass(size_data$y, exp(b), 2, exp(-b)))
best <- optimize(size_loglik, c(-7, 0), maximum = TRUE)
saturated <- sum(dpois(size_data$y, size_data$y, log = TRUE))
expect_close(size_only$null.deviance, 2 * (saturated - best$objective))

if (requireNamespace("gratia", quietly = TRUE)) {
  # Older gratia releases do not yet consume native distribution factories.
  ns <- asNamespace("gratia")
  has_factory <- any(vapply(
    ls(ns, all.names = TRUE),
    function(name) {
      object <- get(name, ns)
      is.function(object) &&
        any(grepl("gratia_diagnostics", deparse(body(object)), fixed = TRUE))
    },
    logical(1)
  ))
  if (has_factory) {
    pit <- gratia::quantile_residuals(reml, type = "pit", seed = 11)
    quantile <- gratia::quantile_residuals(reml, type = "quantile", seed = 11)
    expect_length(pit, n)
    expect_true(all(pit >= 0 & pit <= 1))
    expect_true(all(is.finite(quantile)))
    plot <- gratia::appraise(
      reml,
      type = "quantile",
      ppcheck = TRUE,
      n_ppc = 3,
      seed = 11
    )
    expect_inherits(plot, "patchwork")
    qq <- gratia::qq_plot(
      reml,
      method = "simulate",
      type = "deviance",
      n_simulate = 3,
      seed = 11
    )
    expect_inherits(qq, "ggplot")
    if ("dharma_residuals" %in% getNamespaceExports("gratia")) {
      dharma <- gratia::dharma_residuals(reml, n = 12, seed = 11)
      expect_length(dharma, n)
      expect_true(all(dharma >= 0 & dharma <= 1))
    }
  }
}
