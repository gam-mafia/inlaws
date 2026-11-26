library("inlaws")

near <- function(x, y, tol = 1e-7) {
  stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)),
            all(abs(x - y) <= tol * pmax(1, abs(x), abs(y))))
}

stan_log_mass <- function(y, size, alpha, beta) {
  lchoose(y + size - 1, y) + lbeta(size + alpha, y + beta) -
    lbeta(alpha, beta)
}

to_stan <- function(p) {
  cbind(size = p[, 2L], alpha = 1 + p[, 3L], beta = p[, 1L] * p[, 3L] / p[, 2L])
}

from_stan <- function(p) {
  cbind(mu = p[, 1L] * p[, 3L] / (p[, 2L] - 1),
        size = p[, 1L], shape = p[, 2L] - 1)
}

differentiate <- function(f, x, direction, h = 1e-4) {
  step <- h * direction
  (f(x - 2 * step) - 8 * f(x - step) + 8 * f(x + step) -
     f(x + 2 * step)) / (12 * h)
}

f <- beta_nb()
y <- c(0, 1, 5, 28, 300, 17)
pars <- cbind(mu = c(1.4, 5.2, 5, 5.3, 17, .14),
              size = c(.4, 2.5, 1, 3.1, 13, .2),
              shape = c(1e-8, .07, .4, 2.3, 9, 14))
eta <- log(pars)
w <- c(.7, 1.2, 0, 3, 2, .4)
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
near(d$l, sum(reference(b)))
for (j in seq_along(b)) {
  near(d$lb[j], differentiate(function(x) sum(reference(x)), b, diag(3)[, j]))
  near(d$lbb[, j], differentiate(function(x) ll(x)$lb, b, diag(3)[, j]))
}
directions <- cbind(c(.4, -.2, .1), c(.1, .3, -.5))
second <- cbind(c(.3, .1, -.1), c(.2, -.2, .5), c(-.1, .3, .4))
V <- matrix(c(2, .3, .2, .3, 3, .1, .2, .1, 1), 3L)
higher <- ll(b, 4L, d1b = directions, d2b = second,
             fh = chol(solve(V), pivot = TRUE), D = rep(1, length(b)))
contracted <- ll(b, 2L, d1b = directions, fh = V)
for (j in 1:2) {
  delta <- differentiate(function(x) ll(x)$lbb, b, directions[, j])
  near(higher$d1H[[j]], delta)
  near(contracted$d1H[j], sum(V * delta))
}
column <- 0L
for (j in 1:2) for (k in j:2) {
  column <- column + 1L
  delta <- differentiate(function(x) ll(x, 3L, d1b = directions)$d1H[[j]],
                         b, directions[, k]) +
    differentiate(function(x) ll(x)$lbb, b, second[, column])
  near(higher$trHid2H[column], sum(V * delta))
}

# Check the CDF against independent numerical integration of the mixture.
q <- c(0, 5, 55, 555)
p <- cbind(size = c(2, .7, 3.4, 2.6), alpha = c(3.5, 1.08, 2.6, 1.3),
           beta = c(4.2, 1.1, 5.8, 3.1))
for (lower in c(TRUE, FALSE)) {
  expected <- vapply(seq_along(q), function(i) {
    integrate(function(s) pnbinom(q[i], size = p[i, 1L], prob = s, lower.tail = lower) *
      dbeta(s, p[i, 2L], p[i, 3L]), 0, 1, rel.tol = 1e-10)$value
  }, numeric(1))
  near(f$cdf(q, from_stan(p), lower.tail = lower), expected)
  near(f$cdf(q, from_stan(p), lower.tail = lower, logp = TRUE), log(expected))
  near(f$cdf(q, from_stan(p[, c(3, 2, 1)]), lower.tail = lower), expected)
}

# A geometric likelihood with Beta(alpha, 1) mixing has a closed survival
# function, including when the ordinary CDF rounds to one.
alpha <- 1.03
heavy <- from_stan(cbind(size = 1, alpha = alpha, beta = 1))
log_survival <- function(q, alpha) lbeta(alpha, q + 2) - lbeta(alpha, 1)
q <- c(0, 2, 2.4, 1e3, 1e8, 1e17, 1e60)
near(f$cdf(q, heavy, logp = TRUE, lower.tail = FALSE),
     log_survival(floor(q), alpha), 1e-9)
stopifnot(f$cdf(1e60, heavy) == 1, f$cdf(1e60, heavy, lower.tail = FALSE) > 0)
# With arbitrary mixing shapes the leading survival term is C * q^(-alpha).
# Check log tails beyond the underflow threshold of ordinary probabilities.
p <- cbind(size = c(2.7, 8.5), alpha = c(1.12, 8.5), beta = c(.45, 6.2))
tail_constant <- lgamma(p[, 1L] + p[, 2L]) - lgamma(p[, 1L]) -
  log(p[, 2L]) - lbeta(p[, 2L], p[, 3L])
near(f$cdf(1e200, from_stan(p), logp = TRUE, lower.tail = FALSE),
     tail_constant - p[, 2L] * log(1e200), 1e-10)
log_tail <- log(c(.35, 3e-4, 1e-9))
q <- f$qf(log_tail, heavy, log.p = TRUE, lower.tail = FALSE)
stopifnot(all(is.finite(q)), max(q) > 1e7, all(q == floor(q)),
          all(log_survival(q, alpha) <= log_tail + 1e-12),
          all(log_survival(q - 1, alpha) > log_tail - 1e-12))
near(f$qf(-expm1(log_tail), heavy), q, 1e-7)
geometric <- from_stan(cbind(size = 1, alpha = 1.3, beta = .03))
small_log_tail <- lbeta(1.3, .03 + 1:2 + 1) - lbeta(1.3, .03)
stopifnot(f$qf(mean(small_log_tail), geometric, log.p = TRUE, lower.tail = FALSE) == 2)
stopifnot(identical(f$qf(c(0, 1), heavy), c(0, Inf)),
          f$qf(-50, heavy, log.p = TRUE, lower.tail = FALSE) == Inf,
          identical(f$cdf(c(-Inf, -1, Inf), heavy), c(0, 0, 1)),
          is.na(f$cdf(NA_real_, heavy)))

# The first parameter is the arithmetic mean throughout the model domain.
# The variance exists only for shape > 1.
y <- c(0, 2, 3, 4, 5)
p <- cbind(mu = c(3, 2, 4, 6, 2), size = 2, shape = c(exp(-40), .3, .8, 1, 3))
stan <- to_stan(p)
w <- seq(.5, 1.5, length.out = length(y))
diagnostics <- f$gratia_diagnostics(p, w, 1, y, log(p))
stopifnot(!diagnostics$continuous, diagnostics$mean_available,
          !diagnostics$variance_available,
          all(is.na(diagnostics$variance[1:4])))
near(diagnostics$mean, p[, 1L])
# At this shape, alpha rounds to one. The rare nonzero probability remains
# first order in Stan's beta, with coefficient digamma(alpha + size) - digamma(alpha).
thin_tail <- log(stan[1L, 3L]) + log(digamma(3) - digamma(1))
near(f$cdf(0, p[1L, , drop = FALSE], logp = TRUE, lower.tail = FALSE),
     thin_tail, 1e-10)
odds <- stan[5L, 3L] / (stan[5L, 2L] - 1)
odds2 <- odds * (stan[5L, 3L] + 1) / (stan[5L, 2L] - 2)
near(diagnostics$variance[5L], 2 * odds + 6 * odds2 - 4 * odds^2)
near(diagnostics$cdf_left(y + .5), diagnostics$cdf(y))
near(diagnostics$cdf_left(y), f$cdf(y - 1, p))
near(diagnostics$cdf_left(y, log_p = TRUE, lower_tail = FALSE),
     f$cdf(y - 1, p, logp = TRUE, lower.tail = FALSE))
near(diagnostics$qf(.4), f$qf(.4, p))
response <- diagnostics$diagnostic_residuals(y, "response")
pearson <- diagnostics$diagnostic_residuals(y, "pearson")
stopifnot(all(is.na(pearson[1:4])))
near(response, y - p[, 1L])
near(pearson[5L], sqrt(w[5L]) * response[5L] / sqrt(diagnostics$variance[5L]))
deviance <- diagnostics$diagnostic_residuals(y, "deviance")
near(deviance^2, 2 * w * (dpois(y, y, log = TRUE) -
                           stan_log_mass(y, stan[, 1L], stan[, 2L], stan[, 3L])))
set.seed(842)
sim <- f$rd(from_stan(cbind(size = rep(1, 8000L), alpha = 1.1, beta = 1)))
stopifnot(all(is.finite(sim)), all(sim >= 0 & sim == floor(sim)))
near(mean(sim > 3), exp(log_survival(3, 1.1)), .02)
known_mean <- 1.25
sim <- f$rd(cbind(mu = rep(known_mean, 8000L), size = 2, shape = 8))
near(mean(sim), known_mean, .04)
stopifnot(all(diagnostics$rd() >= 0))

# Fit data generated by R's beta/NB mixture with an interior smoothness
# optimum. Offsets in the other predictors help identify their intercepts.
set.seed(7313)
n <- 850L
dat <- data.frame(x = runif(n), os = runif(n, -.8, .8),
                  oa = runif(n, -.15, .15), ob = runif(n, -.15, .15),
                  w = runif(n, .8, 1.2))
sim_pars <- with(dat, cbind(mu = exp(1.8 + 1.2 * sin(2 * pi * x) + ob),
                           size = .95 * exp(os), shape = .6 * exp(oa)))
stan <- to_stan(sim_pars)
prob <- rbeta(n, stan[, 2L], stan[, 3L])
dat$y <- rnbinom(n, size = stan[, 1L], prob = prob)
form <- list(y ~ s(x, k = 6) + offset(ob), ~ offset(os), ~ offset(oa))
for (method in c("REML", "NCV", "QNCV")) {
  fit <- gam(form, family = beta_nb(), data = dat, weights = w, method = method)
  stopifnot(identical(fit$method, method), length(fit$sp) == 1L,
            is.finite(fit$sp), fit$sp > 0,
            identical(fit$outer.info$conv, "full convergence"),
            is.finite(fit$gcv.ubre), all(is.finite(coef(fit))),
            all(is.finite(vcov(fit))))
  if (method == "REML") {
    reml <- fit
  } else {
    stopifnot(identical(fit$family$qapprox, method == "QNCV"), is.finite(fit$NCV))
    # Check both scores against the Stan likelihood along the deletion step.
    eta <- fit$linear.predictors
    delta <- attr(fit$gcv.ubre, "eta.cv") - eta
    score <- function(t) {
      p <- to_stan(exp(eta + t * delta))
      -sum(dat$w * stan_log_mass(dat$y, p[, 1L], p[, 2L], p[, 3L]))
    }
    exact <- score(1)
    optimized <- as.numeric(fit$gcv.ubre)
    if (method == "NCV") {
      near(optimized, exact, 1e-10)
    } else {
      h <- .01
      s <- vapply((-2:2) * h, score, numeric(1))
      first <- sum(s * c(1, -8, 0, 8, -1)) / (12 * h)
      second <- sum(s * c(-1, 16, -30, 16, -1)) / (12 * h^2)
      stopifnot(abs(optimized - (s[3L] + first + second / 2)) < 2e-5,
                abs(optimized - exact) > 5e-5)
    }
  }
}
lp <- predict(reml, type = "link", se.fit = TRUE)
p <- predict(reml, type = "response", se.fit = TRUE)
stopifnot(identical(dim(p$fit), c(n, 3L)), all(is.finite(p$se.fit)),
          identical(colnames(fitted(reml)), c("mu", "size", "shape")))
near(p$fit, exp(lp$fit))
near(p$se.fit, p$fit * lp$se.fit)
near(predict(reml, newdata = dat[2:4, ], type = "response"), p$fit[2:4, ])
near(predict(reml, newdata = dat[2L, ], type = "response"), p$fit[2L, ])
stan <- to_stan(p$fit)
near(as.numeric(logLik(reml)),
     sum(dat$w * stan_log_mass(dat$y, stan[, 1L], stan[, 2L], stan[, 3L])))
near(residuals(reml, type = "response"), dat$y - p$fit[, 1L])
infinite_var <- p$fit[, 3L] <= 1
stopifnot(any(infinite_var), all(is.na(residuals(reml, type = "pearson")[infinite_var])))

if (requireNamespace("gratia", quietly = TRUE)) {
  # Older gratia releases do not yet consume native distribution factories.
  ns <- asNamespace("gratia")
  has_factory <- any(vapply(ls(ns, all.names = TRUE), function(name) {
    object <- get(name, ns)
    is.function(object) && any(grepl("gratia_diagnostics", deparse(body(object)), fixed = TRUE))
  }, logical(1)))
  if (has_factory) {
    pit <- gratia::quantile_residuals(reml, type = "pit", seed = 11)
    quantile <- gratia::quantile_residuals(reml, type = "quantile", seed = 11)
    stopifnot(length(pit) == n, all(pit >= 0 & pit <= 1), all(is.finite(quantile)))
    plot <- gratia::appraise(reml, type = "quantile", ppcheck = TRUE, n_ppc = 3, seed = 11)
    stopifnot(inherits(plot, "patchwork"))
    qq <- gratia::qq_plot(reml, method = "simulate", type = "deviance",
                          n_simulate = 3, seed = 11)
    stopifnot(inherits(qq, "ggplot"))
    if ("dharma_residuals" %in% getNamespaceExports("gratia")) {
      dharma <- gratia::dharma_residuals(reml, n = 12, seed = 11)
      stopifnot(length(dharma) == n, all(dharma >= 0 & dharma <= 1))
    }
  }
}
