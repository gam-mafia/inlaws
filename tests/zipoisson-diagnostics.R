library("inlaws")

near <- function(x, y, tol = 1e-10) {
  stopifnot(isTRUE(all.equal(x, y, tolerance = tol, check.attributes = FALSE)))
}

# Enumerate the response PMF independently, including the sampling zeros.
fam <- zipoisson()
k <- 0:80
pars <- rbind(c(.2, .4), c(4, .35), c(7, .65))
for (i in seq_len(nrow(pars))) {
  mu <- pars[i, , drop = FALSE]
  pmf <- (1 - mu[1L, 2L]) * dpois(k, mu[1L, 1L])
  pmf[1L] <- pmf[1L] + mu[1L, 2L]
  cdf <- cumsum(pmf)
  mean <- sum(k * pmf)
  d <- fam$gratia_diagnostics(mu, 1, 1, 0, NULL)
  near(d$mean, mean)
  near(d$variance, sum((k - mean)^2 * pmf))
  near(fam$cdf(k, mu), cdf)
  near(d$cdf_left(k), c(0, head(cdf, -1L)))
  near(d$cdf_left(k + .4, lower_tail = FALSE), rev(cumsum(rev(c(pmf[-1L], 0)))))
  near(d$cdf(c(-Inf, -.1, 0, .75, Inf)), c(0, 0, pmf[1L], pmf[1L], 1))
  near(d$cdf(1 - 1e-9), pmf[1L])
  counts <- 1:7
  p <- cdf[counts] + .5 * pmf[counts + 1L]
  near(fam$qf(p, mu), counts)
  near(d$qf(log1p(-p), log_p = TRUE, lower_tail = FALSE), counts)
}

# The lower tail can be tiny even with extra zeros. The upper tail may
# remain usable on the log scale after fitted pi rounds to one or lambda to zero.
eta <- rbind(c(log(4), 40), c(log(1000), -1000), c(-900, 0), c(-500, 0))
mu <- cbind(exp(eta[, 1L]), plogis(eta[, 2L]))
d <- fam$gratia_diagnostics(mu, 1, 1, 0:3, eta)
upper <- d$cdf(c(0, 0, 0, 1), log_p = TRUE, lower_tail = FALSE)
near(upper, c(-40 + log1p(-exp(-4)), 0, -900 - log(2), -1000 - 2 * log(2)))
near(d$cdf(0, log_p = TRUE)[2L], log(2) - 1000)
near(d$mean[1L] / (4 * exp(-40)), 1)
near(d$variance[1L] / (20 * exp(-40)), 1)
near(d$qf(c(-41, -1, -2000, -1000), log_p = TRUE, lower_tail = FALSE),
  c(qpois(-1, 4, lower.tail = FALSE, log.p = TRUE),
    qpois(-1, 1000, lower.tail = FALSE, log.p = TRUE), 2, 1))

edge <- rbind(c(0, .5), c(3, 1), c(3, 0), c(NA, NA))
near(fam$cdf(0, edge), c(1, 1, exp(-3), NA))
near(fam$qf(1, edge), c(0, 0, Inf, NA))
near(fam$qf(0, edge), c(0, 0, 0, NA))
near(fam$qf(0, edge, lower.tail = FALSE), c(0, 0, Inf, NA))
near(fam$rd(edge)[c(1, 2, 4)], c(0, 0, NA))

# Finite link predictors can give overflowing means for zero-weight rows.
d <- fam$gratia_diagnostics(cbind(Inf, 1), 0, 1, 0, cbind(1000, 1000))
near(d$mean, 1)
near(d$variance, Inf)
near(d$cdf(2, log_p = TRUE, lower_tail = FALSE), -1000)
near(d$qf(-1001, log_p = TRUE, lower_tail = FALSE), Inf)
near(d$log_lik(0), 0)

# Jointly changing lambda and pi changes the sampled zero frequency and both
# moments. Prior weights do not enter the observation distribution.
set.seed(41842L)
n_draw <- 40000L
for (i in seq_len(nrow(pars))) {
  mu <- pars[rep(i, n_draw), , drop = FALSE]
  lambda <- mu[1L, 1L]
  structural <- mu[1L, 2L]
  d <- fam$gratia_diagnostics(mu, 0, 1, NULL, NULL)
  draw <- d$rd()
  near(mean(draw == 0), structural + (1 - structural) * exp(-lambda), .025)
  near(mean(draw), (1 - structural) * lambda, .04)
  near(var(draw), (1 - structural) * lambda * (1 + structural * lambda), .06)
}

set.seed(602174L)
n <- 340L
dat <- data.frame(x = runif(n), z = runif(n), w = rep(c(.5, 1, 1.5), length.out = n))
lambda <- exp(1.12 + .5 * sin(2 * pi * dat$x))
p <- plogis(-.65 + 1.2 * dat$z)
dat$y <- ifelse(runif(n) < p, 0, rpois(n, lambda))
dat$y[2L] <- dat$x[7L] <- NA_real_
dat$w[5L] <- 0
used <- complete.cases(dat)
fit <- mgcv::gam(list(y ~ s(x, k = 7), ~ z), data = dat, family = fam,
  weights = w, method = "REML", na.action = na.exclude)
y <- fit$y
mu <- fit$fitted.values
lambda <- mu[, 1L]
p <- mu[, 2L]
w <- fit$prior.weights
d <- fit$family$gratia_diagnostics(mu, w, 1, y, fit$linear.predictors)
true_mean <- (1 - p) * lambda
variance <- (1 - p) * lambda * (1 + p * lambda)
ell <- ifelse(y == 0, log(p + (1 - p) * exp(-lambda)),
  log1p(-p) + dpois(y, lambda, log = TRUE))
rr <- y - true_mean
pearson <- sqrt(w) * rr / sqrt(variance)
deviance <- sign(rr) * sqrt(2 * w * (dpois(y, y, log = TRUE) - ell))
near(d$mean, true_mean)
near(d$variance, variance)
near(d$log_lik(y), w * ell)
near(d$diagnostic_residuals(y, "response"), rr)
near(d$diagnostic_residuals(y, "pearson"), pearson)
near(d$diagnostic_residuals(y, "deviance"), deviance)
near(residuals(fit, "response")[used], rr)
near(residuals(fit, "pearson")[used], pearson)
near(residuals(fit, "deviance")[used], deviance)
stopifnot(identical(is.na(fit$family$rd(fitted(fit))), !used))

if (requireNamespace("gratia", quietly = TRUE)) {
  # Run these checks when gratia supports the native family diagnostic protocol.
  from_family <- get0("extend_family_distribution", envir = asNamespace("gratia"))
  if (is.function(from_family) &&
      any(grepl("gratia_diagnostics", deparse(body(from_family)), fixed = TRUE))) {
    pit <- gratia::quantile_residuals(fit, type = "pit", seed = 12)
    qr <- gratia::quantile_residuals(fit, type = "quantile", seed = 12)
    stopifnot(identical(is.na(pit), !used), identical(is.na(qr), !used),
      all(pit[used] > d$cdf_left(y)), all(pit[used] < d$cdf(y)))
    near(qr[used], qnorm(pit[used]))
    if ("dharma_residuals" %in% getNamespaceExports("gratia")) {
      dharma <- gratia::dharma_residuals(fit, n = 20, seed = 12)
      stopifnot(identical(is.na(dharma), !used),
        all(dharma[used] >= 0 & dharma[used] <= 1))
    }

    appraisal <- gratia::appraise(fit, n_simulate = 4, n_uniform = 4, seed = 12)
    qq <- gratia::qq_plot(fit, type = "pearson", method = "simulate", n_simulate = 4, seed = 12)
    worm <- gratia::worm_plot(fit, type = "response", method = "simulate", n_simulate = 4, seed = 12)
    ppc <- gratia::posterior_predictive_plot(fit, n = 6, seed = 12)
    stopifnot(inherits(appraisal, "patchwork"), inherits(qq, "ggplot"),
      inherits(worm, "ggplot"), inherits(ppc, "ggplot"))
    output <- tempfile(fileext = ".pdf")
    grDevices::pdf(output)
    for (plot in list(appraisal, qq, worm, ppc)) print(plot)
    invisible(grDevices::dev.off())
    stopifnot(file.size(output) > 0)
    unlink(output)
  }
}
