library("inlaws")

near <- function(x, y, tolerance = 1e-8) {
  stopifnot(isTRUE(all.equal(x, y, tolerance = tolerance, check.attributes = FALSE)))
}

family <- multinomial(2)
y <- rbind(c(0, 2, 3), c(4, 0, 5), c(0, 1, 0))
colnames(y) <- c("a", "b", "c")
total <- rowSums(y)
eta <- rbind(c(.2, -.4), c(-1, 1.5), c(.7, -.1))
p <- exp(cbind(0, eta))
p <- p / rowSums(p)
wt <- c(.5, 2, 0)
d <- family$gratia_diagnostics(eta, wt, 1, y, eta)
near(d$mean, total * p)
near(d$variance, total * p * (1 - p))
stopifnot(!d$independent, d$joint_available, is.null(d$qf),
          identical(colnames(d$mean), colnames(y)))
for (lower in c(TRUE, FALSE)) {
  for (log_p in c(TRUE, FALSE)) {
    near(d$cdf(y, log_p, lower),
         pbinom(y, total, p, log.p = log_p, lower.tail = lower))
    near(d$cdf_left(y, log_p, lower),
         pbinom(y - 1, total, p, log.p = log_p, lower.tail = lower))
    near(d$cdf_left(y + .5, log_p, lower), d$cdf(y, log_p, lower))
  }
}
centered <- y - total * p
near(d$diagnostic_residuals(y, "response"), centered)
near(d$diagnostic_residuals(y, "pearson"),
     sqrt(wt) * centered / sqrt(total * p * (1 - p)))
l_fit <- dbinom(y, total, p, log = TRUE)
l_sat <- dbinom(y, total, y / total, log = TRUE)
near(d$diagnostic_residuals(y, "deviance"),
     sqrt(wt) * sign(centered) * sqrt(pmax(0, 2 * (l_sat - l_fit))))
stopifnot(identical(rowSums(d$rd()), total))

# A near-certain category retains its binomial tails, even when its response
# probability rounds to one. A single row remains a count matrix.
rare <- multinomial()$gratia_diagnostics(matrix(40), 1, 1, cbind(0, 3e9), NULL)
reference <- pbinom(0, 3e9, plogis(-40), lower.tail = FALSE, log.p = TRUE)
near(rare$cdf_left(cbind(0, 3e9), log_p = TRUE), matrix(c(-Inf, reference), 1))
stopifnot(rare$variance[1L, 2L] > 0,
          identical(dim(rare$rd()), c(1L, 2L)), sum(rare$rd()) == 3e9)

# Joint covariance and marginal PIT calibration under the generating model.
set.seed(746)
n <- 6000L
yy <- cbind(rep(3, n), 3, 6)
e <- cbind(rep(.2, n), -.4)
d <- family$gratia_diagnostics(e, 1, 1, yy, NULL)
draw <- d$rd()
stopifnot(all(rowSums(draw) == 12), all(draw >= 0), all(draw == floor(draw)))
near(colMeans(draw), as.numeric(d$mean[1L, ]), .03)
near(cov(draw), 12 * (diag(p[1L, ]) - tcrossprod(p[1L, ])), .06)
pit <- matrix(runif(length(draw), d$cdf_left(draw), d$cdf(draw)), n)
stopifnot(max(abs(apply(pit, 2L, sort) - ppoints(n))) < .025)

# Native gratia integration uses the count margins and jointly simulated
# reference draws. Render both the default and quantile appraisals.
if (requireNamespace("gratia", quietly = TRUE) &&
    exists("extend_family_distribution", asNamespace("gratia"), inherits = FALSE)) {
  set.seed(846)
  dat <- data.frame(x = runif(140L))
  e <- with(dat, cbind(sin(2 * pi * x), 2 * x - 1))
  y <- cbind(sample(1:5, nrow(dat), replace = TRUE), 1, 3)
  dat$y <- family$gratia_diagnostics(e, 1, 1, y, e)$rd()
  dat$x[5L] <- NA_real_
  dat$y[11L, 3L] <- NA_real_
  keep <- complete.cases(dat)
  fit <- mgcv::gam(list(y ~ s(x, k = 6), ~x), family = family,
                   data = dat, method = "REML", na.action = na.exclude)
  d <- fit$family$gratia_diagnostics(fitted(fit), fit$prior.weights, 1,
    fit$y, fit$linear.predictors)
  pit <- gratia::quantile_residuals(fit, type = "pit", seed = 631)
  qr <- gratia::quantile_residuals(fit, type = "quantile", seed = 631)
  stopifnot(identical(dim(pit), dim(dat$y)), all(is.na(pit[!keep, ])),
            all(pit[keep, ] > d$cdf_left(fit$y)), all(pit[keep, ] < d$cdf(fit$y)))
  near(qr[keep, ], qnorm(pit[keep, ]))

  default <- suppressMessages(gratia::appraise(fit, n_simulate = 5, seed = 631))
  quantile <- gratia::appraise(fit, type = "quantile", n_simulate = 5, seed = 631)
  stopifnot(inherits(default, "patchwork"), inherits(quantile, "patchwork"))
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  print(default)
  print(quantile)
  grDevices::dev.off()
  stopifnot(file.size(file) > 0L)
  unlink(file)
}
