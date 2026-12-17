fam <- zipoisson()

# A smooth count intensity and a linear zero probability separate the
# effects of missing response and predictor rows. Fractional weights
# scale the likelihood and residuals. The row with weight zero stays
# in the model frame but contributes nothing to the weighted totals.
set.seed(602174L)
n <- 340L
dat <- data.frame(
  x = runif(n),
  z = runif(n),
  w = rep(c(0.5, 1, 1.5), length.out = n)
)
lambda <- exp(1.12 + 0.5 * sin(2 * pi * dat$x))
p <- plogis(-0.65 + 1.2 * dat$z)
dat$y <- ifelse(runif(n) < p, 0, rpois(n, lambda))
dat$y[2L] <- dat$x[7L] <- NA_real_
dat$w[5L] <- 0
used <- complete.cases(dat)
fit <- mgcv::gam(
  list(y ~ s(x, k = 7), ~z),
  data = dat,
  family = fam,
  weights = w,
  method = "REML",
  na.action = na.exclude
)
y <- fit$y
mu <- fit$fitted.values
lambda <- mu[, 1L]
p <- mu[, 2L]
w <- fit$prior.weights
d <- fit$family$gratia_diagnostics(mu, w, 1, y, fit$linear.predictors)
true_mean <- (1 - p) * lambda
variance <- (1 - p) * lambda * (1 + p * lambda)
ell <- ifelse(
  y == 0,
  log(p + (1 - p) * exp(-lambda)),
  log1p(-p) + dpois(y, lambda, log = TRUE)
)
rr <- y - true_mean
pearson <- sqrt(w) * rr / sqrt(variance)
deviance <- sign(rr) * sqrt(2 * w * (dpois(y, y, log = TRUE) - ell))
expect_equal(d$mean, true_mean, tolerance = 1e-10, check.attributes = FALSE)
expect_equal(d$variance, variance, tolerance = 1e-10, check.attributes = FALSE)
expect_equal(d$log_lik(y), w * ell, tolerance = 1e-10, check.attributes = FALSE)
expect_equal(
  d$diagnostic_residuals(y, "response"),
  rr,
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  d$diagnostic_residuals(y, "pearson"),
  pearson,
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  d$diagnostic_residuals(y, "deviance"),
  deviance,
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  residuals(fit, "response")[used],
  rr,
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  residuals(fit, "pearson")[used],
  pearson,
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  residuals(fit, "deviance")[used],
  deviance,
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_identical(is.na(fit$family$rd(fitted(fit))), !used)

if (requireNamespace("gratia", quietly = TRUE)) {
  # Run these checks when gratia supports the native family diagnostic protocol.
  from_family <- get0(
    "extend_family_distribution",
    envir = asNamespace("gratia")
  )
  if (
    is.function(from_family) &&
      any(grepl("gratia_diagnostics", deparse(body(from_family)), fixed = TRUE))
  ) {
    pit <- gratia::quantile_residuals(fit, type = "pit", seed = 12)
    qr <- gratia::quantile_residuals(fit, type = "quantile", seed = 12)
    expect_identical(is.na(pit), !used)
    expect_identical(is.na(qr), !used)
    expect_true(all(pit[used] > d$cdf_left(y)))
    expect_true(all(pit[used] < d$cdf(y)))
    expect_equal(
      qr[used],
      qnorm(pit[used]),
      tolerance = 1e-10,
      check.attributes = FALSE
    )
    if ("dharma_residuals" %in% getNamespaceExports("gratia")) {
      dharma <- gratia::dharma_residuals(fit, n = 20, seed = 12)
      expect_identical(is.na(dharma), !used)
      expect_true(all(dharma[used] >= 0 & dharma[used] <= 1))
    }

    appraisal <- gratia::appraise(fit, n_simulate = 4, n_uniform = 4, seed = 12)
    qq <- gratia::qq_plot(
      fit,
      type = "pearson",
      method = "simulate",
      n_simulate = 4,
      seed = 12
    )
    worm <- gratia::worm_plot(
      fit,
      type = "response",
      method = "simulate",
      n_simulate = 4,
      seed = 12
    )
    ppc <- gratia::posterior_predictive_plot(fit, n = 6, seed = 12)
    expect_inherits(appraisal, "patchwork")
    expect_inherits(qq, "ggplot")
    expect_inherits(worm, "ggplot")
    expect_inherits(ppc, "ggplot")
    draw_plots <- function(plots) {
      output <- tempfile(fileext = ".pdf")
      on.exit(unlink(output))
      grDevices::pdf(output)
      tryCatch(
        {
          for (plot in plots) {
            print(plot)
          }
        },
        finally = grDevices::dev.off()
      )
      file.size(output)
    }
    expect_true(draw_plots(list(appraisal, qq, worm, ppc)) > 0)
  }
}
