library("inlaws")

near <- function(x, y, tol = 1e-6) {
  stopifnot(isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = tol)))
}

# brms parameterization, using plain probabilities on moderate inputs.
ordinal_prob <- function(eta, link, ratio, discrimination = FALSE) {
  F <- switch(link, logit = plogis, probit = pnorm,
    cloglog = function(z) 1 - exp(-exp(z)),
    loglog = function(z) exp(-exp(-z)), cauchit = pcauchy)
  if (discrimination) {
    disc <- exp(eta[, ncol(eta)])
    eta <- eta[, -ncol(eta), drop = FALSE]
  } else disc <- 1
  tau <- cbind(-1, eta[, -1L, drop = FALSE])
  z <- disc * (eta[, 1L] - tau)
  advance <- if (ratio == "continuation") F(z) else 1 - F(-z)
  survival <- cbind(1, t(matrix(apply(advance, 1L, cumprod), ncol(advance), nrow(eta))))
  survival * cbind(1 - advance, 1)
}

constructor <- list(continuation = continuation_ratio, stopping = stopping_ratio)
links <- c("logit", "probit", "cloglog", "loglog", "cauchit")
eta <- cbind(seq(-1.5, .9, length.out = 12), .3, -.2,
             seq(-.2, .2, length.out = 12))
y <- rep(1:4, 3)
wt <- c(0, seq(.5, 1.5, length.out = 11))
ij <- cbind(seq_along(y), y)
direct <- function(family, eta, deriv = 0L) {
  family$ll(y, NULL, NULL, wt, family, eta = eta, deriv = deriv, ncv = TRUE)
}
derivatives <- getFromNamespace(".ordinal_ratio_derivatives", "inlaws")

for (link in links) {
  prob <- list()
  for (ratio in names(constructor)) {
    fam <- constructor[[ratio]](4, link, discrimination = TRUE)
    ref <- ordinal_prob(eta, link, ratio, discrimination = TRUE)
    p <- fam$probabilities(eta)
    prob[[ratio]] <- p
    near(p, ref, 2e-13)
    near(rowSums(p), rep(1, nrow(eta)), 2e-14)
    near(direct(fam, eta)$l, sum(wt * log(ref[ij])), 2e-13)
    z <- derivatives(y, eta, wt, fam, 4L)
    lp <- function(x) wt * log(ordinal_prob(x, link, ratio, TRUE)[ij])
    for (j in seq_len(ncol(eta))) {
      hi <- lo <- eta
      h <- 1e-5
      hi[, j] <- hi[, j] + h
      lo[, j] <- lo[, j] - h
      near(z$l1[, j], (lp(hi) - lp(lo)) / (2 * h), 3e-8)
      a <- direct(fam, hi, 3L)
      b <- direct(fam, lo, 3L)
      for (k in seq_len(ncol(eta))) {
        near(z$l2[, fam$tri$i2[j, k]], (a$l1[, k] - b$l1[, k]) / (2 * h), 3e-8)
        for (m in k:ncol(eta)) {
          num <- (a$l2[, fam$tri$i2[k, m]] - b$l2[, fam$tri$i2[k, m]]) / (2 * h)
          near(z$l3[, fam$tri$i3[j, k, m]], num, 3e-8)
          for (r in m:ncol(eta)) {
            col <- fam$tri$i3[k, m, r]
            num <- (a$l3[, col] - b$l3[, col]) / (2 * h)
            near(z$l4[, fam$tri$i4[j, k, m, r]], num, 5e-8)
          }
        }
      }
    }
    larger <- eta
    larger[, 1L] <- larger[, 1L] + .5
    for (k in 1:3) {
      stopifnot(all(fam$cdf(k, larger) < fam$cdf(k, eta)))
      near(fam$cdf(k, eta), rowSums(ref[, seq_len(k), drop = FALSE]))
      near(fam$cdf(k, eta, lower.tail = FALSE), rowSums(ref[, (k + 1):4, drop = FALSE]))
    }
    q <- fam$qf(.65, eta)
    stopifnot(all(fam$cdf(q, eta) >= .65 & fam$cdf(q - 1, eta) < .65))
    near(fam$qf(log(.35), eta, lower.tail = FALSE, log.p = TRUE), q)
    gd <- fam$gratia_diagnostics(eta, wt, 1, y, eta)
    near(gd$cdf(y), fam$cdf(y, eta))
    near(gd$cdf_left(y), fam$cdf(y - 1L, eta))
    near(gd$cdf_left(y + .5), gd$cdf(y))
    near(gd$cdf(y) - gd$cdf_left(y), ref[ij])
    near(gd$mean, ref %*% seq_len(4L))
    near(gd$variance, ref %*% seq_len(4L)^2 - gd$mean^2)
    near(gd$diagnostic_residuals(y, "response"), y - gd$mean)
    near(gd$diagnostic_residuals(y, "pearson"), sqrt(wt) * (y - gd$mean) / sqrt(gd$variance))
    near(gd$diagnostic_residuals(y, "deviance")^2, -2 * wt * log(ref[ij]))
  }
  if (link %in% c("logit", "probit", "cauchit"))
    near(prob$continuation, prob$stopping, 2e-13)
  else
    stopifnot(max(abs(prob$continuation - prob$stopping)) > .15)
}
near(continuation_ratio(4, "cloglog", discrimination = TRUE)$probabilities(eta),
     stopping_ratio(4, "loglog", discrimination = TRUE)$probabilities(eta), 2e-13)

# Extreme tails must retain finite log-category probabilities when the
# probabilities are too small to represent on the ordinary scale.
for (ratio in names(constructor)) {
  f <- constructor[[ratio]](3, "cloglog")
  v <- rbind(c(-100, 0), c(100, 0))
  stopifnot(all(is.finite(f$probabilities(v, log.p = TRUE))))
  near(rowSums(f$probabilities(v)), c(1, 1), 1e-14)
}

set.seed(6094)
f <- continuation_ratio(4, "cloglog", discrimination = TRUE)
sim_eta <- eta[rep(8L, 15000L), , drop = FALSE]
freq <- tabulate(f$rd(sim_eta), nbins = 4L) / nrow(sim_eta)
stopifnot(max(abs(freq - ordinal_prob(eta[8L, , drop = FALSE],
  "cloglog", "continuation", TRUE))) < .012)

# The unpenalized continuation fit is equivalent to a binomial fit on
# the independently expanded risk set, including offsets and prior weights.
set.seed(5204)
n <- 450L
d <- data.frame(x = runif(n, -1, 1), a = runif(n, -.25, .25),
                w = rep(c(0, .7, 1, 1.4), length.out = n))
make_y <- function(prob) {
  u <- runif(nrow(prob))
  1L + rowSums(t(apply(prob, 1L, cumsum))[, -ncol(prob), drop = FALSE] < u)
}
d$y <- make_y(ordinal_prob(cbind(-.55 + .7 * d$x + d$a, -.3, .3),
                          "cloglog", "continuation"))
parametric <- gam(list(y ~ x + offset(a), ~1, ~1), data = d, weights = w,
                  family = continuation_ratio(4, "cloglog"), method = "REML")
risk <- do.call(rbind, lapply(1:3, function(j) {
  at <- d$y >= j
  data.frame(stage = j, advance = d$y[at] > j, x = d$x[at], a = d$a[at], w = d$w[at])
}))
ref <- suppressWarnings(glm(advance ~ factor(stage) + x + offset(a), data = risk,
                            family = binomial("cloglog"), weights = w,
                            control = glm.control(epsilon = 1e-12)))
fit_eta <- parametric$linear.predictors
at <- unlist(lapply(1:3, function(j) which(d$y >= j)))
tau <- cbind(-1, fit_eta[, -1L, drop = FALSE])
near(1 - exp(-exp(fit_eta[at, 1L] - tau[cbind(at, risk$stage)])), fitted(ref), 2e-5)

# Binary models keep one predictor and reproduce the corresponding GLM.
d$binary <- 1L + (d$y > 1L)
fit <- gam(binary ~ x + offset(a), data = d, family = stopping_ratio(2, "probit"))
# The sign of the offset is reversed when modeling the probability of stopping.
ref <- glm(I(binary == 1L) ~ x + offset(-a), data = d, family = binomial("probit"))
near(predict(fit, type = "response")[, 1L], fitted(ref), 2e-5)

# Actual smoothing selection, including weighted and omitted rows, a location
# offset and a varying log-discrimination predictor with no intercept.
set.seed(4795)
d <- data.frame(x = runif(n), z = runif(n, -1, 1), a = runif(n, -.15, .15),
                b = runif(n, -.05, .05), w = runif(n, .8, 1.2))
d$w[8] <- 0
d$y <- make_y(ordinal_prob(cbind(-.6 + .85 * sin(2 * pi * d$x) + d$a,
                                -.3, .35, .3 * d$z + d$b),
                          "cloglog", "stopping", TRUE))
d$x[2] <- NA_real_
d$b[13] <- NA_real_
forms <- list(y ~ s(x, k = 6) + offset(a), ~1, ~1, ~0 + z + offset(b))
used <- complete.cases(d)
for (method in c("REML", "NCV", "QNCV")) {
  fit <- gam(forms, family = stopping_ratio(4, "cloglog", discrimination = TRUE),
             data = d, weights = w, method = method, na.action = na.exclude)
  stopifnot(identical(fit$method, method), length(fit$sp) == 1L, fit$sp > 0,
            is.finite(fit$sp), is.finite(fit$gcv.ubre), all(is.finite(coef(fit))),
            all(is.finite(vcov(fit))),
            identical(fit$outer.info$conv, "full convergence"))
  eta_fit <- fit$linear.predictors
  p <- ordinal_prob(eta_fit, "cloglog", "stopping", TRUE)
  rows <- cbind(seq_len(nrow(p)), d$y[used])
  near(logLik(fit), sum(d$w[used] * log(p[rows])))
  near(predict(fit, d[used, ], type = "response"), p)
  near(predict(fit, d[used, ], type = "link"), eta_fit)
  if (method == "REML") reml <- fit
  if (method != "REML") {
    stopifnot(identical(fit$family$qapprox, method == "QNCV"))
    held <- attr(fit$gcv.ubre, "eta.cv")
    stopifnot(identical(dim(held), dim(eta_fit)))
    score <- function(step) {
      prediction <- ordinal_prob(eta_fit + step * (held - eta_fit), "cloglog", "stopping", TRUE)
      -sum(d$w[used] * log(prediction[rows]))
    }
    expected <- if (method == "NCV") score(1) else {
      h <- .01
      s <- vapply((-2:2) * h, score, numeric(1L))
      s[3L] + sum(s * c(1, -8, 0, 8, -1)) / (12 * h) +
        sum(s * c(-1, 16, -30, 16, -1)) / (24 * h^2)
    }
    near(fit$gcv.ubre, expected, 5e-7)
  }
}

# Delta-method probability errors propagate the full coefficient covariance,
# including covariance between the smooth, thresholds and discrimination.
nd <- d[which(used)[1:3], ]
X <- predict(reml, nd, type = "lpmatrix")
jp <- attr(X, "lpi")
eta_nd <- predict(reml, nd, type = "link")
coef_prob <- function(beta) {
  shift <- beta - coef(reml)
  adjustment <- vapply(jp, function(j) drop(X[, j, drop = FALSE] %*% shift[j]),
                        numeric(nrow(nd)))
  ordinal_prob(eta_nd + adjustment, "cloglog", "stopping", TRUE)
}
gradient <- vapply(seq_along(coef(reml)), function(j) {
  high <- low <- coef(reml)
  high[j] <- high[j] + 1e-5
  low[j] <- low[j] - 1e-5
  as.numeric((coef_prob(high) - coef_prob(low)) / 2e-5)
}, numeric(4 * nrow(nd)))
pr <- predict(reml, nd, type = "response", se.fit = TRUE)
near(pr$fit, coef_prob(coef(reml)))
near(pr$se.fit, sqrt(rowSums((gradient %*% vcov(reml)) * gradient)), 1e-8)

# Select both location and discrimination smoothness in the same fit.
set.seed(8131)
ds <- data.frame(x = runif(700L), z = runif(700L), a = runif(700L, -.05, .05))
ds$y <- make_y(ordinal_prob(cbind(-.75 + .6 * sin(2 * pi * ds$x) + ds$a,
                                -.3, .5 * sin(2 * pi * ds$z)),
                          "probit", "continuation", TRUE))
smooths <- list(y ~ s(x, k = 6) + offset(a), ~1, ~0 + s(z, k = 5))
for (method in c("REML", "NCV", "QNCV")) {
  fit <- gam(smooths, data = ds, method = method,
             family = continuation_ratio(3, "probit", discrimination = TRUE))
  stopifnot(identical(fit$method, method), length(fit$sp) == 2L,
            all(is.finite(fit$sp) & fit$sp > 0),
            identical(fit$outer.info$conv, "full convergence"))
}

reject <- function(expr, message) {
  diagnostic <- tryCatch(expr, error = conditionMessage)
  stopifnot(is.character(diagnostic), grepl(message, diagnostic, fixed = TRUE))
}
reject(gam(list(y ~ 0 + x, ~1), data = ds, family = continuation_ratio(3)),
       "location formula must have an intercept")
reject(gam(list(y ~ x, ~z), data = ds, family = continuation_ratio(3)),
       "threshold formula must be ~ 1")
reject(gam(list(y ~ x, ~1, ~z), data = ds, family = continuation_ratio(3, discrimination = TRUE)),
       "log discrimination formula must exclude a constant")

if (requireNamespace("gratia", quietly = TRUE)) {
  # Earlier gratia versions did not consume native distribution factories.
  ns <- asNamespace("gratia")
  has_factory <- any(vapply(ls(ns, all.names = TRUE), function(name) {
    object <- get(name, ns)
    is.function(object) && any(grepl("gratia_diagnostics", deparse(body(object)), fixed = TRUE))
  }, logical(1)))
  if (has_factory) {
    gd <- reml$family$gratia_diagnostics(fitted(reml), reml$prior.weights, 1,
                                       reml$y, reml$linear.predictors)
    pit <- gratia::quantile_residuals(reml, type = "pit", seed = 11)
    quantile <- gratia::quantile_residuals(reml, type = "quantile", seed = 11)
    stopifnot(identical(is.na(pit), !used), all(is.finite(quantile[used])),
              all(pit[used] > gd$cdf_left(reml$y)), all(pit[used] < gd$cdf(reml$y)))
    near(pnorm(quantile[used]), pit[used])
    if ("dharma_residuals" %in% getNamespaceExports("gratia")) {
      dharma <- gratia::dharma_residuals(reml, n = 16L, seed = 11)
      stopifnot(identical(is.na(dharma), !used), all(dharma[used] >= 0 & dharma[used] <= 1))
    }
    plt <- gratia::appraise(reml, type = "quantile", ppcheck = TRUE, n_ppc = 3L, seed = 11)
    stopifnot(inherits(plt, "patchwork"))
    # With varying discrimination, ncol(category probabilities) equals the
    # number of predictors. Predictive draws must still use the predictors.
    ppc <- gratia::posterior_predictive_plot(reml, n = 12L, seed = 21L)
    draws <- ppc$data$.response[ppc$data$.draw > 0L]
    freq <- tabulate(draws, nbins = 4L) / length(draws)
    expected <- colMeans(reml$family$probabilities(reml$linear.predictors))
    stopifnot(max(abs(freq - expected)) < .04)
  }
}
