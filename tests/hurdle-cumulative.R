library("inlaws")

near <- function(actual, expected, tolerance = 1e-7) {
  stopifnot(isTRUE(all.equal(as.numeric(actual), as.numeric(expected),
                            tolerance = tolerance)))
}
fails <- function(expr) stopifnot(inherits(tryCatch(expr, error = identity), "error"))

# Independent brms likelihood at unit discrimination, with one free
# intercept for each log gap after the anchored first conditional threshold.
inverse <- list(logit = plogis, probit = pnorm,
  cloglog = function(x) -expm1(-exp(x)), loglog = function(x) exp(-exp(-x)),
  cauchit = pcauchy)
category_probabilities <- function(eta, link = "logit", gaps = NULL) {
  if (is.null(gaps)) gaps <- exp(eta[, -(1:2), drop = FALSE])
  cdf <- matrix(1, nrow(eta), ncol(gaps) + 3L)
  cdf[, 1L] <- 0
  threshold <- rep(-1, nrow(eta))
  for (j in seq_len(ncol(gaps) + 1L)) {
    cdf[, j + 1L] <- inverse[[link]](threshold - eta[, 1L])
    if (j <= ncol(gaps)) threshold <- threshold + gaps[, j]
  }
  conditional <- cdf[, -1L, drop = FALSE] - cdf[, -ncol(cdf), drop = FALSE]
  cbind(plogis(eta[, 2L]), plogis(-eta[, 2L]) * conditional)
}
case_loglik <- function(y, eta, w, link = "logit") {
  w * log(category_probabilities(eta, link)[cbind(seq_along(y), y + 1L)])
}
derivatives <- getFromNamespace(".hurdle_cumulative_derivatives", "inlaws")
tri <- mgcv::trind.generator(4L)
packed <- function(result, term) {
  order <- length(term)
  if (order == 0L) return(result$l0)
  column <- if (order == 1L) term else
    do.call("[", c(list(tri[[paste0("i", order)]]), as.list(term)))
  result[[paste0("l", order)]][, column]
}

y <- c(0:4, 0L, 3L, 1L)
eta <- cbind(seq(-1.2, 1.4, length.out = length(y)),
             seq(.9, -.8, length.out = length(y)), log(.92), log(1.15))
w <- c(.5, 1.2, .9, 1.5, .75, 2, 0, 0)
step <- 2e-5
terms <- lapply(1:4, function(order) {
  indices <- as.matrix(expand.grid(rep(list(1:4), order)))
  indices[apply(indices, 1L, function(row) all(diff(row) >= 0)), , drop = FALSE]
})
for (link in names(inverse)) {
  family <- hurdle_cumulative(R = 5L, link = link)
  result <- derivatives(y, eta, w, family, order = 4L)
  near(result$l0, case_loglik(y, eta, w, link))
  for (j in seq_len(ncol(eta))) {
    hi <- lo <- eta
    hi[, j] <- hi[, j] + step
    lo[, j] <- lo[, j] - step
    upper <- derivatives(y, hi, w, family, order = 3L)
    lower <- derivatives(y, lo, w, family, order = 3L)
    for (order in 1:4) {
      for (k in which(terms[[order]][, 1L] == j)) {
        term <- terms[[order]][k, ]
        actual <- packed(result, term)
        if (order == 1L) {
          difference <- (case_loglik(y, hi, w, link) - case_loglik(y, lo, w, link)) /
            (2 * step)
        } else {
          difference <- (packed(upper, term[-1L]) - packed(lower, term[-1L])) /
            (2 * step)
        }
        near(actual, difference, 3e-5)
        stopifnot(all(actual[w == 0] == 0))
        if (!2L %in% term) stopifnot(all(actual[y == 0] == 0))
        if (2L %in% term && any(term != 2L)) stopifnot(all(actual == 0))
      }
    }
  }
}

set.seed(1897)
n <- 360L
d <- data.frame(x = runif(n), z = runif(n), os = runif(n, -.3, .3),
                oh = runif(n, -.25, .25), w = sample(0:3, n, TRUE, c(.02, .64, .26, .08)))
severity <- with(d, -.15 + 1.35 * sin(2 * pi * x) + os)
hurdle <- with(d, -.4 + 1.45 * cos(2 * pi * z) + oh)
d$y <- as.integer(cut(severity + rlogis(n), c(-Inf, -1, -.1, 1, Inf)))
d$y[runif(n) < plogis(hurdle)] <- 0L
forms <- list(y ~ s(x, k = 6) + offset(os), ~ s(z, k = 6) + offset(oh))
rows <- seq_len(n)
ends <- seq(2L, n, by = 2L)
held_rows <- as.vector(matrix(rows, 2L)[2:1, ])
nei <- list(a = rows, ma = ends, d = held_rows, md = ends, jackknife = FALSE)
gamma <- 1.1
fit_model <- function(method, sp = NULL) {
  gam(forms, data = d, weights = w, family = hurdle_cumulative(R = 5L), method = method,
      sp = sp, gamma = gamma, nei = if (method == "REML") NULL else nei)
}

methods <- c("REML", "NCV", "QNCV")
fits <- setNames(lapply(methods, function(method) {
  fit <- fit_model(method)
  stopifnot(identical(fit$method, method), length(fit$sp) == 2L,
            all(is.finite(fit$sp) & fit$sp > 0), all(is.finite(fit$Vp)),
            is.finite(fit$gcv.ubre), identical(fit$outer.info$conv, "full convergence"))
  fixed <- fit_model(method, sp = rep(1e4, 2L))
  stopifnot(as.numeric(fit$gcv.ubre) < as.numeric(fixed$gcv.ubre) - .01)
  eta_fit <- predict(fit, type = "link")
  stopifnot(identical(dim(eta_fit), c(n, 4L)))
  near(fitted(fit), category_probabilities(eta_fit))
  near(predict(fit, type = "response"), fitted(fit))
  near(predict(fit, newdata = d, type = "response"), fitted(fit))
  near(rowSums(fitted(fit)), rep(1, n), 1e-12)
  near(logLik(fit), sum(case_loglik(d$y, eta_fit, d$w)))

  if (method != "REML") {
    stopifnot(identical(fit$family$qapprox, method == "QNCV"))
    eta_all <- eta_fit[held_rows, , drop = FALSE]
    eta_held <- attr(fit$gcv.ubre, "eta.cv")
    stopifnot(identical(dim(eta_held), dim(eta_all)), all(is.finite(eta_held)))
    score <- function(t) {
      e <- eta_all + t * (eta_held - eta_all)
      -sum(case_loglik(d$y[held_rows], e, d$w[held_rows]))
    }
    if (method == "NCV") {
      expected <- (1 - gamma) * score(0) + gamma * score(1)
    } else {
      h <- .03
      first <- (score(-2 * h) - 8 * score(-h) + 8 * score(h) - score(2 * h)) / (12 * h)
      second <- (-score(-2 * h) + 16 * score(-h) - 30 * score(0) + 16 * score(h) -
        score(2 * h)) / (12 * h^2)
      expected <- score(0) + gamma * (first + second / 2)
    }
    near(fit$gcv.ubre, expected, 1e-8)
  }
  fit
}), methods)
fit <- fits[["REML"]]
prob <- fitted(fit)
prediction <- predict(fit, newdata = d[1:4, ], type = "response", se.fit = TRUE)
one <- predict(fit, newdata = d[1, ], type = "response", se.fit = TRUE)
stopifnot(identical(dim(one$fit), c(1L, 5L)), identical(dim(one$se.fit), c(1L, 5L)),
          all(is.finite(prediction$se.fit) & prediction$se.fit >= 0))
near(one$fit, prob[1L, ])
near(one$se.fit, prediction$se.fit[1L, ])
near(prediction$fit, prob[1:4, ])

# Fixed increments and the minimum category count exercise the two-predictor path.
fixed <- gam(forms, data = d, weights = w, family = hurdle_cumulative(theta = c(.9, 1.1)),
             method = "REML")
e <- predict(fixed, type = "link")
stopifnot(identical(dim(e), c(n, 2L)))
near(fitted(fixed), category_probabilities(e, gaps = cbind(rep(.9, n), 1.1)))
linear <- list(y ~ x + offset(os), ~ z + offset(oh))
binary <- transform(d, y = pmin(y, 2L))
three <- gam(linear, data = binary, weights = w, family = hurdle_cumulative(R = 3L),
             method = "REML")
hu <- glm(I(y == 0L) ~ z + offset(oh), data = binary, weights = w, family = binomial())
low <- glm(I(y == 1L) ~ x + offset(-1 - os), data = binary, subset = y > 0L,
           weights = w, family = binomial())
near(fitted(three)[, 1L], fitted(hu), 1e-6)
near(fitted(three)[, 2L], (1 - fitted(hu)) * predict(low, newdata = binary, type = "response"),
     1e-6)

# Weights, omitted rows, and fitted probabilities stay aligned.
changed <- d
changed$x[3L] <- NA_real_
changed$y[4L] <- NA_integer_
keep <- complete.cases(changed)
weighted <- gam(linear, data = changed, weights = w, na.action = na.exclude,
                family = hurdle_cumulative(R = 5L), method = "REML")
expanded <- changed[rep(which(keep), changed$w[keep]), ]
replicated <- gam(linear, data = expanded, family = hurdle_cumulative(R = 5L), method = "REML")
near(coef(weighted), coef(replicated), 2e-6)
near(logLik(weighted), logLik(replicated))
stopifnot(identical(is.na(residuals(weighted, type = "response")), !keep))
stopifnot(identical(is.na(fitted(weighted)[, 1L]), !keep))
near(fitted(weighted)[keep, , drop = FALSE],
     predict(replicated, newdata = changed[keep, ], type = "response"))
fails(gam(linear, data = transform(d, y = y + .2), family = hurdle_cumulative(R = 5L)))
fails(gam(linear, data = transform(d, y = ordered(y)), family = hurdle_cumulative(R = 5L)))
fails(hurdle_cumulative(R = 2L))
fails(hurdle_cumulative(R = 5L, theta = c(.9, 0)))

# Check the CDF jump at zero and all positive grades, including left limits
# between grades. Moments and residuals use the complete category distribution.
f <- fit$family
dist <- f$gratia_diagnostics(prob, d$w, 1, d$y, predict(fit, type = "link"))
mean <- drop(prob %*% (0:4))
variance <- rowSums(prob * (outer(mean, 0:4, "-"))^2)
near(dist$mean, mean)
near(dist$variance, variance)
stopifnot(all(dist$cdf_left(0) == 0), all(dist$cdf_left(0, log_p = TRUE) == -Inf))
near(dist$cdf(0), prob[, 1L])
near(dist$cdf_left(.5), prob[, 1L])
near(dist$cdf_left(d$y), f$cdf(d$y - 1L, prob))
near(dist$cdf(d$y) - dist$cdf_left(d$y), prob[cbind(rows, d$y + 1L)])
near(exp(dist$cdf_left(d$y, log_p = TRUE, lower_tail = FALSE)), 1 - dist$cdf_left(d$y))
near(residuals(fit, type = "response"), d$y - mean)
near(residuals(fit, type = "pearson"), sqrt(d$w) * (d$y - mean) / sqrt(variance))
near(dist$diagnostic_residuals(d$y, "pearson"), residuals(fit, type = "pearson"))
near(sum(residuals(fit, type = "deviance")^2), deviance(fit))
near(dist$log_lik(d$y), case_loglik(d$y, predict(fit, type = "link"), d$w))

p <- seq(.01, .99, length.out = n)
q <- f$qf(p, prob)
stopifnot(all(dist$cdf_left(q) < p & p <= dist$cdf(q)),
          all(f$qf(0, prob) == 0L), all(f$qf(1, prob) == 4L))
near(f$qf(log1p(-p), prob, lower.tail = FALSE, log.p = TRUE), q)
set.seed(865)
draw <- f$rd(prob[rep(1L, 16000L), , drop = FALSE])
stopifnot(length(draw) == 16000L, all(draw %in% 0:4),
          max(abs(tabulate(draw + 1L, 5L) / length(draw) - prob[1L, ])) < .02)

if (requireNamespace("gratia", quietly = TRUE) &&
    exists("extend_family_distribution", envir = asNamespace("gratia"), inherits = FALSE)) {
  fitted_weighted <- fitted(weighted)[keep, , drop = FALSE]
  pit <- gratia::quantile_residuals(weighted, type = "pit", seed = 31)
  quantile <- gratia::quantile_residuals(weighted, type = "quantile", seed = 31)
  stopifnot(identical(is.na(pit), !keep), identical(is.na(quantile), !keep))
  near(quantile[keep], qnorm(pit[keep]))
  observed <- changed$y[keep]
  lower <- weighted$family$cdf(observed - 1L, fitted_weighted)
  upper <- weighted$family$cdf(observed, fitted_weighted)
  stopifnot(all(pit[keep] > lower & pit[keep] < upper),
            all(pit[keep][observed == 0L] < fitted_weighted[observed == 0L, 1L]))

  appraisals <- list(
    gratia::appraise(fit, type = "quantile", ppcheck = TRUE, n_ppc = 15L, seed = 31),
    gratia::appraise(fits[["NCV"]], type = "pearson", method = "simulate",
                    n_simulate = 4L, seed = 31))
  # The posterior predictive path supplies one natural parameter per linear
  # predictor in gratia 0.12.1. Its draws must still cover the full category law.
  check_ppc <- function(ppc, model) {
    simulated <- ppc$data$.response[ppc$data$.draw > 0L]
    stopifnot(length(simulated) == 15L * n, all(simulated %in% 0:4))
    frequencies <- tabulate(simulated + 1L, 5L) / length(simulated)
    stopifnot(max(abs(frequencies - colMeans(fitted(model)))) < .05)
  }
  check_ppc(appraisals[[1L]][[3L]], fit)
  check_ppc(gratia::posterior_predictive_plot(fixed, n = 15L, seed = 31), fixed)
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  tryCatch({
    for (plot in appraisals) {
      stopifnot(inherits(plot, "patchwork"))
      print(plot)
    }
  }, finally = invisible(grDevices::dev.off()))
  stopifnot(file.size(path) > 1000)
  unlink(path)
  if ("dharma_residuals" %in% getNamespaceExports("gratia")) {
    dharma <- gratia::dharma_residuals(weighted, n = 25L, seed = 12)
    stopifnot(identical(is.na(dharma), !keep), all(dharma[keep] >= 0 & dharma[keep] <= 1))
  }
}
