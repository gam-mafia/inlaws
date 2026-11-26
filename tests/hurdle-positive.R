library("inlaws")

near <- function(actual, expected, tol = 1e-6) {
  stopifnot(isTRUE(all.equal(as.numeric(actual), as.numeric(expected),
                            tolerance = tol)))
}

cases <- list(
  phi = list(family = hurdle_gamma, positive = cgammals,
             density = function(y, mu, phi)
               dgamma(y, shape = 1 / phi, scale = mu * phi, log = TRUE),
             cdf = function(q, mu, phi)
               pgamma(q, shape = 1 / phi, scale = mu * phi),
             draw = function(n, mu, phi)
               rgamma(n, shape = 1 / phi, scale = mu * phi),
             variance = function(mu, phi) mu^2 * phi),
  sigma = list(family = hurdle_lognormal, positive = clognormalls,
               density = function(y, mu, sigma)
                 dlnorm(y, log(mu) - sigma^2 / 2, sigma, log = TRUE),
               cdf = function(q, mu, sigma)
                 plnorm(q, log(mu) - sigma^2 / 2, sigma),
               draw = function(n, mu, sigma)
                 rlnorm(n, log(mu) - sigma^2 / 2, sigma),
               variance = function(mu, sigma) mu^2 * expm1(sigma^2))
)

evaluate <- getFromNamespace(".hurdle_positive_derivatives", "inlaws")
tri <- mgcv::trind.generator(3)
packed <- function(result, term) {
  k <- length(term)
  if (k == 0L) return(result$l0)
  column <- if (k == 1L) term else
    do.call("[", c(list(tri[[paste0("i", k)]]), as.list(term)))
  result[[paste0("l", k)]][, column]
}

check_derivatives <- function(case, distribution) {
  y <- c(0, .6, 1.7, 0, .8)
  w <- c(1.6, .75, 2, 0, 0)
  eta <- cbind(c(0, -.1, .6, -Inf, -Inf), c(-1, -.7, -.5, -Inf, -Inf),
               c(.4, -.6, .1, -Inf, -Inf))
  if (distribution == "gamma") eta[2L, 2L] <- -3.1
  result <- evaluate(y, eta, w, distribution, order = 4L)
  active <- w > 0
  positive <- active & y > 0
  expected <- numeric(length(y))
  expected[active] <- dbinom(y[active] == 0, 1, plogis(eta[active, 3L]),
                              log = TRUE)
  expected[positive] <- expected[positive] +
    case$density(y[positive], exp(eta[positive, 1L]), exp(eta[positive, 2L]))
  near(result$l0, w * expected)

  # A saturated zero-probability predictor still contributes a small score.
  almost_certain_zero <- evaluate(0, matrix(c(-Inf, -Inf, 50), 1L), 1,
                                  distribution, order = 1L)
  stopifnot(almost_certain_zero$l0 < 0, almost_certain_zero$l1[1L, 3L] > 0)

  # Check the packed derivatives and exact separation of the two likelihoods.
  step <- 2e-5
  for (predictor in 1:3) {
    up <- down <- eta
    up[, predictor] <- up[, predictor] + step
    down[, predictor] <- down[, predictor] - step
    upper <- evaluate(y, up, w, distribution, order = 3L)
    lower <- evaluate(y, down, w, distribution, order = 3L)
    for (order in 1:4) {
      for (gate in 0:order) for (dispersion in 0:(order - gate)) {
        term <- rep(1:3, c(order - gate - dispersion, dispersion, gate))
        if (term[1L] != predictor) next
        actual <- packed(result, term)
        difference <- (packed(upper, term[-1L]) - packed(lower, term[-1L])) /
          (2 * step)
        near(actual, difference, 3e-5)
        stopifnot(all(actual[!active] == 0))
        if (gate == 0L) stopifnot(all(actual[y == 0] == 0))
        if (gate > 0L && gate < order) stopifnot(all(actual == 0))
      }
    }
  }
}

set.seed(231)
n <- 240L
dat <- data.frame(x = runif(n), z = runif(n),
                  mean_offset = runif(n, -.15, .15),
                  scale_offset = runif(n, -.12, .12),
                  zero_offset = runif(n, -.2, .2),
                  weight = sample(1:3, n, replace = TRUE))
mu <- exp(.4 + sin(2 * pi * dat$x) + dat$mean_offset)
dispersion <- exp(-1 + .5 * dat$z + dat$scale_offset)
p0 <- plogis(-.15 + 1.2 * cos(2 * pi * dat$x) + dat$zero_offset)
zero <- runif(n) < p0
stopifnot(any(zero), any(!zero))

has_gratia_factory <- requireNamespace("gratia", quietly = TRUE) &&
  exists("extend_family_distribution", envir = asNamespace("gratia"),
         inherits = FALSE)

for (parameter in names(cases)) {
  case <- cases[[parameter]]
  fam <- case$family()
  columns <- c("mu", parameter, "p0", "mean")
  check_derivatives(case, if (parameter == "phi") "gamma" else "lognormal")

  # The response law has an atom at zero and a continuous positive component.
  atom <- .375
  pars <- matrix(c(2, .45, atom, (1 - atom) * 2), 1L,
                 dimnames = list(NULL, columns))
  q <- c(-Inf, -1, 0, .5, 2, Inf)
  grid <- pars[rep(1L, length(q)), , drop = FALSE]
  expected <- ifelse(q < 0, 0, atom + (1 - atom) * case$cdf(q, 2, .45))
  near(fam$cdf(q, grid), expected)
  near(fam$cdf(q, pars[, 1:3, drop = FALSE]), expected)
  near(fam$cdf(q, grid, lower.tail = FALSE), 1 - expected)
  near(fam$cdf(q, grid, logp = TRUE), log(expected))
  near(fam$cdf(q, grid, wt = 2, scale = .2), expected)
  stopifnot(fam$qf(0, pars) == 0, fam$qf(atom, pars) == 0,
            is.infinite(fam$qf(1, pars)),
            fam$qf(1 - atom, pars, lower.tail = FALSE) == 0,
            fam$qf(log(atom), pars, log.p = TRUE) == 0,
            fam$qf(log1p(-atom), pars, lower.tail = FALSE, log.p = TRUE) == 0)

  # A tiny upper-tail probability is lost by forming 1 - p, and exp(-800)
  # underflows. Both routes should still return usable, positive quantiles.
  upper <- fam$qf(1e-25, pars, lower.tail = FALSE)
  stopifnot(is.finite(upper), upper > 0)
  near(fam$cdf(upper, pars, lower.tail = FALSE, logp = TRUE), log(1e-25))
  for (log_prob in c(log(1e-25), -800)) {
    quantile <- fam$qf(log_prob, pars, lower.tail = FALSE, log.p = TRUE)
    stopifnot(is.finite(quantile), quantile > 0)
    near(fam$cdf(quantile, pars, lower.tail = FALSE, logp = TRUE),
         log_prob, 2e-7)
  }
  near(fam$cdf(fam$qf(.8, pars), pars), .8)
  extreme <- matrix(c(1, if (parameter == "phi") 1e6 else 100, 0), 1L)
  stopifnot(fam$qf(.5, extreme) > 0,
            all(fam$rd(extreme[rep(1L, 10L), , drop = FALSE]) > 0))
  all_zero <- pars
  all_zero[, 3:4] <- c(1, 0)
  stopifnot(fam$qf(1, all_zero) == 0, fam$cdf(0, all_zero) == 1,
            fam$cdf(0, all_zero, lower.tail = FALSE) == 0,
            fam$rd(all_zero) == 0)
  stopifnot(is.na(fam$cdf(NA_real_, pars)), is.na(fam$qf(NA_real_, pars)))

  diagnostics <- fam$gratia_diagnostics(pars, 1, 1, 0, NULL)
  expected_var <- (1 - atom) * (case$variance(2, .45) + atom * 2^2)
  near(diagnostics$mean, (1 - atom) * 2)
  near(diagnostics$variance, expected_var)
  stopifnot(diagnostics$cdf_left(0) == 0, diagnostics$cdf(0) == atom,
            diagnostics$cdf_left(0, lower_tail = FALSE) == 1)
  near(diagnostics$cdf_left(.5), diagnostics$cdf(.5))
  sim <- fam$rd(pars[rep(1L, 12000L), , drop = FALSE])
  stopifnot(length(sim) == 12000L, all(is.finite(sim)), all(sim >= 0),
            abs(mean(sim == 0) - atom) < .025,
            abs(mean(sim) - (1 - atom) * 2) < .08)

  dat$y <- case$draw(n, mu, dispersion)
  dat$y[zero] <- 0
  # Exercise both the positive and zero likelihood branches with zero weights.
  dat$weight[1:2] <- 1
  dat$weight[c(which(zero)[3L], which(!zero)[3L])] <- 0
  dat$y[1] <- NA_real_
  dat$scale_offset[2] <- NA_real_
  keep <- complete.cases(dat)
  observed <- dat[keep, , drop = FALSE]
  forms <- list(y ~ x + offset(mean_offset),
                ~ z + offset(scale_offset),
                ~ z + offset(zero_offset))
  fit <- mgcv::gam(forms, data = dat, weights = weight, family = fam,
                   method = "REML", na.action = na.exclude)
  pred <- predict(fit, type = "response")
  fitted_observed <- predict(fit, newdata = observed, type = "response")
  lp <- predict(fit, newdata = observed, type = "link")
  stopifnot(identical(dim(pred), c(n, 4L)), all(is.na(pred[!keep, ])),
            identical(colnames(fit$fitted.values), columns),
            all(is.finite(coef(fit))))
  near(fitted_observed, fit$fitted.values)
  near(fitted_observed, cbind(exp(lp[, 1L]), exp(lp[, 2L]), plogis(lp[, 3L]),
                            exp(lp[, 1L]) * plogis(-lp[, 3L])))

  prediction <- predict(fit, newdata = observed, type = "response", se.fit = TRUE)
  link_se <- predict(fit, newdata = observed, type = "link", se.fit = TRUE)$se.fit
  slope <- cbind(fitted_observed[, 1:2], plogis(lp[, 3L]) * plogis(-lp[, 3L]))
  near(prediction$fit, fitted_observed)
  near(prediction$se.fit[, 1:3], slope * link_se)
  X <- predict(fit, newdata = observed, type = "lpmatrix")
  indices <- attr(X, "lpi")
  jacobian <- X
  jacobian[, indices[[1L]]] <- X[, indices[[1L]]] * fitted_observed[, 4L]
  jacobian[, indices[[2L]]] <- 0
  jacobian[, indices[[3L]]] <- -X[, indices[[3L]]] *
    fitted_observed[, 4L] * fitted_observed[, 3L]
  near(prediction$se.fit[, 4L], sqrt(rowSums((jacobian %*% fit$Vp) * jacobian)))
  one <- predict(fit, newdata = observed[1L, , drop = FALSE],
                 type = "response", se.fit = TRUE)
  stopifnot(identical(dim(one$fit), c(1L, 4L)),
            identical(dim(one$se.fit), c(1L, 4L)))

  # When predictors are disjoint, this likelihood reduces to a Bernoulli GAM
  # and a GAM for the exact positive observations.
  observed$is_zero <- observed$y == 0
  occurrence <- mgcv::gam(is_zero ~ z + offset(zero_offset), data = observed,
                          weights = weight, family = binomial(), method = "REML")
  positive <- mgcv::gam(forms[1:2], data = observed[!observed$is_zero, ],
                        weights = weight, family = case$positive(), method = "REML")
  near(fitted_observed[, 1:2], predict(positive, newdata = observed, type = "response"), 2e-5)
  near(fitted_observed[, 3L], predict(occurrence, type = "response"), 2e-5)

  check_log_likelihood <- function(model, source) {
    probabilities <- predict(model, newdata = source, type = "response")
    positive <- source$y > 0
    log_lik <- dbinom(!positive, size = 1, prob = probabilities[, 3L], log = TRUE)
    log_lik[positive] <- log_lik[positive] +
      case$density(source$y[positive], probabilities[positive, 1L],
                   probabilities[positive, 2L])
    near(logLik(model), sum(source$weight * log_lik), 1e-7)
  }
  check_log_likelihood(fit, observed)

  mean <- fitted_observed[, 4L]
  variance <- (1 - fitted_observed[, 3L]) *
    (case$variance(fitted_observed[, 1L], fitted_observed[, 2L]) +
       fitted_observed[, 3L] * fitted_observed[, 1L]^2)
  near(residuals(fit, type = "response")[keep], observed$y - mean)
  near(residuals(fit, type = "pearson")[keep],
       sqrt(observed$weight) * (observed$y - mean) / sqrt(variance))
  stopifnot(all(is.finite(residuals(fit)[keep])),
            is.finite(fit$null.deviance), fit$null.deviance > deviance(fit))

  if (has_gratia_factory) {
    pit <- gratia::quantile_residuals(fit, type = "pit", seed = 31)
    qr <- gratia::quantile_residuals(fit, type = "quantile", seed = 31)
    stopifnot(identical(is.na(pit), !keep), identical(is.na(qr), !keep))
    near(qr[keep], qnorm(pit[keep]), 1e-10)
    zeros <- observed$y == 0
    at_zeros <- pit[keep][zeros]
    stopifnot(all(at_zeros > 0 & at_zeros < fitted_observed[zeros, 3L]))
    positive_pit <- fam$cdf(observed$y[!zeros], fitted_observed[!zeros, , drop = FALSE])
    near(pit[keep][!zeros], positive_pit, 1e-10)

    appraisal <- gratia::appraise(fit, method = "simulate", n_simulate = 4, seed = 31)
    worm <- gratia::worm_plot(fit, type = "pearson", method = "simulate",
                             n_simulate = 4, seed = 31)
    stopifnot(inherits(appraisal, "patchwork"), inherits(worm, "ggplot"))
    if ("dharma_residuals" %in% getNamespaceExports("gratia")) {
      dharma <- gratia::dharma_residuals(fit, n = 20, seed = 31)
      stopifnot(identical(is.na(dharma), !keep),
                all(dharma[keep] >= 0 & dharma[keep] <= 1))
    }
  }

  invalid_response <- function(y, text) {
    invalid <- observed
    invalid$y <- y
    error <- tryCatch(mgcv::gam(forms, data = invalid, weights = weight,
                                family = case$family(), method = "REML"),
                      error = identity)
    stopifnot(inherits(error, "error"),
              grepl(text, conditionMessage(error), fixed = TRUE))
  }
  negative <- observed$y
  negative[1L] <- -1
  invalid_response(negative, "nonnegative numeric response vector")
  only_zeros <- as.numeric(observed$weight == 0)
  invalid_response(only_zeros, "both zeros and positives with positive weight")

  # Exercise actual smoothing selection with independent mean and hurdle terms.
  forms[[1L]] <- y ~ s(x, k = 6) + offset(mean_offset)
  forms[[3L]] <- ~ s(x, k = 6) + offset(zero_offset)
  rows <- seq_len(nrow(observed))
  group_ends <- seq.int(2L, length(rows), by = 2L)
  nei <- list(a = rows, ma = group_ends,
              d = as.vector(matrix(rows, nrow = 2L)[2:1, ]), md = group_ends)
  for (method in c("REML", "NCV", "QNCV")) {
    smoothed <- mgcv::gam(forms, data = observed, weights = weight,
                          family = case$family(), method = method,
                          nei = if (method == "NCV") nei else NULL)
    stopifnot(identical(smoothed$method, method), length(smoothed$sp) == 2L,
              all(is.finite(smoothed$sp)), all(smoothed$sp > 0))
    check_log_likelihood(smoothed, observed)
  }
}
