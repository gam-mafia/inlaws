.xb_response_parameters <- function(eta, linked = TRUE) {
  if (!is.matrix(eta) || !is.numeric(eta) || ncol(eta) != 3L)
    stop("extended_beta callbacks require a numeric matrix with three columns", call. = FALSE)
  if (linked) {
    mu <- stats::plogis(eta[, 1L])
    complement <- stats::plogis(-eta[, 1L])
    phi <- exp(eta[, 2L])
    kappa <- exp(eta[, 3L])
    log_kappa <- eta[, 3L]
  } else {
    mu <- eta[, 1L]
    complement <- 1 - mu
    phi <- eta[, 2L]
    kappa <- eta[, 3L]
    if (any(kappa < 0, na.rm = TRUE)) stop("extended_beta requires nonnegative kappa", call. = FALSE)
    log_kappa <- log(kappa)
  }
  a <- mu * phi
  b <- complement * phi
  if (any(!is.na(a) & (!is.finite(a) | a <= 0)) ||
      any(!is.na(b) & (!is.finite(b) | b <= 0)) || any(!is.na(kappa) & !is.finite(kappa)))
    stop("extended_beta requires positive finite beta shapes and finite kappa", call. = FALSE)
  twice <- log(2) + log_kappa
  list(mu = mu, complement = complement, phi = phi, kappa = kappa, a = a, b = b,
       cutoff = exp(stats::plogis(twice, log.p = TRUE) - log(2)),
       width = exp(stats::plogis(-twice, log.p = TRUE)))
}

.xb_response_index <- function(value, pars) {
  n <- length(pars$mu)
  if (length(value) && n) rep_len(seq_len(n), max(n, length(value))) else integer()
}

.xb_probability <- function(q, pars, log_p, lower_tail, left = FALSE) {
  index <- .xb_response_index(q, pars)
  q <- rep_len(q, length(index))
  a <- pars$a[index]
  b <- pars$b[index]
  cutoff <- pars$cutoff[index]
  width <- pars$width[index]
  out <- rep(NA_real_, length(q))
  valid <- !is.na(q) & !is.na(a) & !is.na(b) & !is.na(cutoff)
  lo <- valid & (q < 0 | (left & q == 0))
  hi <- valid & (q > 1 | (!left & q == 1))
  zero <- if (log_p) -Inf else 0
  one <- if (log_p) 0 else 1
  out[lo] <- if (lower_tail) zero else one
  out[hi] <- if (lower_tail) one else zero
  i <- which(valid & !lo & q <= 0.5)
  j <- which(valid & !hi & q > 0.5)
  out[i] <- stats::pbeta(cutoff[i] + width[i] * q[i], a[i], b[i],
                         lower.tail = lower_tail, log.p = log_p)
  # Evaluate near the upper endpoint using the reflected beta variable.
  out[j] <- stats::pbeta(cutoff[j] + width[j] * (1 - q[j]), b[j], a[j],
                         lower.tail = !lower_tail, log.p = log_p)
  out
}

.xb_quantile <- function(p, pars, log_p, lower_tail) {
  index <- .xb_response_index(p, pars)
  p <- rep_len(p, length(index))
  a <- pars$a[index]
  b <- pars$b[index]
  cutoff <- pars$cutoff[index]
  width <- pars$width[index]
  out <- rep(NA_real_, length(p))
  bad <- !is.na(p) & if (log_p) p > 0 else p < 0 | p > 1
  if (any(bad)) {
    out[bad] <- NaN
    warning("NaNs produced", call. = FALSE)
  }
  i <- which(!bad & !is.na(p) & !is.na(a) & !is.na(b) & !is.na(cutoff))
  # Compare probabilities in their original tail and scale to preserve the
  # atom thresholds, even when the opposite tail would round to one.
  at_zero <- stats::pbeta(cutoff[i], a[i], b[i], lower.tail = lower_tail, log.p = log_p)
  at_one_left <- stats::pbeta(cutoff[i], b[i], a[i], lower.tail = !lower_tail, log.p = log_p)
  zero <- if (lower_tail) p[i] <= at_zero else p[i] >= at_zero
  one <- if (lower_tail) p[i] >= at_one_left else p[i] <= at_one_left
  out[i[one]] <- 1
  out[i[zero]] <- 0
  smallest <- if (log_p) -Inf else 0
  largest <- if (log_p) 0 else 1
  out[i[p[i] == smallest]] <- if (lower_tail) 0 else 1
  out[i[p[i] == largest]] <- if (lower_tail) 1 else 0
  i <- i[!zero & !one]
  u <- stats::qbeta(p[i], a[i], b[i], lower.tail = lower_tail, log.p = log_p)
  out[i] <- (u - cutoff[i]) / width[i]
  j <- i[which(u > 0.5)]
  v <- stats::qbeta(p[j], b[j], a[j], lower.tail = !lower_tail, log.p = log_p)
  out[j] <- 1 - (v - cutoff[j]) / width[j]
  pmin(pmax(out, 0), 1)
}

.xb_random <- function(pars) {
  # Draw from the side nearest the latent mean to preserve more precision
  # when the beta is concentrated near the corresponding endpoint.
  i <- which(!is.na(pars$a) & !is.na(pars$b) & !is.na(pars$cutoff))
  a <- pars$a[i]
  b <- pars$b[i]
  z <- stats::rbeta(length(i), pmin(a, b), pmax(a, b))
  y <- pmin(pmax((z - pars$cutoff[i]) / pars$width[i], 0), 1)
  out <- rep(NA_real_, length(pars$a))
  out[i] <- ifelse(a > b, 1 - y, y)
  out
}

.xb_cdf <- function(q, mu, log_p = FALSE, lower_tail = TRUE)
  .xb_probability(q, .xb_response_parameters(mu, linked = FALSE), log_p, lower_tail)

.xb_qf <- function(p, mu, log_p = FALSE, lower_tail = TRUE)
  .xb_quantile(p, .xb_response_parameters(mu, linked = FALSE), log_p, lower_tail)

.xb_rd <- function(mu) .xb_random(.xb_response_parameters(mu, linked = FALSE))

.xb_response_moments <- function(pars) {
  a <- pars$a
  b <- pars$b
  mu <- pars$mu
  complement <- pars$complement
  phi <- pars$phi
  cutoff <- pars$cutoff
  width <- pars$width
  lp0 <- stats::pbeta(cutoff, a, b, log.p = TRUE)
  lp1 <- stats::pbeta(cutoff, b, a, log.p = TRUE)
  # Subtract the smaller atom from the tail on the opposite boundary.
  # When one atom dominates, subtracting either atom from one can lose
  # all of the interior probability.
  left <- lp0 <= lp1
  smaller <- pmin(lp0, lp1)
  other_tail <- stats::pbeta(cutoff, ifelse(left, b, a), ifelse(left, a, b),
                            lower.tail = FALSE, log.p = TRUE)
  lpI <- other_tail + log(-expm1(pmin(0, smaller - other_tail)))
  pI <- exp(lpI)
  # The boundary terms in the first two centered incomplete moments
  # follow by integrating (z(1-z) f(z))' = phi * (mu-z) f(z).
  boundary <- function(a, b) {
    w <- stats::dbeta(cutoff, a + 1, b + 1, log = TRUE)
    exp(w + log(mu) + log(complement) - log1p(phi) - lpI)
  }
  low <- boundary(a, b)
  high <- boundary(b, a)
  shift <- low - high
  mc <- ((mu - cutoff) + shift) / width
  cc <- ((complement - cutoff) - shift) / width
  raw <- ((mu * complement + (complement - mu) * shift) / (1 + phi) +
    (phi / (1 + phi)) * ((cutoff - mu) * low + (cutoff - complement) * high))
  centralized <- raw - shift^2
  vc <- (centralized / width) / width
  # The recurrence can subtract nearly equal terms for narrow intervals
  # or an interval in a far tail. Integrate the centered density there.
  smooth_narrow <- width < 0.01 & width * sqrt(phi) < 1 &
    width * (phi * abs(mu - 0.5)) < 20
  recover <- which(!is.na(cutoff) & !is.na(a) & !is.na(b) &
    (!is.finite(vc) | !is.finite(mc) | !is.finite(cc) |
     vc < 0 | vc > mc * cc | mc < 0 | cc < 0 | mc > 1 | cc > 1 |
     centralized < abs(raw) * 1e-6 | smooth_narrow))
  for (i in recover) {
    z <- .xb_integrated_moments(a[i], b[i], cutoff[i], width[i])
    if (isTRUE(smooth_narrow[i]) || !is.finite(pI[i]) || pI[i] == 0) pI[i] <- z[1L]
    mc[i] <- z[2L]
    cc[i] <- 1 - mc[i]
    vc[i] <- z[3L]
  }
  p0 <- exp(lp0)
  p1 <- exp(lp1)
  mean <- p1 + pI * mc
  remaining <- p0 + pI * cc
  variance <- p0 * mean^2 + p1 * remaining^2 + pI * (vc + (mc - mean)^2)
  cbind(mu = mu, phi = phi, kappa = pars$kappa, p0 = p0, pI = pI, p1 = p1,
        mean = pmin(mean, 1), variance = variance)
}

.xb_integrated_moments <- function(a, b, cutoff, width) {
  rule <- .gauss_legendre(32L)
  y <- (rule$nodes + 1) / 2
  z <- cutoff + width * y
  log_weight <- log(rule$weights / 2) + stats::dbeta(z, a, b, log = TRUE)
  # Work with normalized weights so that a very small interior mass can
  # still contribute finite moments.
  top <- max(log_weight)
  if (!is.finite(top)) return(c(0, 0.5, 0))
  w <- exp(log_weight - top)
  total <- sum(w)
  mean <- sum(y * w) / total
  c(exp(log(width) + top + log(total)), mean, sum((y - mean)^2 * w) / total)
}

.xb_distribution <- function(eta, linked = TRUE) {
  pars <- .xb_response_parameters(eta, linked)
  moments <- .xb_response_moments(pars)
  list(mean = moments[, "mean"], variance = moments[, "variance"], continuous = FALSE,
       cdf = function(q, log_p = FALSE, lower_tail = TRUE)
         .xb_probability(q, pars, log_p, lower_tail),
       cdf_left = function(q, log_p = FALSE, lower_tail = TRUE)
         .xb_probability(q, pars, log_p, lower_tail, left = TRUE),
       qf = function(p, log_p = FALSE, lower_tail = TRUE)
         .xb_quantile(p, pars, log_p, lower_tail),
       rd = function() .xb_random(pars))
}

.xb_response_residuals <- function(y, wt, type, mean, variance) {
  if (type == "response") return(y - mean)
  if (type %in% c("pearson", "scaled.pearson")) {
    wt <- rep_len(if (is.null(wt)) 1 else wt, length(y))
    out <- sqrt(wt) * (y - mean) / sqrt(variance)
    out[wt == 0] <- 0
    return(out)
  }
  stop("extended_beta deviance residuals are undefined; use PIT, quantile, response or Pearson residuals", call. = FALSE)
}

.xb_diagnostics <- function(mu, wt = 1, scale = 1, y = NULL, eta = NULL) {
  out <- if (is.null(eta)) .xb_distribution(mu, linked = FALSE) else .xb_distribution(eta)
  out$diagnostic_residuals <- function(y, type)
    .xb_response_residuals(y, wt, type, out$mean, out$variance)
  out
}

.xb_predict <- function(family, se = FALSE, eta = NULL, y = NULL, X = NULL,
                        beta = NULL, off = NULL, Vb = NULL) {
  if (is.null(eta)) eta <- .dirichlet_eta(X, beta, off) else se <- FALSE
  pars <- .xb_response_parameters(eta)
  fit <- .xb_response_moments(pars)
  if (!se) return(list(fit = fit))
  jj <- attr(X, "lpi")
  slopes <- array(0, c(nrow(eta), ncol(fit), 3L))
  slopes[, 1L, 1L] <- pars$mu * pars$complement
  slopes[, 2L, 2L] <- pars$phi
  slopes[, 3L, 3L] <- pars$kappa
  # Differentiate the complete response summaries on the predictor scales.
  response <- 4:8
  h <- .Machine$double.eps^(1/3)
  for (j in seq_len(3L)) {
    up <- down <- eta
    up[, j] <- eta[, j] + h
    down[, j] <- eta[, j] - h
    slopes[, response, j] <- (.xb_response_moments(.xb_response_parameters(up))[, response] -
      .xb_response_moments(.xb_response_parameters(down))[, response]) / (2 * h)
  }
  se.fit <- fit
  for (j in seq_len(ncol(se.fit))) {
    gradient <- matrix(0, nrow(X), ncol(X))
    for (k in seq_len(3L))
      gradient[, jj[[k]]] <- gradient[, jj[[k]], drop = FALSE] +
        X[, jj[[k]], drop = FALSE] * slopes[, j, k]
    se.fit[, j] <- sqrt(pmax(0, rowSums((gradient %*% Vb) * gradient)))
  }
  list(fit = fit, se.fit = se.fit)
}
