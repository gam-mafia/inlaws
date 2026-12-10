.zip_parameters <- function(mu, eta = NULL) {
  if (!is.matrix(mu) || !is.numeric(mu) || ncol(mu) != 2L)
    stop("ZIP parameters must be a numeric matrix with columns lambda and pi", call. = FALSE)
  lambda <- mu[, 1L]
  pi <- mu[, 2L]
  if (any(!is.na(lambda) & lambda < 0) ||
      any(!is.na(pi) & (pi < 0 | pi > 1)))
    stop("ZIP parameters require nonnegative means and probabilities in [0, 1]", call. = FALSE)

  if (is.null(eta)) {
    log_lambda <- log(lambda)
    log_pi <- log(pi)
    log_count <- log1p(-pi)
  } else {
    if (!is.numeric(eta) || !identical(dim(eta), dim(mu)))
      stop("ZIP link predictors must match the parameter matrix", call. = FALSE)
    log_lambda <- eta[, 1L]
    log_pi <- stats::plogis(eta[, 2L], log.p = TRUE)
    log_count <- stats::plogis(-eta[, 2L], log.p = TRUE)
  }
  list(lambda = lambda, log_lambda = log_lambda, log_pi = log_pi,
       log_count = log_count, valid = !is.na(lambda) & !is.na(pi) &
         !is.na(log_lambda) & !is.na(log_count))
}

.zip_moments <- function(mu, eta = NULL) {
  z <- .zip_parameters(mu, eta)
  log_mean <- z$log_lambda + z$log_count
  log_mean[which(z$log_count == -Inf)] <- -Inf
  log_extra <- log_mean + z$log_lambda + z$log_pi
  log_extra[which(z$log_pi == -Inf | z$log_count == -Inf)] <- -Inf
  mean <- exp(log_mean)
  variance <- mean + exp(log_extra)
  mean[!z$valid] <- variance[!z$valid] <- NA_real_
  list(mean = mean, variance = variance)
}

.zip_rows <- function(value, n) {
  if (!length(value) || !n) return(integer())
  if (length(value) != 1L && n != 1L && length(value) != n)
    stop("supply a scalar or one value per ZIP parameter row", call. = FALSE)
  rep_len(seq_len(n), max(length(value), n))
}

.zip_pois_log_survival <- function(q, lambda, log_lambda) {
  ans <- stats::ppois(q, lambda, lower.tail = FALSE, log.p = TRUE)
  # For subnormal lambda the first upper-tail mass suffices. Evaluate it
  # from the log mean to retain information if exp(log_lambda) rounded.
  tiny <- which(lambda < .Machine$double.xmin & is.finite(q) & q >= 0)
  k <- q[tiny] + 1
  ans[tiny] <- k * log_lambda[tiny] - lgamma(k + 1)
  ans
}

.zip_log_probability <- function(q, z, rows, lower_tail) {
  out <- rep(NA_real_, length(rows))
  valid <- z$valid[rows] & !is.na(q)
  out[valid & q < 0] <- if (lower_tail) -Inf else 0
  j <- which(valid & q >= 0)
  k <- rows[j]
  count <- floor(q[j])
  log_upper <- z$log_count[k] +
    .zip_pois_log_survival(count, z$lambda[k], z$log_lambda[k])
  if (lower_tail) {
    # Complement in the larger lower tail and sum directly in the smaller.
    lp <- .hp_log1mexp(log_upper)
    small <- which(log_upper > -log(2))
    k <- k[small]
    lp[small] <- .gpoisson_logadd(z$log_pi[k], z$log_count[k] +
      stats::ppois(count[small], z$lambda[k], log.p = TRUE))
    out[j] <- lp
  } else out[j] <- log_upper
  out[is.nan(q)] <- NaN
  out
}

.zip_cdf <- function(q, mu, wt = NULL, scale = NULL, logp = FALSE,
                     lower.tail = TRUE, eta = NULL) {
  z <- .zip_parameters(mu, eta)
  rows <- .zip_rows(q, length(z$lambda))
  lp <- .zip_log_probability(rep_len(q, length(rows)), z, rows, lower.tail)
  if (logp) lp else exp(lp)
}

.zip_tiny_quantile <- function(lp, log_lambda) {
  # The first upper-tail mass also supplies a monotone inverse when the
  # rate is too small for qpois() to recover from the rounded mean.
  lo <- 0
  hi <- max(1, ceiling(lp / log_lambda))
  while (hi - lo > max(1, .Machine$double.eps * hi)) {
    k <- floor(lo + (hi - lo) / 2)
    if ((k + 1) * log_lambda - lgamma(k + 2) <= lp) hi <- k else lo <- k
  }
  hi
}

.zip_qf <- function(p, mu, wt = NULL, scale = NULL, log.p = FALSE,
                    lower.tail = TRUE, eta = NULL) {
  z <- .zip_parameters(mu, eta)
  rows <- .zip_rows(p, length(z$lambda))
  p <- rep_len(p, length(rows))
  out <- rep(NA_real_, length(rows))
  bad <- !is.na(p) & if (log.p) p > 0 else p < 0 | p > 1
  if (any(bad)) warning("NaNs produced", call. = FALSE)
  out[bad | is.nan(p)] <- NaN
  j <- which(z$valid[rows] & !is.na(p) & !bad)
  k <- rows[j]
  target <- if (log.p) p[j] else log(p[j])
  complement <- if (log.p) .hp_log1mexp(target) else log1p(-p[j])
  log_lower <- if (lower.tail) target else complement
  log_upper <- if (lower.tail) complement else target
  at_zero <- .zip_log_probability(rep.int(0, length(j)), z, k, lower.tail)
  zero <- if (lower.tail) target <= at_zero else target >= at_zero
  if (!log.p) {
    probability_at_zero <- exp(at_zero)
    zero <- if (lower.tail) p[j] <= probability_at_zero else p[j] >= probability_at_zero
  }
  degenerate <- z$log_count[k] == -Inf | z$log_lambda[k] == -Inf
  infinite <- !degenerate & (log_upper == -Inf | (!zero & is.infinite(z$lambda[k])))
  out[j] <- 0
  out[j[infinite]] <- Inf
  active <- which(!zero & !degenerate & !infinite)
  q <- j[active]
  k <- k[active]
  conditional_upper <- pmin(0, log_upper[active] - z$log_count[k])
  tiny <- z$lambda[k] < .Machine$double.xmin
  use_upper <- !tiny & conditional_upper <= -log(2)
  out[q[use_upper]] <- stats::qpois(conditional_upper[use_upper],
    z$lambda[k[use_upper]], lower.tail = FALSE, log.p = TRUE)

  use_lower <- !tiny & !use_upper
  i <- k[use_lower]
  lp <- log_lower[active[use_lower]]
  conditional_lower <- pmin(0, lp +
    .hp_log1mexp(pmin(0, z$log_pi[i] - lp)) - z$log_count[i])
  out[q[use_lower]] <- stats::qpois(conditional_lower, z$lambda[i], log.p = TRUE)
  out[q[tiny]] <- vapply(which(tiny), function(i)
    .zip_tiny_quantile(conditional_upper[i], z$log_lambda[k[i]]), numeric(1L))
  out[q] <- pmax(1, out[q])
  out
}

.zip_rd <- function(mu, wt = NULL, scale = NULL, eta = NULL) {
  z <- .zip_parameters(mu, eta)
  out <- rep(NA_real_, length(z$lambda))
  valid <- which(z$valid)
  out[valid] <- 0
  count <- valid[log(stats::runif(length(valid))) < z$log_count[valid]]
  finite <- is.finite(z$lambda[count])
  out[count[finite]] <- stats::rpois(sum(finite), z$lambda[count[finite]])
  out[count[!finite]] <- Inf
  out
}

.zip_diagnostics <- function(mu, wt, scale, y, eta) {
  if (is.null(eta)) eta <- cbind(log(mu[, 1L]), stats::qlogis(mu[, 2L]))
  out <- .zip_moments(mu, eta)
  out$mean_available <- all(is.finite(out$mean))
  out$variance_available <- all(is.finite(out$variance))
  out$cdf <- function(q, log_p = FALSE, lower_tail = TRUE)
    .zip_cdf(q, mu, logp = log_p, lower.tail = lower_tail, eta = eta)
  out$cdf_left <- function(q, log_p = FALSE, lower_tail = TRUE)
    .zip_cdf(ceiling(q) - 1, mu, logp = log_p, lower.tail = lower_tail, eta = eta)
  out$qf <- function(p, log_p = FALSE, lower_tail = TRUE)
    .zip_qf(p, mu, log.p = log_p, lower.tail = lower_tail, eta = eta)
  out$rd <- function() .zip_rd(mu, eta = eta)
  out$diagnostic_residuals <- function(y, type)
    .zip_residual_values(y, wt, mu, eta, type)
  out$log_lik <- function(y) {
    w <- if (is.null(wt)) rep.int(1, length(y)) else rep_len(wt, length(y))
    keep <- w > 0
    value <- numeric(length(y))
    value[keep] <- .zip_derivatives(y[keep], eta[keep, , drop = FALSE], order = 0L)$l0 * w[keep]
    value
  }
  out
}
