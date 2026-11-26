.hurdle_positive_parameters <- function(mu, eta = NULL) {
  if (!is.matrix(mu) || !is.numeric(mu) || !ncol(mu) %in% 3:4)
    stop("hurdle parameters must be a numeric matrix with three or four columns",
         call. = FALSE)
  if (any(!is.na(mu[, 1:2]) & (!is.finite(mu[, 1:2]) | mu[, 1:2] <= 0)) ||
      any(!is.na(mu[, 3L]) & (mu[, 3L] < 0 | mu[, 3L] > 1)))
    stop("hurdle parameters require positive finite means and dispersions and probabilities in [0, 1]",
         call. = FALSE)

  if (is.null(eta)) {
    log_zero <- log(mu[, 3L])
    log_pos <- log1p(-mu[, 3L])
  } else {
    log_zero <- stats::plogis(eta[, 3L], log.p = TRUE)
    log_pos <- stats::plogis(-eta[, 3L], log.p = TRUE)
  }
  list(component = mu[, 1:2, drop = FALSE], p0 = mu[, 3L],
       log_zero = log_zero, log_pos = log_pos,
       valid = stats::complete.cases(mu[, 1:3, drop = FALSE]) &
         !is.na(log_zero) & !is.na(log_pos))
}

.hurdle_positive_rows <- function(value, n) {
  if (!length(value) || n == 0L) return(integer())
  if (length(value) != 1L && n != 1L && length(value) != n)
    stop("supply a scalar or one value per hurdle parameter row", call. = FALSE)
  rep_len(seq_len(n), max(length(value), n))
}

# Keep floating-point underflow in the positive component out of the atom.
.hurdle_positive_min <- .Machine$double.xmin * .Machine$double.eps

.hurdle_positive_random <- function(mu, positive, eta = NULL) {
  z <- .hurdle_positive_parameters(mu, eta)
  out <- rep(NA_real_, nrow(mu))
  rows <- which(z$valid)
  out[rows] <- 0
  pos <- rows[log(stats::runif(length(rows))) < z$log_pos[rows]]
  if (length(pos))
    out[pos] <- pmax(.hurdle_positive_min, positive$rd(z$component[pos, , drop = FALSE]))
  out
}

.hurdle_positive_cdf <- function(q, mu, positive, log.p, lower.tail,
                                 left = FALSE, eta = NULL) {
  z <- .hurdle_positive_parameters(mu, eta)
  ix <- .hurdle_positive_rows(q, nrow(mu))
  q <- rep_len(q, length(ix))
  lp <- rep(NA_real_, length(ix))
  valid <- z$valid[ix] & !is.na(q)
  below <- valid & (q < 0 | (left & q == 0))
  lp[below] <- if (lower.tail) -Inf else 0
  at <- valid & !below & q == 0
  lp[at] <- if (lower.tail) z$log_zero[ix[at]] else z$log_pos[ix[at]]
  j <- which(valid & q > 0)
  if (length(j)) {
    rows <- ix[j]
    par <- z$component[rows, , drop = FALSE]
    log_survival <- z$log_pos[rows] + positive$cdf(q[j], par, logp = TRUE,
                                                   lower.tail = FALSE)
    if (lower.tail) {
      lp[j] <- .hp_log1mexp(log_survival)
      # Compute the small lower tail directly when the survival is near one.
      small <- which(log_survival > -log(2))
      if (length(small)) {
        k <- rows[small]
        lp[j[small]] <- .bi_logadd(z$log_zero[k], z$log_pos[k] +
          positive$cdf(q[j[small]], par[small, , drop = FALSE], logp = TRUE))
      }
    } else lp[j] <- log_survival
  }
  lp[is.nan(q)] <- NaN
  if (log.p) lp else exp(lp)
}

.hurdle_positive_quantile <- function(p, mu, positive, log.p, lower.tail,
                                      eta = NULL) {
  z <- .hurdle_positive_parameters(mu, eta)
  ix <- .hurdle_positive_rows(p, nrow(mu))
  p <- rep_len(p, length(ix))
  out <- rep(NA_real_, length(ix))
  bad <- which(!is.na(p) & if (log.p) p > 0 else p < 0 | p > 1)
  if (length(bad)) {
    out[bad] <- NaN
    warning("NaNs produced", call. = FALSE)
  }
  j <- which(z$valid[ix] & !is.na(p) &
    if (log.p) p <= 0 else p >= 0 & p <= 1)
  if (length(j)) {
    rows <- ix[j]
    given <- if (log.p) p[j] else log(p[j])
    zero <- if (!log.p && is.null(eta)) {
      if (lower.tail) p[j] <= z$p0[rows] else p[j] >= 1 - z$p0[rows]
    } else {
      if (lower.tail) given <= z$log_zero[rows] else given >= z$log_pos[rows]
    }
    out[j[zero]] <- 0
    active <- which(!zero)
    if (length(active)) {
      k <- rows[active]
      target <- given[active]
      log_upper <- if (lower.tail) .hp_log1mexp(target) else target
      log_upper <- pmin(0, log_upper - z$log_pos[k])
      values <- j[active]
      up <- log_upper <= -log(2)
      if (any(up)) out[values[up]] <- positive$qf(log_upper[up],
        z$component[k[up], , drop = FALSE], lower.tail = FALSE, log.p = TRUE)
      low <- !up
      if (any(low)) {
        log_lower <- if (!lower.tail) {
          .hp_log1mexp(log_upper[low])
        } else if (!log.p && is.null(eta)) {
          log(p[values[low]] - z$p0[k[low]]) - z$log_pos[k[low]]
        } else {
          lp <- target[low]
          lp + .hp_log1mexp(z$log_zero[k[low]] - lp) - z$log_pos[k[low]]
        }
        out[values[low]] <- positive$qf(log_lower,
          z$component[k[low], , drop = FALSE], log.p = TRUE)
      }
      out[values] <- pmax(.hurdle_positive_min, out[values])
    }
  }
  out[is.nan(p)] <- NaN
  out
}

.hurdle_positive_moments <- function(mu, eta, distribution) {
  z <- .hurdle_positive_parameters(mu, eta)
  log_mu <- log(z$component[, 1L])
  dispersion <- z$component[, 2L]
  log_rel_var <- if (distribution == "gamma") log(dispersion) else {
    v <- dispersion^2
    ifelse(v < .Machine$double.eps, 2 * log(dispersion), v + log(-expm1(-v)))
  }
  log_scale <- 2 * log_mu + z$log_pos
  variance <- exp(log_scale + log_rel_var) + exp(log_scale + z$log_zero)
  variance[which(z$log_pos == -Inf)] <- 0
  list(mean = exp(log_mu + z$log_pos), variance = variance)
}

.hurdle_positive_residuals <- function(y, mu, eta, wt, distribution, type) {
  if (type == "deviance") {
    if (is.null(eta)) eta <- cbind(log(mu[, 1:2]), stats::qlogis(mu[, 3L]))
    mean <- exp(eta[, 1L] + stats::plogis(-eta[, 3L], log.p = TRUE))
    return(ifelse(y < mean, -1, 1) *
      sqrt(.hurdle_positive_deviance(y, eta, wt, distribution)))
  }
  mom <- .hurdle_positive_moments(mu, eta, distribution)
  r <- y - mom$mean
  if (type == "response") return(r)
  w <- rep_len(wt, length(r))
  ans <- r * sqrt(w) / sqrt(mom$variance)
  ans[which(w == 0)] <- 0
  ans
}

.hurdle_positive_diagnostics <- function(mu, wt, eta, positive, distribution) {
  force(mu)
  force(wt)
  force(eta)
  force(positive)
  force(distribution)
  out <- .hurdle_positive_moments(mu, eta, distribution)
  out$cdf <- function(q, log_p = FALSE, lower_tail = TRUE)
    .hurdle_positive_cdf(q, mu, positive, log_p, lower_tail, eta = eta)
  out$cdf_left <- function(q, log_p = FALSE, lower_tail = TRUE)
    .hurdle_positive_cdf(q, mu, positive, log_p, lower_tail, left = TRUE, eta = eta)
  out$qf <- function(p, log_p = FALSE, lower_tail = TRUE)
    .hurdle_positive_quantile(p, mu, positive, log_p, lower_tail, eta = eta)
  out$rd <- function() .hurdle_positive_random(mu, positive, eta)
  out$diagnostic_residuals <- function(y, type)
    .hurdle_positive_residuals(y, mu, eta, wt, distribution, type)
  out
}
