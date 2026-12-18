.hurdle_cumulative_boundaries <- function(eta, family,
                                          gaps = .hurdle_cumulative_gaps(eta, family)) {
  cuts <- matrix(0, nrow(eta), family$R)
  cuts[, 1L] <- -Inf
  cuts[, 2L] <- -1
  for (j in seq_len(ncol(gaps))) {
    cuts[, j + 2L] <- cuts[, j + 1L] + gaps[, j]
  }
  cuts[, family$R] <- Inf
  cuts - eta[, 1L]
}

.hurdle_cumulative_predict <- function(family, se = FALSE, eta = NULL, y = NULL,
                                       X = NULL, beta = NULL, off = NULL, Vb = NULL) {
  if (is.null(eta)) {
    eta <- .hurdle_cumulative_eta(X, beta, off, family)
  } else {
    se <- FALSE
  }
  R <- family$R
  gaps <- .hurdle_cumulative_gaps(eta, family)
  cuts <- .hurdle_cumulative_boundaries(eta, family, gaps)
  hu <- stats::plogis(eta[, 2L])
  positive <- stats::plogis(-eta[, 2L])
  fit <- matrix(0, nrow(eta), R, dimnames = list(rownames(eta), as.character(0:(R - 1L))))
  fit[, 1L] <- hu
  for (j in seq_len(R - 1L)) {
    fit[, j + 1L] <- positive * exp(.ocat_log_interval(cuts[, j], cuts[, j + 1L],
                                                     family$dist))
  }
  if (!se) return(list(fit = fit))

  jj <- attr(X, "lpi")
  J <- matrix(0, nrow(X), ncol(X))
  se.fit <- fit
  ix <- jj[[2L]]
  x <- X[, ix, drop = FALSE]
  se.fit[, 1L] <- hu * positive * sqrt(pmax(0, rowSums((x %*% Vb[ix, ix, drop = FALSE]) * x)))
  for (j in seq_len(R - 1L)) {
    lo <- positive * exp(family$dist$d(cuts[, j])$logd)
    hi <- positive * exp(family$dist$d(cuts[, j + 1L])$logd)
    J[, jj[[1L]]] <- X[, jj[[1L]], drop = FALSE] * (lo - hi)
    J[, ix] <- X[, ix, drop = FALSE] * (-hu * fit[, j + 1L])
    if (is.null(family$theta)) {
      for (k in seq_len(ncol(gaps))) {
        gi <- jj[[k + 2L]]
        dp <- (hi * (j > k) - lo * (j > k + 1L)) * gaps[, k]
        J[, gi] <- X[, gi, drop = FALSE] * dp
      }
    }
    se.fit[, j + 1L] <- sqrt(pmax(0, rowSums((J %*% Vb) * J)))
  }
  list(fit = fit, se.fit = se.fit)
}

.hurdle_cumulative_expand <- function(x, mu) {
  if (!is.numeric(mu) || !is.matrix(mu) || ncol(mu) < 3L)
    stop("mu must be a matrix of full-category probabilities", call. = FALSE)
  if (!is.numeric(x) || !is.null(dim(x)))
    stop("probabilities or quantiles must be a numeric vector", call. = FALSE)
  if (!length(x) || !nrow(mu)) return(list(x = numeric(), mu = mu[FALSE, , drop = FALSE]))
  n <- max(length(x), nrow(mu))
  if (!length(x) %in% c(1L, n) || !nrow(mu) %in% c(1L, n))
    stop("supply one probability or quantile per row, or length-one inputs", call. = FALSE)
  list(x = rep_len(x, n), mu = if (nrow(mu) == n) mu else mu[rep.int(1L, n), , drop = FALSE])
}

.hurdle_cumulative_tail_sums <- function(mu, lower.tail) {
  thresholds <- seq_len(ncol(mu) - 1L)
  out <- matrix(0, nrow(mu), length(thresholds))
  cumulative <- numeric(nrow(mu))
  if (!lower.tail) thresholds <- rev(thresholds)
  for (j in thresholds) {
    cumulative <- cumulative + mu[, if (lower.tail) j else j + 1L]
    out[, j] <- cumulative
  }
  pmin(out, 1)
}

.hurdle_cumulative_tails <- function(mu, lower.tail, log.p) {
  p <- .hurdle_cumulative_tail_sums(mu, lower.tail)
  if (!log.p) return(p)
  lp <- log(p)
  large <- which(p > 0.5)
  if (length(large)) {
    other <- .hurdle_cumulative_tail_sums(mu, !lower.tail)
    lp[large] <- log1p(-other[large])
  }
  lp
}

.hurdle_cumulative_cdf <- function(q, mu, wt = 1, scale = 1, logp = FALSE,
                                   lower.tail = TRUE, log.p = logp) {
  z <- .hurdle_cumulative_expand(q, mu)
  top <- ncol(z$mu) - 1L
  p <- rep(NA_real_, length(z$x))
  zero <- if (log.p) -Inf else 0
  one <- if (log.p) 0 else 1
  p[which(z$x < 0)] <- if (lower.tail) zero else one
  p[which(z$x >= top)] <- if (lower.tail) one else zero
  inside <- which(z$x >= 0 & z$x < top)
  if (length(inside)) {
    tails <- .hurdle_cumulative_tails(z$mu, lower.tail, log.p)
    p[inside] <- tails[cbind(inside, floor(z$x[inside]) + 1L)]
  }
  p[rowSums(is.na(z$mu)) > 0] <- NA_real_
  p
}

.hurdle_cumulative_quantile <- function(p, mu, wt = 1, scale = 1, lower.tail = TRUE,
                                        log.p = FALSE) {
  z <- .hurdle_cumulative_expand(p, mu)
  max_category <- ncol(z$mu) - 1L
  p <- z$x
  bad <- if (log.p) p > 0 else p < 0 | p > 1
  if (any(bad, na.rm = TRUE)) warning("NaNs produced", call. = FALSE)
  p[which(bad)] <- NaN
  tails <- .hurdle_cumulative_tails(z$mu, lower.tail, log.p)
  ans <- if (lower.tail) rowSums(tails < p) else rowSums(tails > p)
  zero <- if (log.p) -Inf else 0
  one <- if (log.p) 0 else 1
  low <- if (lower.tail) zero else one
  high <- if (lower.tail) one else zero
  ans[which(p == low)] <- 0
  ans[which(p == high)] <- max_category
  ans[is.na(p)] <- p[is.na(p)]
  ans[rowSums(is.na(z$mu)) > 0] <- NA_real_
  ans
}

.hurdle_cumulative_random <- function(mu, wt = 1, scale = 1, family = NULL) {
  # Some callers derive distribution parameters from the individual links
  # when response predictions have a different number of columns.
  if (!is.null(family) && is.matrix(mu) && ncol(mu) == family$nlp) {
    eta <- mu
    eta[, 2L] <- stats::qlogis(mu[, 2L])
    eta[, -(1:2)] <- log(mu[, -(1:2), drop = FALSE])
    mu <- .hurdle_cumulative_predict(family, eta = eta)$fit
  }
  as.integer(.hurdle_cumulative_quantile(stats::runif(nrow(mu)), mu))
}

.hurdle_cumulative_moments <- function(mu) {
  categories <- seq_len(ncol(mu)) - 1L
  mean <- drop(mu %*% categories)
  variance <- rowSums(mu * outer(mean, categories, `-`)^2)
  list(mean = mean, variance = variance)
}

.hurdle_cumulative_deviance <- function(y, eta, wt, family) {
  -2 * .hurdle_cumulative_derivatives(y, eta, wt, family, order = 0L)$l0
}

.hurdle_cumulative_log_lik <- function(y, mu, wt, eta, family) {
  if (!is.null(eta)) return(.hurdle_cumulative_derivatives(y, eta, wt, family, order = 0L)$l0)
  wt <- rep_len(wt, length(y))
  out <- wt * log(mu[cbind(seq_along(y), y + 1L)])
  out[wt == 0] <- 0
  out
}

.hurdle_cumulative_residual_values <- function(y, mu, wt, type, moments,
                                               eta, family) {
  response <- y - moments$mean
  if (type == "response") return(response)
  wt <- rep_len(wt, length(y))
  if (type %in% c("pearson", "scaled.pearson")) {
    out <- sqrt(wt) * response / sqrt(moments$variance)
  } else {
    dev <- -2 * .hurdle_cumulative_log_lik(y, mu, wt, eta, family)
    out <- ifelse(response < 0, -1, 1) * sqrt(pmax(0, dev))
  }
  out[wt == 0] <- 0
  out
}

.hurdle_cumulative_residuals <- function(object, type = c("deviance", "pearson",
                                                          "response", "scaled.pearson"), ...) {
  mu <- object$fitted.values
  eta <- object$linear.predictors
  # Before postproc, convert the jackknife parameters to probabilities
  # to determine the sign of the deviance residual.
  if (ncol(mu) == object$family$nlp) {
    eta <- .inlaws_residual_eta(object)
    mu <- object$family$predict(object$family, eta = eta)$fit
  }
  .hurdle_cumulative_residual_values(object$y, mu, object$prior.weights, match.arg(type),
                                      .hurdle_cumulative_moments(mu),
                                      eta, object$family)
}

.hurdle_cumulative_diagnostics <- function(mu, wt, scale, y, eta, family) {
  force(mu)
  force(wt)
  force(eta)
  force(family)
  moments <- .hurdle_cumulative_moments(mu)
  cdf <- function(q, log_p = FALSE, lower_tail = TRUE) {
    .hurdle_cumulative_cdf(q, mu, logp = log_p, lower.tail = lower_tail)
  }
  c(moments, list(
    continuous = FALSE,
    cdf = cdf,
    cdf_left = function(q, log_p = FALSE, lower_tail = TRUE)
      cdf(ceiling(q) - 1, log_p, lower_tail),
    qf = function(p, log_p = FALSE, lower_tail = TRUE)
      .hurdle_cumulative_quantile(p, mu, lower.tail = lower_tail, log.p = log_p),
    rd = function() .hurdle_cumulative_random(mu),
    log_lik = function(y) .hurdle_cumulative_log_lik(y, mu, wt, eta, family),
    diagnostic_residuals = function(y, type)
      .hurdle_cumulative_residual_values(y, mu, wt, type, moments, eta, family)
  ))
}
