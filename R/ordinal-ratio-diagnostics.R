.ordinal_ratio_prediction_matrix <- function(mu, family) {
  if (family$nlp == 1L && is.numeric(mu) && length(dim(mu)) <= 1L)
    mu <- matrix(mu, ncol = 1L)
  if (!is.numeric(mu) || !is.matrix(mu) || ncol(mu) != family$nlp)
    stop("predictions require a numeric matrix with one column per predictor", call. = FALSE)
  mu
}

.ordinal_ratio_distribution <- function(eta, family, tails = FALSE) {
  n <- nrow(eta)
  R <- family$R
  advance_upper <- family$ratio == "stopping"
  log_prob <- matrix(NA_real_, n, R)
  log_reach <- numeric(n)
  if (tails) {
    log_cdf <- matrix(-Inf, n, R + 1L)
    log_survival <- matrix(0, n, R + 1L)
    log_lower <- rep(-Inf, n)
  }
  for (j in seq_len(R - 1L)) {
    z <- .ordinal_ratio_argument(eta, j, family)
    log_stop <- .ordinal_ratio_stage(z, !advance_upper, family$ordinal.link)[, 1L]
    log_advance <- .ordinal_ratio_stage(z, advance_upper, family$ordinal.link)[, 1L]
    log_prob[, j] <- log_reach + log_stop
    log_reach <- log_reach + log_advance
    if (tails) {
      largest <- pmax(log_lower, log_prob[, j])
      smallest <- pmin(log_lower, log_prob[, j])
      # Sum stopped probabilities for a small lower tail. Use the complement
      # of the reach probability for a lower tail near one.
      positive <- which(largest > -Inf)
      log_lower <- largest
      log_lower[positive] <- largest[positive] + log1p(exp(smallest[positive] - largest[positive]))
      log_cdf[, j + 1L] <- ifelse(log_reach < log(0.5), log(-expm1(log_reach)), log_lower)
      log_survival[, j + 1L] <- log_reach
    }
  }
  log_prob[, R] <- log_reach
  missing <- rowSums(is.na(log_prob)) != 0L
  log_prob[missing, ] <- NA_real_
  if (!tails) return(list(log_prob = log_prob))
  log_cdf[, R + 1L] <- 0
  log_survival[, R + 1L] <- -Inf
  log_cdf[missing, ] <- log_survival[missing, ] <- NA_real_
  list(log_prob = log_prob, log_cdf = log_cdf, log_survival = log_survival)
}

.ordinal_ratio_cdf <- function(q, distribution, log.p, lower.tail) {
  log_tail <- if (lower.tail) distribution$log_cdf else distribution$log_survival
  rows <- .ocat_recycle(q, seq_len(nrow(log_tail)))
  index <- 1L + pmin(ncol(log_tail) - 1L, pmax(0, floor(rows[[1L]])))
  ans <- log_tail[cbind(rows[[2L]], index)]
  if (log.p) ans else exp(ans)
}

.ordinal_ratio_quantile <- function(p, distribution, log.p, lower.tail) {
  log_tail <- if (lower.tail) distribution$log_cdf else distribution$log_survival
  rows <- .ocat_recycle(p, seq_len(nrow(log_tail)))
  p <- rows[[1L]]
  invalid <- if (log.p) p > 0 else p < 0 | p > 1
  if (any(invalid, na.rm = TRUE)) warning("NaNs produced", call. = FALSE)
  p[which(invalid)] <- NaN
  R <- ncol(log_tail) - 1L
  curve <- log_tail[rows[[2L]], seq.int(2L, R), drop = FALSE]
  if (!log.p) curve <- exp(curve)
  ans <- 1L + rowSums(if (lower.tail) curve < p else curve > p)
  low <- if (log.p) -Inf else 0
  high <- if (log.p) 0 else 1
  min_p <- if (lower.tail) low else high
  max_p <- if (lower.tail) high else low
  ans[which(p == min_p)] <- 1L
  ans[which(p == max_p)] <- R
  ans[is.na(log_tail[rows[[2L]], 1L])] <- NA_real_
  ans[is.na(p)] <- p[is.na(p)]
  ans
}

.ordinal_ratio_observed_log_prob <- function(y, log_prob) {
  values <- .ocat_recycle(y, seq_len(nrow(log_prob)))
  y <- values[[1L]]
  ans <- rep(-Inf, length(y))
  ok <- which(is.finite(y) & y >= 1L & y <= ncol(log_prob) & y == floor(y))
  ans[ok] <- log_prob[cbind(values[[2L]][ok], y[ok])]
  ans[is.na(y)] <- y[is.na(y)]
  ans
}

.ordinal_ratio_diagnostics <- function(family) {
  # Use the same distribution fields independently of the fitted model state.
  spec <- family[c("R", "nlp", "ordinal.link", "ratio", "discrimination")]
  distribution <- function(mu, tails = FALSE) {
    eta <- .ordinal_ratio_prediction_matrix(mu, spec)
    .ordinal_ratio_distribution(eta, spec, tails = tails)
  }
  family$probabilities <- function(mu, log.p = FALSE) {
    out <- distribution(mu)$log_prob
    if (log.p) out else exp(out)
  }
  family$cdf <- function(q, mu, wt = 1, scale = 1, lower.tail = TRUE, log.p = FALSE,
                         logp = log.p) {
    .ordinal_ratio_cdf(q, distribution(mu, tails = TRUE), logp, lower.tail)
  }
  family$qf <- function(p, mu, wt = 1, scale = 1, lower.tail = TRUE, log.p = FALSE) {
    .ordinal_ratio_quantile(p, distribution(mu, tails = TRUE), log.p, lower.tail)
  }
  family$rd <- function(mu, wt = 1, scale = 1) {
    .ordinal_ratio_quantile(stats::runif(NROW(mu)), distribution(mu, tails = TRUE), FALSE, TRUE)
  }
  family$predict <- function(family, se = FALSE, eta = NULL, y = NULL, X = NULL,
                             beta = NULL, off = NULL, Vb = NULL) {
    # The direct-eta path supplies the identity-scale parameters used for
    # response simulation. Model-matrix predictions return category probabilities.
    if (!is.null(eta)) return(list(fit = .ordinal_ratio_prediction_matrix(eta, family)))
    X <- .ordinal_ratio_design(X)
    eta <- .ordinal_ratio_eta(X, beta, off)
    log_prob <- distribution(eta)$log_prob
    prob <- exp(log_prob)
    if (!se) return(list(fit = prob))
    jj <- attr(X, "lpi")
    se.fit <- prob
    for (j in seq_len(ncol(prob))) {
      rows <- which(is.finite(log_prob[, j]))
      score <- .ordinal_ratio_derivatives(rep.int(j, length(rows)), eta[rows, , drop = FALSE],
                                          1, family, order = 1L)$l1
      dp <- matrix(0, nrow(eta), ncol(eta))
      dp[rows, ] <- sign(score) * exp(log_prob[rows, j] + log(abs(score)))
      dp[is.na(log_prob[, j]), ] <- NA_real_
      gradient <- matrix(0, nrow(X), ncol(X))
      for (k in seq_along(jj)) {
        cols <- jj[[k]]
        gradient[, cols] <- gradient[, cols, drop = FALSE] + dp[, k] * X[, cols, drop = FALSE]
      }
      se.fit[, j] <- sqrt(pmax(0, rowSums((gradient %*% Vb) * gradient)))
    }
    list(fit = prob, se.fit = se.fit)
  }
  factory <- function(mu, wt, scale, y, eta) {
    dist <- distribution(if (is.null(eta)) mu else eta, tails = TRUE)
    prob <- exp(dist$log_prob)
    categories <- seq_len(ncol(prob))
    mean <- drop(prob %*% categories)
    variance <- rowSums(prob * (col(prob) - mean)^2)
    wt <- .ordinal_ratio_weight(wt, nrow(prob))
    cdf <- function(q, log_p = FALSE, lower_tail = TRUE) {
      .ordinal_ratio_cdf(q, dist, log_p, lower_tail)
    }
    qf <- function(p, log_p = FALSE, lower_tail = TRUE) {
      .ordinal_ratio_quantile(p, dist, log_p, lower_tail)
    }
    log_lik <- function(y) {
      ans <- .ordinal_ratio_observed_log_prob(y, dist$log_prob) * wt
      ans[wt == 0] <- 0
      ans
    }
    residuals <- function(y, type) {
      error <- y - mean
      if (type == "response") return(error)
      if (type == "pearson") {
        ans <- sqrt(wt) * error / sqrt(variance)
        ans[which(wt == 0 | (error == 0 & variance == 0))] <- 0
        return(ans)
      }
      sign <- ifelse(y < qf(0.5), -1, 1)
      sign * sqrt(-2 * log_lik(y))
    }
    list(mean = mean, variance = variance, continuous = FALSE,
         cdf = cdf, qf = qf,
         cdf_left = function(q, log_p = FALSE, lower_tail = TRUE) {
           cdf(ceiling(q) - 1, log_p, lower_tail)
         },
         rd = function() qf(stats::runif(nrow(prob))),
         log_lik = log_lik, diagnostic_residuals = residuals)
  }
  family$gratia_diagnostics <- factory
  family$residuals <- function(object, type = c("deviance", "pearson", "response")) {
    type <- match.arg(type)
    # Identity links. The NCV jackknife updates only fitted.values.
    diagnostics <- factory(object$fitted.values, object$prior.weights, object$sig2,
                           object$y, eta = NULL)
    diagnostics$diagnostic_residuals(object$y, type)
  }
  family
}
