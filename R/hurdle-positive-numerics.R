# The hurdle likelihood separates into a Bernoulli term for all observations
# and a positive density term for positive observations. Derivatives that mix
# the gate with either positive-response predictor are therefore zero.
.hurdle_positive_derivatives <- function(y, eta, w, distribution, order) {
  n <- length(y)
  w <- rep_len(if (is.null(w)) 1 else w, n)
  active <- which(w > 0)
  positive <- active[y[active] > 0]
  zero <- y[active] == 0
  gate <- eta[active, 3L]
  gate_ll <- stats::plogis(ifelse(zero, gate, -gate), log.p = TRUE)
  l0 <- numeric(n)
  l0[active] <- w[active] * gate_ll

  if (length(positive)) {
    density <- .hurdle_positive_density(y[positive], eta[positive, 1L],
      eta[positive, 2L], distribution, order)
    l0[positive] <- l0[positive] + w[positive] * density[[1L]]
  }
  result <- list(l0 = l0)
  if (!order) return(result)

  # Evaluating both tails keeps a small derivative even when the other tail
  # rounds to one. The kth gate derivative occupies the last packed column.
  p0 <- stats::plogis(gate)
  ppos <- stats::plogis(-gate)
  product <- p0 * ppos
  gate_derivatives <- list(ifelse(zero, ppos, -p0), -product,
                           -product * (ppos - p0),
                           -product * (1 - 6 * product))

  for (k in seq_len(order)) {
    packed <- matrix(0, n, (k + 1L) * (k + 2L) / 2L)
    packed[active, ncol(packed)] <- w[active] * gate_derivatives[[k]]
    if (length(positive)) {
      # In mgcv's ordering, derivatives that exclude the third predictor
      # occupy columns 1, 2, 4, 7, ... in each packed derivative matrix.
      packed[positive, 1L + cumsum(0:k)] <-
        density[[k + 1L]] * w[positive]
    }
    result[[paste0("l", k)]] <- packed
  }
  result
}

# List of the density and packed bivariate derivatives, ordered by increasing
# exponent of the log dispersion predictor at each derivative order.
.hurdle_positive_density <- function(y, log_mean, log_dispersion, distribution,
                                     order) {
  if (distribution == "gamma") {
    return(.hurdle_gamma_density(y, log_mean, log_dispersion, order))
  }
  .hurdle_lognormal_density(y, log_mean, log_dispersion, order)
}

.hurdle_lognormal_density <- function(y, log_mean, log_sigma, order) {
  log_y <- log(y)
  sigma <- exp(log_sigma)
  scaled_delta <- (log_y - log_mean) / sigma
  half_sigma <- sigma/2
  z <- scaled_delta + half_sigma
  result <- list(-log_y - log_sigma - log(2*pi)/2 - (z/2)*z)

  # Expanding the squared residual gives pure log-scale powers and a
  # log-mean score with a constant 1/2. Computing the latter directly keeps
  # the correction when sigma is small and log(y) is close to log(mean).
  for (k in seq_len(order)) {
    deriv <- matrix(0, length(y), k + 1L)
    deriv[, k] <- (-2)^(k - 1L) * scaled_delta/sigma + (k == 1L)/2
    if (k >= 2L) {
      deriv[, k - 1L] <- -(-2)^(k - 2L) * (1/sigma)^2
    }
    scale_term <- if (k %% 2L) {
      (scaled_delta - half_sigma) * z
    } else {
      -(scaled_delta^2 + half_sigma^2)
    }
    deriv[, k + 1L] <- 2^(k - 1L) * scale_term - (k == 1L)
    result[[k + 1L]] <- deriv
  }
  result
}

# Half the positive Gamma deviance, where delta = log(y) - log(mean).
.hurdle_gamma_loss <- function(delta, log_shape) {
  log_loss <- rep(NA_real_, length(delta))
  small <- which(abs(delta) < 1/64)
  d <- delta[small]
  correction <- d * (1/3 + d * (1/12 + d * (1/60 +
    d * (1/360 + d * (1/2520 + d/20160)))))
  log_loss[small] <- 2 * log(abs(d)) - log(2) + log1p(correction)
  middle <- which(abs(delta) >= 1/64 & delta <= 1)
  d <- delta[middle]
  log_loss[middle] <- log(expm1(d) - d)
  large <- which(delta > 1)
  d <- delta[large]
  log_loss[large] <- d + log1p(-(1 + d) * exp(-d))
  exp(log_shape + log_loss)
}

.hurdle_gamma_density <- function(y, log_mean, log_dispersion, order) {
  log_y <- log(y)
  delta <- log_y - log_mean
  log_shape <- -log_dispersion
  loss <- .hurdle_gamma_loss(delta, log_shape)
  norm <- .hurdle_gamma_normalizer(log_shape, order)
  result <- list(norm[, 1L] - loss - log_y)
  if (!order) return(result)

  # The first log-mean derivative contains exp(delta) - 1. For higher
  # log-mean derivatives the exp(delta) term remains, with alternating signs.
  log_difference <- log(abs(expm1(pmin(delta, 1))))
  large <- which(delta > 1)
  d <- delta[large]
  log_difference[large] <- d + log1p(-exp(-d))
  mean_score <- sign(delta) * exp(log_shape + log_difference)
  mean_curvature <- exp(log_shape + delta)
  for (k in seq_len(order)) {
    deriv <- matrix((-1)^(k + 1L) * mean_curvature, length(y), k + 1L)
    deriv[, k] <- (-1)^(k - 1L) * mean_score
    deriv[, k + 1L] <- norm[, k + 1L] - (-1)^k * loss
    result[[k + 1L]] <- deriv
  }
  result
}

# Gamma log normalizer shape * (log(shape) - 1) - lgamma(shape) and
# derivatives on the log dispersion scale. A shifted gamma avoids singular
# polygamma evaluations at small shape, and Stirling's series avoids
# subtracting nearly equal terms at large shape.
.hurdle_gamma_normalizer <- function(log_shape, order) {
  out <- matrix(NA_real_, length(log_shape), order + 1L)
  small <- which(log_shape < log(16))
  log_k <- log_shape[small]
  k <- exp(log_k)
  out[small, 1L] <- k * (log_k - 1) + log_k - lgamma(k + 1)

  large <- which(log_shape >= log(16))
  log_k_large <- log_shape[large]
  powers <- 2L * seq_along(.gen_gamma_stirling) - 1L
  correction <- sweep(exp(-outer(log_k_large, powers)), 2L, .gen_gamma_stirling, `*`)
  out[large, 1L] <- (log_k_large - log(2*pi))/2 - rowSums(correction)

  # Stirling numbers of the second kind for (shape * d/dshape)^j.
  stirling <- list(1, c(1, 1), c(1, 3, 1), c(1, 7, 6, 1))
  for (j in seq_len(order)) {
    gamma_deriv <- numeric(length(k))
    for (i in seq_len(j)) {
      gamma_deriv <- gamma_deriv + stirling[[j]][i] * k^i * psigamma(k + 1, i - 1L)
    }
    out[small, j + 1L] <- (-1)^j * (k * (log_k + j - 1) - gamma_deriv) - (j == 1L)
    out[large, j + 1L] <- -(j == 1L)/2 - drop(correction %*% powers^j)
  }
  out
}
