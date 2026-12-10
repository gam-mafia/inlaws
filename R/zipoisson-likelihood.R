.zip_zero_log_mass <- function(lambda, log_pi, log_count) {
  # Use the complement near one and add the component masses near zero.
  positive <- exp(log_count) * -expm1(-lambda)
  out <- log1p(-positive)
  small <- which(positive > .5)
  out[small] <- .gpoisson_logadd(log_pi[small], log_count[small] - lambda[small])
  out
}

.zip_derivatives <- function(y, eta, order = 0L) {
  u <- eta[, 1L]
  v <- eta[, 2L]
  lambda <- exp(u)
  log_pi <- stats::plogis(v, log.p = TRUE)
  log_count <- stats::plogis(v, lower.tail = FALSE, log.p = TRUE)
  zero <- which(y == 0)
  l0 <- stats::dpois(y, lambda, log = TRUE) + log_count
  l0[zero] <- .zip_zero_log_mass(lambda[zero], log_pi[zero], log_count[zero])
  # Keep the log mean when its exponential loses precision or underflows.
  tiny <- which(y > 0 & lambda < .Machine$double.xmin)
  l0[tiny] <- y[tiny] * u[tiny] - lambda[tiny] - lgamma(y[tiny] + 1) + log_count[tiny]
  out <- list(l0 = l0)
  if (order == 0L) return(out)

  # Given Y=0 the structural-zero logit becomes v + lambda. The log mass
  # splits into softplus(v + lambda) - softplus(v) - lambda. Differentiate
  # that identity, using the posterior sampling-zero probability for the
  # pure u score and the posterior minus prior structural probability for v.
  updated <- v[zero] + lambda[zero]
  log_structural <- stats::plogis(updated, log.p = TRUE)
  log_sampling <- stats::plogis(updated, lower.tail = FALSE, log.p = TRUE)
  u_score <- -lambda
  u_score[zero] <- -exp(u[zero] + log_sampling)
  # The difference equals posterior pi times prior (1 - pi) times P(Pois > 0).
  delta <- exp(log_structural + log_count[zero]) * -expm1(-lambda[zero])
  v_score <- -exp(log_pi)
  v_score[zero] <- delta
  out$l1 <- cbind(y + u_score, v_score)
  if (order == 1L) return(out)

  # Derivatives are packed in mgcv order, starting with each pure u term.
  # Combine powers of lambda with the posterior curvature on the log scale.
  log_curvature <- log_structural + log_sampling
  scaled_curvature <- function(power, factor = 1) {
    sign(factor) * exp(log_curvature + power * u[zero] + log(abs(factor)))
  }
  prior_curvature <- exp(log_pi + log_count)
  prior_tilt <- -tanh(v / 2)
  posterior_tilt <- -tanh(updated / 2)
  c1 <- scaled_curvature(1)
  c2 <- scaled_curvature(2)
  uv <- numeric(length(y))
  uu <- u_score
  vv <- -prior_curvature
  uu[zero] <- uu[zero] + c2
  uv[zero] <- c1
  vv[zero] <- delta * (prior_tilt[zero] - delta)
  out$l2 <- cbind(uu, uv, vv)
  if (order == 2L) return(out)

  t1 <- scaled_curvature(1, posterior_tilt)
  t2 <- scaled_curvature(2, posterior_tilt)
  t3 <- scaled_curvature(3, posterior_tilt)
  uuu <- u_score
  uuv <- uvv <- numeric(length(y))
  vvv <- -prior_curvature * prior_tilt
  uuu[zero] <- uuu[zero] + 3 * c2 + t3
  uuv[zero] <- c1 + t2
  uvv[zero] <- t1
  tilt <- prior_tilt[zero]
  vvv[zero] <- delta * (tilt * (tilt - 3 * delta) - 2 * prior_curvature[zero] + 2 * delta^2)
  out$l3 <- cbind(uuu, uuv, uvv, vvv)
  if (order == 3L) return(out)

  posterior_curvature <- exp(log_curvature)
  fourth_factor <- 1 - 6 * posterior_curvature
  uuuu <- u_score
  uuuv <- uuvv <- uvvv <- numeric(length(y))
  vvvv <- -prior_curvature * (1 - 6 * prior_curvature)
  uuuu[zero] <- uuuu[zero] + 7 * c2 + 6 * t3 + scaled_curvature(4, fourth_factor)
  uuuv[zero] <- c1 + 3 * t2 + scaled_curvature(3, fourth_factor)
  uuvv[zero] <- t1 + scaled_curvature(2, fourth_factor)
  uvvv[zero] <- scaled_curvature(1, fourth_factor)
  vvvv[zero] <- vv[zero] * (1 - 6 * (posterior_curvature + prior_curvature[zero]))
  out$l4 <- cbind(uuuu, uuuv, uuvv, uvvv, vvvv)
  out
}
