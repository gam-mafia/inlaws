.mvt_derivatives <- function(y, eta, wt, tri, min.df, order = 0L) {
  D <- ncol(y)
  radial <- function(distance, eta_df, order)
    .mvt_radial(distance, eta_df, D, min.df, order)
  .inlaws_chol_derivatives(y, eta, wt, tri, order,
    shape = 2L * D + 1L, radial = radial)
}

.mvt_logadd <- function(x, y) pmax(x, y) + log1p(exp(-abs(x - y)))

# The gamma recurrence reduces the D-variate normalizer to the univariate
# normalizer (for odd D) and log1p(shift / df) terms. Derivatives are with
# respect to log(df), before applying the shifted exponential link.
.mvt_normalizer <- function(log_df, D, order) {
  pairs <- D %/% 2L
  odd <- D %% 2L
  out <- matrix(0, length(log_df), order + 1L)
  out[, 1L] <- -pairs * log(2 * pi)
  shifts <- 2L * seq_len(pairs) - 2L + odd
  for (shift in shifts[shifts > 0L]) {
    z <- log(shift) - log_df
    out[, 1L] <- out[, 1L] + pmax(z, 0) + log1p(exp(-abs(z)))
    if (order >= 1L) {
      p <- stats::plogis(z)
      out[, 2L] <- out[, 2L] - p
    }
    if (order >= 2L) {
      curvature <- p * stats::plogis(-z)
      out[, 3L] <- out[, 3L] + curvature
    }
    if (order >= 3L) out[, 4L] <- out[, 4L] - curvature * (1 - 2 * p)
  }
  if (!odd) return(out)

  asym <- log_df >= log(40)
  if (any(asym)) {
    coefficients <- .student_t_normalizer_coefficients
    powers <- seq_along(coefficients) - 1L
    inv_df <- exp(-log_df[asym])
    for (k in 0:order) {
      series <- coefficients * (-powers)^k
      val <- series[length(series)]
      for (j in rev(seq_len(length(series) - 1L))) val <- series[j] + inv_df * val
      out[asym, k + 1L] <- out[asym, k + 1L] + val
    }
  }
  if (any(!asym)) {
    half_df <- exp(log_df[!asym]) / 2
    a <- half_df + 0.5
    b <- half_df + 1
    # Gamma(df / 2) = Gamma(1 + df / 2) / (df / 2), including
    # when df itself underflows but its logarithm is representable.
    out[!asym, 1L] <- out[!asym, 1L] + lgamma(a) - lgamma(b) +
      log_df[!asym] / 2 - log(2) - log(pi) / 2
    if (order >= 1L) {
      d1 <- half_df * (digamma(a) - digamma(b))
      out[!asym, 2L] <- out[!asym, 2L] + 0.5 + d1
    }
    if (order >= 2L) {
      d2 <- half_df^2 * (trigamma(a) - trigamma(b))
      out[!asym, 3L] <- out[!asym, 3L] + d1 + d2
    }
    if (order >= 3L) {
      d3 <- half_df^3 * (psigamma(a, 2L) - psigamma(b, 2L))
      out[!asym, 4L] <- out[!asym, 4L] + d1 + 3 * d2 + d3
    }
  }
  out
}

# Compute the radial term and a^k times its kth derivative at fixed
# squared Mahalanobis distance, where a = Q / df. The power series
# avoids cancellation of the derivatives for small a.
.mvt_radial_df <- function(distance, log_df, log_a, D, order) {
  out <- matrix(0, length(distance), order + 1L)
  small <- log_a <= log(0.125)
  if (any(small)) {
    a <- exp(log_a[small])
    r <- distance[small]
    ratio <- rep.int(1, length(a))
    nonzero <- a > 0
    ratio[nonzero] <- log1p(a[nonzero]) / a[nonzero]
    out[small, 1L] <- -r * ratio - (D / 2) * log1p(a)
    if (order) {
      series <- matrix(0, length(a), order)
      powers <- seq_len(order) - 1L
      for (j in 24:1) {
        coefficient <- (-1)^j * (D / (2 * j) - r / (j + 1L))
        falling <- cumprod(j - powers)
        series <- series * a + tcrossprod(coefficient, falling)
      }
      out[small, -1L] <- series * a
    }
  }
  if (any(!small)) {
    z <- log_a[!small]
    half_df <- exp(log_df[!small] - log(2))
    term <- pmax(z, 0) + log1p(exp(-abs(z)))
    half_D <- D / 2
    out[!small, 1L] <- -(half_df + half_D) * term
    if (order >= 1L) {
      p <- stats::plogis(z)
      out[!small, 2L] <- half_df * (term - p) - half_D * p
    }
    if (order >= 2L)
      out[!small, 3L] <- half_df * (p^2 + 2 * (p - term)) + half_D * p^2
    if (order >= 3L)
      out[!small, 4L] <- half_df * (6 * (term - p) - 3 * p^2 - 2 * p^3) - D * p^3
  }
  out
}

# Partial derivatives for the Student-t radial log density in r = Q/2
# and v = log(df - min.df); the caller composes these with the Cholesky
# geometry and adds the scale matrix's inverse log-Jacobian.
.mvt_radial <- function(distance, v, D, min.df, order) {
  log_min <- log(min.df)
  log_df <- .mvt_logadd(v, log_min)
  log_Q <- log(2 * distance)
  radial <- .mvt_radial_df(distance, log_df, log_Q - log_df, D, order)
  normalizer <- .mvt_normalizer(log_df, D, order)
  out <- list(l = radial[, 1L] + normalizer[, 1L])
  if (!order) return(out)

  # The two tails of this logistic transform preserve both the slope
  # of log(df) and one minus that slope near the link's limits.
  f <- stats::plogis(v - log_min)
  g <- stats::plogis(log_min - v)
  a1 <- -f
  log_sum <- .mvt_logadd(log_df, log_Q)
  out$r <- -exp(.mvt_logadd(log_df, log(D)) - log_sum)
  out$v <- radial[, 2L] * a1 + normalizer[, 2L] * f
  if (order >= 2L) {
    a2 <- f * (f - g)
    f2 <- f * g
    inv_sum <- exp(-log_sum)
    slope <- exp(v - log_sum)
    Q_minus_D <- 2 * distance - D
    out$rr <- -2 * out$r * inv_sum
    out$rv <- -Q_minus_D * inv_sum * slope
    out$vv <- radial[, 3L] * a1^2 + radial[, 2L] * a2 +
      normalizer[, 3L] * f^2 + normalizer[, 2L] * f2
  }
  if (order >= 3L) {
    a3 <- f * (6 * f2 - 1)
    out$rrr <- 8 * out$r * inv_sum^2
    out$rrv <- 2 * (1 + 2 * out$r) * inv_sum * slope
    out$rvv <- out$rv * (1 - 2 * slope)
    out$vvv <- radial[, 4L] * a1^3 + 3 * radial[, 3L] * a1 * a2 + radial[, 2L] * a3 +
      normalizer[, 4L] * f^3 + 3 * normalizer[, 3L] * f * f2 +
      normalizer[, 2L] * f2 * (g - f)
  }
  out
}
