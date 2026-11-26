.von_mises_wrap <- function(x) {
  outside <- which(is.finite(x) & (x < -pi | x >= pi))
  large <- abs(x[outside]) > 2^20
  ordinary <- outside[!large]
  z <- x[ordinary] %% (2 * pi)
  x[ordinary] <- z - (z >= pi) * (2 * pi)
  # The trigonometric functions reduce large arguments more accurately
  # than floating-point remainder by a rounded value of 2*pi.
  large <- outside[large]
  x[large] <- atan2(sin(x[large]), cos(x[large]))
  x[which(x == pi)] <- -pi
  x
}

.von_mises_radians <- function(y, period) {
  if (is.null(period) || period == 2 * pi) return(.von_mises_wrap(y))

  # Reduce in the input units before converting, keeping small signed angles.
  outside <- which(abs(y) >= period)
  magnitude <- abs(y[outside])
  large <- which(magnitude / 2^16 > period)
  # At extreme ratios %% can lose precision or overflow its quotient. Use
  # power-of-two multiples of the period to keep each quotient bounded.
  magnitude[large] <- vapply(magnitude[large], function(x) {
    block <- period
    while (block < x / 2^16) block <- block * 2^16
    while (block > period) {
      x <- x %% block
      block <- block / 2^16
    }
    x
  }, numeric(1))
  y[outside] <- sign(y[outside]) * (magnitude %% period)
  above <- which(y > period / 2)
  below <- which(y < -period / 2)
  y[above] <- y[above] - period
  y[below] <- y[below] + period
  turns <- y / period
  angle <- turns * (2 * pi)
  if (period > 1) {
    # Scale directly where the intermediate number of turns can underflow.
    tiny <- abs(turns) < .Machine$double.xmin & y != 0
    angle[tiny] <- y[tiny] * ((2 * pi) / period)
  }
  .von_mises_wrap(angle)
}

.von_mises_location <- function(eta, link) {
  .von_mises_wrap(if (link == "tan_half") 2 * atan(eta) else eta)
}

.von_mises_difference <- function(y, mu) {
  y <- .von_mises_wrap(y)
  mu <- .von_mises_wrap(mu)
  delta <- y - mu
  above <- which(delta >= pi)
  below <- which(delta < -pi)
  # Subtract the deviations from the branch endpoints separately, so
  # angles straddling the cut retain small angular differences.
  if (length(above) || length(below)) {
    y <- rep_len(y, length(delta))
    mu <- rep_len(mu, length(delta))
    delta[above] <- (y[above] - pi) - (mu[above] + pi)
    delta[below] <- (y[below] + pi) - (mu[below] - pi)
    delta <- .von_mises_wrap(delta)
  }
  delta
}

.von_mises_loss <- function(delta, kappa) {
  2 * (sqrt(kappa) * sin(delta / 2))^2
}

# For S(x) = 1 + sum(a[j] * x^j), recover the coefficients of
# log S by matching terms in S' = S * (log S)'.
.von_mises_log_series <- function(a) {
  b <- a
  for (j in seq_along(a)[-1L]) {
    i <- seq_len(j - 1L)
    b[j] <- a[j] - sum(i * b[i] * a[j - i]) / j
  }
  b
}

# Taylor series of I0(k) in k^2 and large-argument series of exp(-k) I0(k)
# after factoring out 1/sqrt(2*pi*k) (DLMF 10.40.1).
.von_mises_small_kappa <- 1 / 8
.von_mises_large_kappa <- 22
.von_mises_small_series <- .von_mises_log_series(cumprod(1 / (4 * (1:8)^2)))
.von_mises_large_series <- .von_mises_log_series(cumprod((2 * (1:24) - 1)^2 / (8 * (1:24))))

.von_mises_polynomial <- function(x, coefficients) {
  ans <- numeric(length(x))
  for (coefficient in rev(coefficients)) ans <- coefficient + x * ans
  ans
}

# Value and derivatives of log I0(k), optionally subtracting k. Derivatives
# are in theta = log(k), so power series terms are differentiated by
# multiplication by their power in k.
.von_mises_normalizer <- function(kappa, order = 0L, scaled = TRUE) {
  scaled <- rep_len(scaled, length(kappa))
  out <- matrix(NA_real_, length(kappa), order + 1L)
  small <- which(kappa < .von_mises_small_kappa)
  large <- which(kappa >= .von_mises_large_kappa)
  middle <- which(kappa >= .von_mises_small_kappa & kappa < .von_mises_large_kappa)
  if (length(small)) {
    k <- kappa[small]
    offset <- ifelse(scaled[small], k, 0)
    power <- 2 * seq_along(.von_mises_small_series)
    k2 <- k^2
    for (j in 0:order)
      out[small, j + 1L] <- k2 *
        .von_mises_polynomial(k2, .von_mises_small_series * power^j) - offset
  }
  if (length(middle)) {
    k <- kappa[middle]
    i0 <- besselI(k, 0, expon.scaled = TRUE)
    out[middle, 1L] <- log(i0) + ifelse(scaled[middle], 0, k)
    if (order > 0L) {
      # The Bessel differential equation gives D^2 log I0(k) = k^2 - p^2,
      # where D = k*d/dk and p = D log I0(k) = k*I1(k)/I0(k).
      k2 <- k^2
      p <- k * (besselI(k, 1, expon.scaled = TRUE) / i0)
      d2 <- k2 - p^2
      d3 <- 2 * (k2 - p * d2)
      d4 <- 4 * k2 - 2 * (d2^2 + p * d3)
      out[middle, seq_len(order) + 1L] <-
        cbind(p, d2, d3, d4)[, seq_len(order), drop = FALSE] - ifelse(scaled[middle], k, 0)
    }
  }
  if (length(large)) {
    k <- kappa[large]
    offset <- ifelse(scaled[large], 0, k)
    power <- -seq_along(.von_mises_large_series)
    u <- 1 / k
    for (j in 0:order) {
      leading <- switch(j + 1L, -(log(2 * pi) + log(k)) / 2, -0.5, 0, 0, 0)
      out[large, j + 1L] <- leading + u *
        .von_mises_polynomial(u, .von_mises_large_series * power^j) + offset
    }
  }
  out
}

.von_mises_log_i0_scaled <- function(kappa) {
  .von_mises_normalizer(kappa)[, 1L]
}

.von_mises_resultant <- function(kappa, complement = FALSE) {
  out <- rep(NA_real_, length(kappa))
  small <- which(kappa < .von_mises_small_kappa)
  large <- which(kappa >= .von_mises_large_kappa)
  middle <- which(kappa >= .von_mises_small_kappa & kappa < .von_mises_large_kappa)
  j <- seq_along(.von_mises_small_series)
  out[small] <- kappa[small] *
    .von_mises_polynomial(kappa[small]^2, (2 * j) * .von_mises_small_series)
  out[middle] <- besselI(kappa[middle], 1, expon.scaled = TRUE) /
    besselI(kappa[middle], 0, expon.scaled = TRUE)
  one_minus_a <- -.von_mises_normalizer(kappa[large], 1L)[, 2L] / kappa[large]
  if (complement) {
    out <- 1 - out
    out[large] <- one_minus_a
  } else {
    out[large] <- 1 - one_minus_a
  }
  out
}

.von_mises_concentration <- function(delta, kappa, order = 0L, cosine = cos(delta)) {
  scaled <- kappa >= 1
  i <- which(scaled)
  leading <- kappa * cosine
  leading[i] <- -.von_mises_loss(delta[i], kappa[i])
  out <- leading - .von_mises_normalizer(kappa, order, scaled)
  out[, 1L] <- out[, 1L] - log(2 * pi)
  out
}

.von_mises_log_density <- function(y, mu, kappa) {
  delta <- .von_mises_difference(y, mu)
  .von_mises_concentration(delta, rep_len(kappa, length(delta)))[, 1L]
}

# Raw predictor derivatives packed by total degree, with decreasing
# location order within degree. Every mixed derivative is the corresponding
# location derivative because kappa = exp(theta).
.von_mises_eval <- function(y, eta, theta, order = 0L, link = "tan_half") {
  eta <- rep_len(eta, length(y))
  kappa <- exp(rep_len(theta, length(y)))
  delta <- .von_mises_difference(y, .von_mises_location(eta, link))
  if (link == "tan_half") {
    # Relative to the cut, mu is -2*atan(1/eta). This retains offsets
    # from +/-pi that are too small to represent in the location itself.
    i <- which(abs(eta) > 1)
    delta[i] <- .von_mises_wrap(.von_mises_difference(y[i], -pi) + 2 * atan(1 / eta[i]))
  }
  cosine <- cos(delta)
  concentration <- .von_mises_concentration(delta, kappa, order, cosine)
  out <- matrix(0, length(y), (order + 1L) * (order + 2L) / 2L)
  out[, 1L] <- concentration[, 1L]
  if (order == 0L) return(out)

  sine <- sin(delta)
  sine[which(delta == -pi)] <- 0
  if (link == "identity") {
    location <- kappa * cbind(sine, -cosine, -sine, cosine)
  } else {
    # Form z = 1/(1 + eta^2) and r = eta*z without large powers of eta.
    t <- 1 / pmax(1, abs(eta))
    v <- eta * t
    denom <- t^2 + v^2
    z <- t^2 / denom
    r <- v * t / denom
    a <- 2 * z
    # Scale the first inverse-link derivative before multiplying by
    # the remaining factors, which have moderate magnitude.
    ka <- (kappa * t) * (2 * t / denom)
    b <- -2 * r
    c <- 2 * (3 * r^2 - z^2)
    d <- 24 * r * (z^2 - r^2)
    location <- ka * cbind(
      sine,
      -cosine * a + sine * b,
      -sine * a^2 - 3 * cosine * a * b + sine * c,
      cosine * a^3 - 6 * sine * a^2 * b - 3 * cosine * a * b^2 -
        4 * cosine * a * c + sine * d
    )
  }
  for (j in seq_len(order)) {
    cols <- j * (j + 1L) / 2L + seq_len(j + 1L)
    out[, cols[seq_len(j)]] <- location[, j:1L, drop = FALSE]
    out[, cols[j + 1L]] <- concentration[, j + 1L]
  }
  out
}
