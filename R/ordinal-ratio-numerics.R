# Log probability of one reached stage, followed by derivatives in z.
.ordinal_ratio_stage <- function(z, upper, link, order = 0L) {
  upper <- rep_len(upper, length(z))
  if (link %in% c("cloglog", "loglog")) {
    reflected <- link == "loglog"
    if (reflected) {
      z <- -z
      upper <- !upper
    }
    out <- .ordinal_ratio_cloglog(z, upper, order)
    if (reflected && order >= 1L) out[, 2L] <- -out[, 2L]
    if (reflected && order >= 3L) out[, 4L] <- -out[, 4L]
    return(out)
  }

  # Reflect symmetric links so both tails use the same formulas.
  direction <- ifelse(upper, -1, 1)
  x <- direction * z
  out <- switch(link,
    logit = .ordinal_ratio_logit(x, order),
    probit = .ordinal_ratio_probit(x, order),
    cauchit = .ordinal_ratio_cauchit(x, order))
  if (order >= 1L) out[, 2L] <- direction * out[, 2L]
  if (order >= 3L) out[, 4L] <- direction * out[, 4L]
  out
}

.ordinal_ratio_logit <- function(x, order) {
  out <- matrix(0, length(x), order + 1L)
  out[, 1L] <- stats::plogis(x, log.p = TRUE)
  if (order == 0L) return(out)
  p <- exp(out[, 1L])
  q <- exp(stats::plogis(-x, log.p = TRUE))
  pq <- p * q
  out[, 2L] <- q
  if (order >= 2L) out[, 3L] <- -pq
  if (order >= 3L) out[, 4L] <- pq * (p - q)
  if (order >= 4L) out[, 5L] <- -pq * (1 - 6 * pq)
  out
}

# Convert derivatives of a positive probability divided by its value to
# derivatives of its log. The zeroth-order log probability is computed separately.
.ordinal_ratio_log_derivatives <- function(r, order) {
  out <- do.call(cbind, r)
  a <- r[[1L]]
  if (order >= 2L) {
    b <- r[[2L]]
    out[, 2L] <- b - a^2
  }
  if (order >= 3L) {
    c <- r[[3L]]
    out[, 3L] <- c - 3 * a * b + 2 * a^3
  }
  if (order >= 4L) out[, 4L] <- r[[4L]] - 4 * a * c - 3 * b^2 +
    12 * a^2 * b - 6 * a^4
  out
}

.ordinal_ratio_probit <- function(x, order) {
  out <- matrix(0, length(x), order + 1L)
  out[, 1L] <- stats::pnorm(x, log.p = TRUE)
  if (order == 0L) return(out)

  middle <- which(x >= -12 & x <= 40)
  z <- x[middle]
  h <- list(rep_len(1, length(z)), -z, z^2 - 1, z * (3 - z^2))
  half <- exp((stats::dnorm(z, log = TRUE) - out[middle, 1L]) / 2)
  r <- lapply(h[seq_len(order)], function(hk) half * (half * hk))
  out[middle, -1L] <- .ordinal_ratio_log_derivatives(r, order)

  # Differentiate the Mills expansion in the far lower tail. Direct
  # density/CDF ratios lose precision there, particularly at higher orders.
  tail <- which(x < -12)
  if (length(tail)) {
    z <- x[tail]
    inv <- -1 / z
    correction <- vector("list", order)
    value <- rep_len(1, length(z))
    term <- value
    for (m in seq_len(order)) correction[[m]] <- numeric(length(z))
    for (k in seq_len(16L)) {
      term <- -(2 * k - 1) * term * inv^2
      value <- value + term
      derivative <- term
      for (m in seq_len(order)) {
        derivative <- (2 * k + m - 1) * derivative * inv
        correction[[m]] <- correction[[m]] + derivative
      }
    }
    correction <- lapply(correction, `/`, value)
    out[tail, -1L] <- .ordinal_ratio_log_derivatives(correction, order)
    out[tail, 2L] <- out[tail, 2L] - z + inv
    if (order >= 2L) out[tail, 3L] <- out[tail, 3L] - 1 + inv^2
    if (order >= 3L) out[tail, 4L] <- out[tail, 4L] + 2 * inv^3
    if (order >= 4L) out[tail, 5L] <- out[tail, 5L] + 6 * inv^4
  }
  out[is.na(x), ] <- NA_real_
  out
}

.ordinal_ratio_cauchit <- function(x, order) {
  out <- matrix(0, length(x), order + 1L)
  out[, 1L] <- stats::pcauchy(x, log.p = TRUE)
  if (order == 0L) return(out)

  finite <- which(is.finite(x))
  z <- x[finite]
  scale <- pmax(1, abs(z))
  w <- z / scale
  inv <- 1 / scale
  den <- inv^2 + w^2
  v <- w * inv / den
  u <- inv^2 / den
  log_density <- -log(pi) - 2 * log(scale) - log(den)
  h <- list(rep_len(1, length(z)), -2 * v, 8 * v^2 - 2 * u, 24 * v * u - 48 * v^3)
  ratio <- exp(log_density - out[finite, 1L])
  r <- lapply(h[seq_len(order)], function(hk) ratio * hk)
  out[finite, -1L] <- .ordinal_ratio_log_derivatives(r, order)
  out[is.na(x), ] <- NA_real_
  out
}

.ordinal_ratio_cloglog <- function(x, upper, order) {
  out <- matrix(0, length(x), order + 1L)
  t <- exp(x)
  survival <- which(upper)
  out[survival, ] <- -t[survival]

  # At small t, log(1 - exp(-t)) = x + log((1 - exp(-t))/t).
  # The series for the correction also preserves its small derivatives.
  low <- which(!upper & t < 0.125)
  terms <- c(1L, 2L, 4L, 6L, 8L, 10L)
  coefficients <- c(-1/2, 1/24, -1/2880, 1/181440, -1/9676800, 1/479001600)
  powers <- outer(t[low], terms, `^`)
  out[low, 1L] <- x[low] + drop(powers %*% coefficients)
  for (k in seq_len(order))
    out[low, k + 1L] <- (k == 1L) + drop(powers %*% (coefficients * terms^k))

  regular <- which(!upper & t >= 0.125)
  out[regular, 1L] <- .ordbeta_log1mexp(t[regular])
  if (order > 0L) {
    # All derivatives round to zero beyond this point. Factor the density
    # ratio to retain subnormal derivatives before the limit is reached.
    regular <- regular[t[regular] < 1000]
    v <- t[regular]
    half <- exp((x[regular] - v - out[regular, 1L]) / 2)
    h <- list(rep_len(1, length(v)), 1 - v, 1 - v * (3 - v),
              1 - v * (7 - v * (6 - v)))
    r <- lapply(h[seq_len(order)], function(hk) half * (half * hk))
    out[regular, -1L] <- .ordinal_ratio_log_derivatives(r, order)
  }
  out[is.na(x) | is.na(upper), ] <- NA_real_
  out
}
