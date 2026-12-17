# Log sinc(pi*x) and its derivatives. The small-x series avoids subtracting
# singular terms in the derivatives; upper-bound evaluation uses 1-s instead.
.llog_sinc <- function(x, order = 0L) {
  ans <- vector("list", order + 1L)
  small <- x < 0.05
  ans[[1]] <- log(sinpi(x)/(pi*x))
  if (order >= 1L) ans[[2]] <- pi*cospi(x)/sinpi(x) - 1/x
  if (order >= 2L) ans[[3]] <- -pi^2/sinpi(x)^2 + 1/x^2
  if (order >= 3L) ans[[4]] <- 2*pi^3*cospi(x)/sinpi(x)^3 - 2/x^3
  if (order >= 4L) ans[[5]] <- -2*pi^4*(1 + 2*cospi(x)^2)/sinpi(x)^4 + 6/x^4
  # log(sin(a)/a) = -sum zeta(2k)/(k*pi^(2k)) * a^(2k).
  coefficients <- c(-pi^2/6, -pi^4/180, -pi^6/2835,
                    -pi^8/37800, -pi^10/467775, -691*pi^12/3831077250)
  if (any(small)) for (d in 0:order) {
    v <- numeric(sum(small))
    for (k in seq_along(coefficients)) if (2*k >= d)
      v <- v + coefficients[k]*factorial(2*k)/factorial(2*k-d)*x[small]^(2*k-d)
    ans[[d+1L]][small] <- v
  }
  ans
}

.llog_correction <- function(s) {
  upper <- s > 0.5
  ans <- .llog_sinc(pmin(s, 1-s))[[1]]
  ans[upper] <- ans[upper] + log1p(-s[upper]) - log(s[upper])
  ans
}

.llog_response <- function(y) {
  if (!is.numeric(y) || !is.null(dim(y)) || any(!is.finite(y) | y <= 0))
    stop("log-logistic families require a finite positive numeric response vector")
  y
}

.llog_variance <- function(mu, s) {
  s <- rep_len(s, length(mu))
  v <- rep(Inf, length(mu))
  ok <- s < 0.5
  a <- pi*s[ok]
  f <- tan(a)/a - 1
  small <- a < 0.01
  f[small] <- a[small]^2*(1/3 + a[small]^2*(2/15 + a[small]^2*(17/315 + a[small]^2*62/2835)))
  v[ok] <- mu[ok]^2*f
  v
}

# Log of the scale on the logit link, evaluated without rounding plogis()
# to zero or one in the tails.
.llog_log_scale <- function(theta) {
  pmin(theta, 0) - log1p(exp(-abs(theta)))
}

# Shared analytic Taylor evaluator, in (mu, logit(s)) or (log(mu), logit(s)).
# Coefficients are derivatives divided by factorials.
.llog_eval <- function(y, mu, theta, order = 0L, predictor = FALSE) {
  n <- length(y)
  mu <- rep_len(mu, n)
  j <- .clnormal_jets(order, order)
  C <- j$constant

  # Deviance and line searches only need values. Preserve the small argument
  # of sin(pi*s) at either boundary and evaluate a global scale just once.
  if (!order) {
    if (length(theta) != 1L) theta <- rep_len(theta, n)
    log_y <- log(y)
    log_s <- .llog_log_scale(theta)
    correction <- .llog_sinc(exp(.llog_log_scale(-abs(theta))))[[1L]]
    correction <- correction - pmax(theta, 0)
    location <- (if (predictor) mu else log(mu)) + correction
    z <- (log_y - location) * exp(-log_s)
    ell <- stats::dlogis(z, log = TRUE) - log_s - log_y
    sat <- -log_s - (log(4) + log_y)
    return(list(ell = C(ell), sat = C(sat), powers = j$powers))
  }

  theta <- rep_len(theta, n)
  # Mean and logit scale enter separately until z is formed. Their pure
  # derivatives can go straight into the corresponding Taylor columns.
  mean_cols <- which(j$powers[, 2] == 0)
  scale_cols <- which(j$powers[, 1] == 0)
  log_mu <- C(if (predictor) mu else log(mu))
  if (predictor) {
    log_mu[, mean_cols[2]] <- 1
  } else {
    for (k in seq_len(order)) {
      log_mu[, mean_cols[k + 1L]] <- (-1)^(k - 1) / (k * mu^k)
    }
  }
  p <- stats::plogis(theta)
  q <- stats::plogis(-theta)
  ds <- list(q, -p * q, p * q * (p - q), -p * q * (1 - 6 * p * q))
  log_s <- C(.llog_log_scale(theta))
  for (k in seq_len(order)) {
    log_s[, scale_cols[k + 1L]] <- ds[[k]] / factorial(k)
  }

  # sin(pi*s) = sin(pi*(1-s)). Above s = 1/2 use log(1-s) = log(s) - theta.
  # Only the value and first derivative differ from log(s).
  upper <- theta > 0
  log_v <- log_s
  log_v[upper, 1] <- .llog_log_scale(-theta[upper])
  log_v[upper, scale_cols[2]] <- -p[upper]
  v <- j$exp(log_v)
  ds <- .llog_sinc(v[, 1], order)
  correction <- j$compose(v, lapply(0:order, function(k) ds[[k + 1L]] / factorial(k)))
  correction[upper, 1] <- correction[upper, 1] - theta[upper]
  correction[upper, scale_cols[2]] <- correction[upper, scale_cols[2]] - 1

  log_y <- C(log(y))
  z <- j$multiply(log_y - (log_mu + correction), j$exp(-log_s))
  p <- stats::plogis(z[, 1])
  q <- stats::plogis(-z[, 1])
  ds <- list(
    stats::dlogis(z[, 1], log = TRUE),
    q - p,
    -2 * p * q,
    -2 * p * q * (q - p),
    -2 * p * q * (1 - 6 * p * q)
  )
  density <- j$compose(z, lapply(0:order, function(k) ds[[k + 1L]] / factorial(k)))
  list(
    ell = density - log_s - log_y,
    sat = -log_s - C(log(4) + log(y)),
    powers = j$powers
  )
}

.llog_parameters <- function(mu, s = NULL) {
  if (is.null(s)) {
    if (!is.matrix(mu) || ncol(mu) != 2L)
      stop("mu must be a two-column matrix containing mean and scale")
    s <- mu[, 2]; mu <- mu[, 1]
  }
  if (!is.numeric(mu) || !is.numeric(s) || any(!is.finite(mu) | mu <= 0) ||
      any(!is.finite(s) | s <= 0 | s >= 1))
    stop("mean must be positive and finite and scale must lie strictly between zero and one")
  list(location = log(mu) + .llog_correction(s), s = s, n = length(mu))
}
.llog_random <- function(mu, s = NULL) {
  p <- .llog_parameters(mu, s)
  exp(stats::rlogis(p$n, p$location, p$s))
}
.llog_quantile <- function(p, mu, s = NULL, lower.tail = TRUE, log.p = FALSE) {
  par <- .llog_parameters(mu, s)
  exp(stats::qlogis(p, par$location, par$s, lower.tail = lower.tail, log.p = log.p))
}
.llog_cdf <- function(q, mu, s = NULL, logp = FALSE, lower.tail = TRUE) {
  par <- .llog_parameters(mu, s)
  # Negative arguments are outside the support, just like zero.
  stats::plogis(log(pmax(q, 0)), par$location, par$s, log.p = logp, lower.tail = lower.tail)
}
