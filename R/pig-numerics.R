# Taylor coefficients in (mu, log(theta)), including factorial denominators.
.pig_index <- do.call(rbind, lapply(0:4, function(k) cbind(k:0, 0:k)))
.pig_products <- lapply(seq_len(15L), function(k) {
  ij <- .pig_index[k, ]
  a <- which(.pig_index[, 1] <= ij[1] & .pig_index[, 2] <= ij[2])
  b <- vapply(a, function(j) {
    z <- ij - .pig_index[j, ]
    sum(z) * (sum(z) + 1) / 2 + z[2] + 1
  }, numeric(1))
  list(a = a, b = b)
})

.pig_mul <- function(a, b) {
  out <- a * 0
  for (k in seq_len(ncol(a))) {
    p <- .pig_products[[k]]
    terms <- a[, p$a, drop = FALSE] * b[, p$b, drop = FALSE]
    out[, k] <- .rowSums(terms, nrow(a), length(p$a))
  }
  out
}

.pig_const <- function(x, n, order) {
  a <- matrix(0, n, (order + 1L) * (order + 2L) / 2L)
  a[, 1] <- x
  a
}

# Compose a univariate Taylor series with a bivariate increment u whose
# constant term is zero. Each coefficient can vary across observations.
.pig_series <- function(u, coefficients, order) {
  term <- u
  out <- coefficients[[2L]] * u
  out[, 1] <- coefficients[[1L]]
  for (k in 2:order) {
    term <- .pig_mul(term, u)
    out <- out + coefficients[[k + 1L]] * term
  }
  out
}

.pig_unary <- function(a, power = NULL, order) {
  # Relative increments avoid large intermediate powers in reciprocals
  # and square roots.
  u <- a / a[, 1]
  u[, 1] <- 0
  if (is.null(power)) {
    coefficients <- list(log(a[, 1]), 1, -1 / 2, 1 / 3, -1 / 4)
    return(.pig_series(u, coefficients, order))
  }
  coefficients <- as.list(choose(power, 0:order))
  .pig_series(u, coefficients, order) * a[, 1]^power
}

# Half-integer Bessel recurrence. With s=sqrt(1+2*mu*theta), a=theta/s,
# h_0=1, h_k=(2*k-1)*a+1/h_{k-1},
# log p_y = -2*mu/(1+s) + y*log(mu/s) - log(y!) + sum_{k=1}^{y-1} log h_k.
# This is finite, positive arithmetic, including as theta approaches zero.
.pig_logpmf <- function(y, mu, t) {
  n <- max(length(y), length(mu), length(t))
  y <- rep_len(y, n); mu <- rep_len(mu, n); t <- rep_len(t, n)
  theta <- exp(t); s <- sqrt(1 + 2 * mu * theta)
  if (any(!is.finite(s))) stop("PIG parameters exceed numerical range")
  out <- -2 * mu / (1 + s)
  pos <- y > 0 & mu > 0
  out[pos] <- out[pos] + y[pos] * (log(mu[pos]) - log(s[pos])) - lgamma(y[pos] + 1)
  out[y > 0 & mu == 0] <- -Inf
  h <- rep(1, n); a <- theta / s
  if (any(pos) && max(y[pos]) > 1) for (k in seq_len(max(y[pos]) - 1)) {
    ii <- which(pos & y > k)
    h[ii] <- (2 * k - 1) * a[ii] + 1 / h[ii]
    out[ii] <- out[ii] + log(h[ii])
  }
  out
}

# The recurrence depends only on a = theta / s. Differentiate it in log(a)
# and compose with the two predictors just once, after summing over k.
.pig_log_h <- function(y, a, order) {
  n <- length(a)
  h <- rep(1, n)
  d1 <- d2 <- d3 <- d4 <- numeric(n)
  out <- matrix(0, n, order + 1L)
  for (k in seq_len(max(y) - 1L)) {
    i <- which(y > k)
    left <- (2 * k - 1) * a[i]
    right <- 1 / h[i]
    h[i] <- left + right
    out[i, 1] <- out[i, 1] + log(h[i])

    # log(h_k) = -log(h_{k-1}) + log(1 + exp(z)), where
    # z = log((2k - 1) * a) + log(h_{k-1}). The first two derivatives
    # of log(1 + exp(z)) in z are p and p*q. Compute q directly to
    # retain accuracy for large a. Work downwards to reuse the old d's.
    p <- left / h[i]
    q <- right / h[i]
    z1 <- 1 + d1[i]
    pq <- p * q
    if (order >= 4L) {
      d4[i] <- -q * d4[i] + pq * (
        (1 - 6 * pq) * z1^4 + 6 * (q - p) * z1^2 * d2[i] +
          3 * d2[i]^2 + 4 * z1 * d3[i]
      )
      out[i, 5] <- out[i, 5] + d4[i]
    }
    if (order >= 3L) {
      d3[i] <- -q * d3[i] + pq * ((q - p) * z1^3 + 3 * z1 * d2[i])
      out[i, 4] <- out[i, 4] + d3[i]
    }
    d2[i] <- -q * d2[i] + pq * z1^2
    d1[i] <- p - q * d1[i]
    out[i, 3] <- out[i, 3] + d2[i]
    out[i, 2] <- out[i, 2] + d1[i]
  }
  lapply(0:order, function(k) out[, k + 1L] / factorial(k))
}

# Likelihood-only calls use .pig_logpmf(). Derivative calls always need
# at least the Hessian, so order is 2, 3 or 4 throughout the recurrence.
.pig_lljet <- function(y, mu, t, predictor = FALSE, order = 4L) {
  n <- length(mu)
  theta <- exp(t)
  m <- .pig_const(mu, n, order)
  th <- .pig_const(theta, n, order)
  for (k in seq_len(order)) {
    col <- k * (k + 1) / 2 + 1
    if (predictor) m[, col] <- mu / factorial(k)
    th[, col + k] <- theta / factorial(k)
  }
  if (!predictor) m[, 2] <- 1

  one <- .pig_const(1, n, order)
  s <- .pig_unary(one + 2 * .pig_mul(m, th), 0.5, order)
  log_s <- .pig_unary(s, order = order)
  out <- -2 * .pig_mul(m, .pig_unary(one + s, -1, order)) +
    y * (.pig_unary(m, order = order) - log_s)
  out[, 1] <- out[, 1] - lgamma(y + 1)

  if (length(y) && max(y) > 1) {
    coefficients <- .pig_log_h(y, theta / s[, 1], order)
    # The increment of log(a) is dt minus the increment of log(s).
    u <- -log_s
    u[, 1] <- 0
    u[, 3] <- u[, 3] + 1
    out <- out + .pig_series(u, coefficients, order)
  }
  if (any(!is.finite(out))) stop("PIG likelihood derivatives exceed numerical range")
  out
}

.pig_lld <- function(y, mu, t, level = 2L) {
  order <- if (level > 1) 4L else if (level > 0) 3L else 2L
  z <- .pig_lljet(y, mu, t, order = order)
  cols <- c(m = 2, mm = 4, t = 3, mt = 5, mmm = 7, mmt = 8,
            mmmm = 11, tt = 6, mtt = 9, mmtt = 13, mmmt = 12)
  cols <- cols[cols <= ncol(z)]
  lapply(cols, function(k) z[, k] * prod(factorial(.pig_index[k, ])))
}

.pig_score <- function(y, mu, t) {
  theta <- exp(t); s <- sqrt(1 + 2 * mu * theta)
  a <- theta / s; da <- -a * theta / s^2
  out <- -1 / s + y * (1 / mu - theta / s^2)
  h <- 1; dh <- 0
  if (y > 1) for (k in seq_len(y - 1)) {
    dh <- (2 * k - 1) * da - dh / h^2
    h <- (2 * k - 1) * a + 1 / h
    out <- out + dh / h
  }
  out
}
.pig_saturated <- function(y, t, derivatives = TRUE) {
  scalar <- length(t) == 1L
  u <- if (scalar) unique(y) else y
  ts <- rep_len(t, length(u))
  ans <- matrix(0, length(u), 3L)
  ii <- which(u > 0); mus <- numeric(length(ii))
  for (j in seq_along(ii)) {
    yi <- u[ii[j]]; ti <- ts[ii[j]]
    score <- function(logmu) .pig_score(yi, exp(logmu), ti) * exp(logmu)
    lo <- log(yi) - 1; hi <- log(yi) + 1
    while (score(lo) < 0) lo <- lo - 2
    while (score(hi) > 0) {
      hi <- hi + 2
      if (hi > 350) stop("PIG saturated mean exceeds numerical range")
    }
    mus[j] <- exp(stats::uniroot(score, c(lo, hi), tol = 1e-10)$root)
  }
  if (length(ii)) {
    ans[ii, 1] <- .pig_logpmf(u[ii], mus, ts[ii])
    if (derivatives) {
      dd <- .pig_lld(u[ii], mus, ts[ii], level = 0L)
      ans[ii, 2:3] <- cbind(dd$t, dd$tt - dd$mt^2 / dd$mm)
    }
  }
  if (scalar) ans[match(y, u), , drop = FALSE] else ans
}

.pig_recycle <- function(x, mu) {
  if (!is.numeric(x) || !is.numeric(mu)) stop("PIG distribution arguments must be numeric")
  if (!length(x) || !length(mu)) return(list(numeric(), numeric()))
  n <- max(length(x), length(mu))
  if (!all(c(length(x), length(mu)) %in% c(1L, n)))
    stop("PIG distribution arguments must have equal lengths or be scalars")
  if (any(!is.na(mu) & (!is.finite(mu) | mu < 0)))
    stop("PIG distribution means must be finite and nonnegative")
  list(rep_len(x, n), rep_len(mu, n))
}
.pig_probability <- function(x, mu, t, quantile = FALSE) {
  v <- .pig_recycle(x, mu); x <- v[[1]]; mu <- v[[2]]
  if (!length(x)) return(numeric())
  if (!length(t) || !length(t) %in% c(1L, length(x)))
    stop("PIG dispersion must be scalar or match the distribution arguments")
  t <- rep_len(t, length(x))
  if (quantile && any(!is.na(x) & (x < 0 | x > 1))) warning("NaNs produced")
  vapply(seq_along(x), function(i) {
    xi <- x[i]; mi <- mu[i]; ti <- t[i]
    if (is.na(xi) || is.na(mi) || is.na(ti)) return(NA_real_)
    if (quantile) {
      if (xi < 0 || xi > 1) return(NaN)
      if (xi == 0 || mi == 0) return(0)
      if (xi == 1) return(Inf)
      target <- log(xi); last <- 999999L
    } else {
      if (xi < 0) return(-Inf)
      if (mi == 0 || xi == Inf) return(0)
      last <- floor(xi)
      if (last >= 1000000L) stop("PIG CDF summation exceeds one million terms")
    }
    s <- sqrt(1 + 2 * mi * exp(ti))
    if (!is.finite(s)) stop("PIG parameters exceed numerical range")
    a <- exp(ti) / s
    lp <- total <- -2 * mi / (1 + s); h <- 1
    if (quantile && total >= target) return(0)
    if (last > 0) for (k in seq_len(last)) {
      if (k > 1) h <- (2 * k - 3) * a + 1 / h
      lp <- lp + log(mi) - log(s) - log(k) + log(h)
      peak <- max(total, lp)
      total <- peak + log1p(exp(min(total, lp) - peak))
      if (quantile && total >= target) return(as.numeric(k))
    }
    if (quantile) stop("PIG quantile summation failed after one million terms")
    if (!is.finite(total) || total > 1e-8) stop("PIG CDF summation lost numerical accuracy")
    min(0, total)
  }, numeric(1))
}
.pig_random <- function(mu, t) {
  mu <- .pig_recycle(mu, mu)[[2]]
  # Michael--Schucany--Haas inverse Gaussian sampler, with a rationalized
  # small root to avoid subtraction of nearly equal numbers.
  v <- exp(t) * stats::rnorm(length(mu))^2 / 2
  if (any(!is.finite(v))) stop("PIG simulation exceeds numerical range")
  z <- 1 / (1 + v + sqrt(v) * sqrt(2 + v))
  if (any(!is.finite(z) | z <= 0)) stop("PIG simulation exceeds numerical range")
  flip <- stats::runif(length(mu)) > 1 / (1 + z)
  z[flip] <- 1 / z[flip]
  rate <- mu * z
  if (any(!is.na(rate) & (!is.finite(rate) | rate > 2^53)))
    stop("PIG simulation exceeds exact integer range")
  stats::rpois(length(mu), rate)
}
