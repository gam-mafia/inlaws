# Hyper-Poisson numerics. Taylor coefficients include factorial divisors.
.hp_control <- function(control = list()) {
  defaults <- list(sum_tol = 1e-10, mean_tol = 1e-10,
                   max_terms = 100000L, max_iter = 100L)
  if (!is.list(control) || (length(control) &&
      (is.null(names(control)) || anyNA(names(control)) ||
       any(!nzchar(names(control))) || anyDuplicated(names(control)) ||
       any(!names(control) %in% names(defaults)))))
    stop("invalid or unknown hyper-Poisson control", call. = FALSE)
  defaults[names(control)] <- control
  for (nm in names(defaults)) {
    x <- defaults[[nm]]
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0 ||
        (nm %in% c("sum_tol", "mean_tol") && x >= 1) ||
        (nm %in% c("max_terms", "max_iter") &&
         (x != floor(x) || x > .Machine$integer.max)))
      stop("invalid hyper-Poisson control: ", nm, call. = FALSE)
  }
  defaults
}

# The rth log(sigma) derivatives of -log(sigma + k), divided by r!.
# Ratios avoid cancellation of polygamma differences at large sigma.
.hp_step <- function(k, sigma, order) {
  u <- sigma / (sigma + k)
  v <- k / (sigma + k)
  b <- matrix(0, length(k), order)
  if (order >= 1L) b[, 1] <- -u
  if (order >= 2L) b[, 2] <- -u * v / 2
  if (order >= 3L) b[, 3] <- -u * v * (1 - 2*u) / 6
  if (order >= 4L) b[, 4] <- -u * v * (1 - 6*u + 6*u^2) / 24
  if (order >= 5L) b[, 5] <- -u * v * (1 - 14*u + 36*u^2 - 24*u^3) / 120
  b
}

# b_y - b_base, where b_y = log Gamma(sigma) - log Gamma(sigma+y).
.hp_bdiff <- function(y, base, sigma, order = 0L) {
  n <- abs(y - base)
  if (n == 0) return(numeric(order + 1L))
  lo <- min(y, base)
  hi <- max(y, base)
  sign <- if (y > base) 1 else -1
  if (n <= 1000) {
    k <- seq.int(lo, hi - 1)
    return(sign * c(-sum(log(sigma + k)),
                    if (order) colSums(.hp_step(k, sigma, order))))
  }
  x <- sigma + lo
  # Stable log-Gamma ratio using Stirling corrections when x is large.
  correction <- function(x) (1/12 + (-1/360 + (1/1260 - 1/(1680*x^2))/x^2)/x^2)/x
  lr <- if (x >= 10) n*log(x) + (x+n-.5)*log1p(n/x) - n +
    correction(x+n) - correction(x) else lgamma(x+n) - lgamma(x)
  out <- c(-lr, numeric(order))
  if (order) {
    # Stirling numbers of the second kind convert sigma derivatives to log(sigma).
    S <- matrix(0, 5, 5)
    S[1, 1] <- 1
    for (r in 2:5) for (k in 1:r)
      S[r, k] <- k*S[r-1, k] + if (k > 1) S[r-1, k-1] else 0
    for (r in seq_len(order)) for (k in seq_len(r)) out[r+1L] <- out[r+1L] +
      S[r,k] * sigma^k * (psigamma(x, k-1L) - psigamma(x+n, k-1L)) / factorial(r)
  }
  sign * out
}

.hp_series <- function(a, sigma, control) {
  lambda <- exp(a)
  mode <- max(0, floor(lambda - sigma) + 1)
  if (!is.finite(lambda) || !is.finite(mode) || mode > 2^50)
    stop("hyper-Poisson mode exceeds numerical range", call. = FALSE)
  # Below sigma the successive ratios are bounded by a geometric law.
  # Its spread avoids a huge initial window when sigma is large but mu small.
  ratio <- lambda/sigma
  spread <- if (ratio < 1) sqrt(ratio)/(1-ratio) else sqrt(lambda+1)
  width <- min(control$max_terms, max(16, ceiling(12*spread)))
  lo <- max(0, mode - floor((width - 1) / 2))
  hi <- lo + width - 1
  powers <- 0:5
  repeat {
    if (hi - lo + 1 > control$max_terms) {
      stop("hyper-Poisson summation failed: max_terms exhausted", call. = FALSE)
    }
    j <- seq.int(lo, hi)
    n <- length(j)
    at <- mode - lo + 1L
    # Relative log weights from the recurrence, avoiding log-Gamma subtraction.
    lw <- c(0, cumsum(a - log(sigma + j[-n])))
    lw <- lw - lw[at]
    w <- exp(lw)

    # Bound all six omitted moments together. The ratios increase with
    # the power, so the fifth tells us whether every bound is geometric.
    du <- hi + 1 - mode
    upper <- a - log(sigma + hi + 1) + powers * log1p(1 / du)
    ok <- upper[6L] < 0
    if (ok && lo > 0) {
      dl <- mode - lo + 1
      lower <- if (lo == 1) -Inf else {
        log(sigma + lo - 2) - a + powers * log1p(1 / dl)
      }
      ok <- all(lower < 0)
    }
    if (ok) {
      bound <- exp(lw[n] + a - log(sigma + hi) + powers * log(du) -
                     log(-expm1(upper)))
      if (lo > 0) {
        bound <- bound + exp(lw[1] + log(sigma + lo - 1) - a +
                               powers * log(dl) - log(-expm1(lower)))
      }
      # The unit weight at the mode contributes one to every sum. Compute
      # the full weighted powers only for bounds that need a tighter check.
      if (all(bound <= control$sum_tol)) break
      d <- 1 + abs(j - mode)
      for (r in powers[bound > control$sum_tol]) {
        if (!is.finite(bound[r + 1L]) ||
            bound[r + 1L] > control$sum_tol * sum(w * d^r)) {
          ok <- FALSE
          break
        }
      }
      if (ok) break
    }
    extra <- max(8, ceiling(n / 2))
    lo <- max(0, lo - extra)
    hi <- hi + extra
  }
  logsw <- log1p(sum(w[-at]))
  p <- w / exp(logsw)
  mean <- sum(p * j)
  list(a = a, sigma = sigma, mode = mode, y = j, p = p,
       logsw = logsw, mean = mean, variance = sum(p * (j - mean)^2))
}

.hp_mean_one <- function(mu, sigma, control) {
  if (!is.finite(mu) || mu < 0 || !is.finite(sigma) || sigma <= 0)
    stop("hyper-Poisson requires finite nonnegative means and positive dispersions", call. = FALSE)
  if (mu == 0) return(list(a = -Inf, sigma = sigma, mode = 0, y = 0,
                          p = 1, logsw = 0, mean = 0, variance = 0))
  # For small means lambda is about mu * sigma. At large sigma the
  # distribution approaches the geometric limit.
  a <- log(mu) + log(mu + sigma) - log1p(mu)
  lower <- -Inf
  upper <- Inf
  for (iter in seq_len(control$max_iter)) {
    z <- .hp_series(a, sigma, control)
    err <- z$mean - mu
    if (abs(err) <= control$mean_tol*mu) return(z)
    if (err < 0) lower <- a else upper <- a
    step <- err / z$variance
    next_a <- a - step
    if (!is.finite(next_a) || next_a <= lower || next_a >= upper || abs(step) > 5) {
      next_a <- if (is.finite(lower) && is.finite(upper)) (lower+upper)/2 else
        a + if (err < 0) 1 else -1
    }
    a <- next_a
  }
  stop("hyper-Poisson mean inversion failed: max_iter exhausted", call. = FALSE)
}

.hp_moments <- function(mu, sigma, control) {
  if (length(mu) != length(sigma)) stop("incompatible hyper-Poisson parameter lengths")
  .count_moments(mu, sigma, control, .hp_mean_one)
}

.hp_logmass <- function(y, z, difference = .hp_bdiff(y, z$mode, z$sigma)[1L]) {
  if (is.na(y)) return(NA_real_)
  if (!is.finite(y) || y < 0 || y != floor(y)) return(-Inf)
  if (z$mean == 0) return(if (y == 0) 0 else -Inf)
  (y - z$mode) * z$a + difference - z$logsw
}

# Substitute da into a polynomial in da and dt. Only powers of da require
# convolution because dt is already the log-dispersion increment.
.hp_compose <- function(coef, da, order) {
  spec <- .count_jet_specs[[order]]
  powers <- .count_jet_powers(da, order)
  out <- matrix(0, nrow(da), length(spec$p))
  for (k in seq_along(spec$p)) {
    p <- spec$p[k]
    if (p == 0L) {
      out[, k] <- out[, k] + coef[, k]
    } else {
      shift <- spec$shifts[[k]]
      to <- shift$to
      out[, to] <- out[, to] + coef[, k] * powers[[p]][, shift$from]
    }
  }
  out
}

# Centering makes the residual moment generating function start at degree
# two. The derivative G_a needs one more degree than the likelihood G,
# but never the pure dispersion term at that highest degree.
.hp_normalizer <- function(z, order) {
  spec <- .count_jet_specs[[order + 1L]]
  m <- matrix(0, length(z), length(spec$p))
  means <- matrix(0, length(z), order)
  divisors <- factorial(spec$p)
  for (i in seq_along(z)) {
    s <- z[[i]]
    j <- s$y
    at <- s$mode - j[1] + 1L
    step <- .hp_step(j[-length(j)], s$sigma, order)
    b <- matrix(0, length(j), order)
    e <- matrix(0, length(j), order + 1L)
    e[, 1] <- 1
    for (q in seq_len(order)) {
      # Accumulate log-dispersion derivatives relative to the mode, then
      # centre them before computing the coefficients of exp(b).
      column <- c(0, cumsum(step[, q]))
      column <- column - column[at]
      means[i, q] <- sum(column * s$p)
      b[, q] <- column - means[i, q]
      for (k in seq_len(q)) {
        e[, q + 1L] <- e[, q + 1L] + k * b[, k] * e[, q - k + 1L] / q
      }
    }
    x <- j - s$mean
    for (k in 4:(length(spec$p) - 1L)) {
      m[i, k] <- sum(s$p * x^spec$p[k] * e[, spec$q[k] + 1L]) / divisors[k]
    }
  }
  out <- m - .count_jet_mul(m, m, spec) / 2
  pure <- .count_jet_col(0, seq_len(order))
  out[, pure] <- out[, pure] + means
  out
}

.hp_lljet <- function(y, mu, sigma, z, order = 4L) {
  n <- length(y)
  if (!order) {
    mass <- vapply(seq_len(n), function(i) .hp_logmass(y[i], z[[i]]), numeric(1))
    return(matrix(mass, n, 1L))
  }

  variance <- vapply(z, `[[`, numeric(1), "variance")
  if (any(!is.finite(variance) | variance <= 0)) {
    stop("hyper-Poisson variance is numerically zero or nonfinite", call. = FALSE)
  }
  spec <- .count_jet_specs[[order]]
  G <- .hp_normalizer(z, order)
  Ga <- G[, .count_jet_col(spec$p + 1L, spec$q), drop = FALSE]
  for (k in seq_along(spec$p)) Ga[, k] <- Ga[, k] * (spec$p[k] + 1L)

  # Each formal Newton step determines one further degree of da. Keep
  # four updates even for lower orders so the same derivatives agree
  # exactly across calls, including floating-point rounding.
  da <- dm <- matrix(0, n, length(spec$p))
  for (k in seq_len(order)) dm[, .count_jet_col(k, 0)] <- mu / factorial(k)
  for (k in seq_len(4L)) {
    da <- da + (dm - .hp_compose(Ga, da, order)) / variance
  }
  ans <- (y - mu) * da - .hp_compose(G, da, order)
  pure <- .count_jet_col(0, seq_len(order))
  for (i in seq_len(n)) {
    # The same log-gamma difference gives the log mass and its
    # derivatives. Evaluate the recurrence only once per row.
    bc <- .hp_bdiff(y[i], z[[i]]$mode, sigma[i], order)
    ans[i, 1L] <- .hp_logmass(y[i], z[[i]], difference = bc[1L])
    ans[i, pure] <- ans[i, pure] + bc[-1L]
  }
  if (any(!is.finite(ans))) {
    stop("hyper-Poisson derivatives exceed numerical range", call. = FALSE)
  }
  ans
}
