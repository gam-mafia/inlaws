# Pure-R CMP reference numerics. Taylor coefficients include factorial divisors.
.cmp_control <- function(control = list()) {
  defaults <- list(sum_tol = 1e-10, mean_tol = 1e-10,
                   max_terms = 100000L, max_iter = 100L)
  if (!is.list(control) || (length(control) &&
      (is.null(names(control)) || any(!nzchar(names(control))) ||
       anyDuplicated(names(control)) || any(!names(control) %in% names(defaults)))))
    stop("invalid or unknown cmp control", call. = FALSE)
  defaults[names(control)] <- control
  for (nm in names(defaults)) {
    x <- defaults[[nm]]
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0 ||
        (nm %in% c("sum_tol", "mean_tol") && x >= 1) ||
        (nm %in% c("max_terms", "max_iter") && (x != floor(x) || x > .Machine$integer.max)))
      stop("invalid cmp control: ", nm, call. = FALSE)
  }
  defaults
}

# Relative weights around a mode. Bound both omitted tails for every absolute
# mixed moment through order five about (mode, log(mode!)). See inst/maths/cmp.
.cmp_series <- function(a, nu, control) {
  if (!is.finite(a) || !is.finite(nu) || nu <= 0)
    stop("CMP requires finite log(lambda) and positive finite nu", call. = FALSE)
  mode <- floor(exp(a / nu))
  if (!is.finite(mode) || mode > 2^50)
    stop("CMP mode exceeds numerical range", call. = FALSE)
  spec <- .count_jet_specs[[5L]]
  lm <- lgamma(mode + 1)
  radius <- min(control$max_terms, max(8, ceiling(8 * sqrt((mode + 1) / nu))))
  lo <- max(0, mode - floor((radius - 1) / 2))
  hi <- lo + radius - 1
  repeat {
    if (hi - lo + 1 > control$max_terms)
      stop("CMP summation failed: max_terms exhausted", call. = FALSE)
    j <- seq.int(lo, hi)
    lf <- lgamma(j + 1)
    lw <- (j - mode) * a - nu * (lf - lm)
    w <- exp(lw)
    sw <- sum(w)
    # Reject the window immediately if the first omitted upper weight
    # alone exceeds the normalisation tolerance.
    k <- hi + 1
    d <- k - mode
    log_weight <- d * a - nu * (lgamma(k + 1) - lm)
    ok <- k >= 3 && exp(log_weight) <= control$sum_tol * sw
    if (ok) {
      # Compute all 21 bounds together. Every geometric ratio must
      # be less than one for this support to be sufficient.
      upper <- a - nu * log(k + 1) +
        spec$degree * log1p(1 / d) + spec$q * log1p(1 / k)
      ok <- all(upper < 0)
    }
    if (ok && lo > 0) {
      lower <- if (lo == 1) -Inf else {
        -a + nu * log(lo - 1) + spec$degree * log1p(1 / (mode - lo + 1))
      }
      ok <- all(lower < 0)
    }
    if (ok) {
      bound <- exp(log_weight +
        spec$degree * log(d) + spec$q * log(log(k)) - log(-expm1(upper)))
      if (lo > 0) {
        d <- mode - lo + 1
        factor <- spec$q * log(log(mode))
        # At mode one the lower tail has zero log-factorial difference.
        factor[spec$q == 0] <- 0
        bound <- bound + exp(-d * a - nu * (lgamma(lo) - lm) +
          spec$degree * log(d) + factor - log(-expm1(lower)))
      }

      # Every retained point with both absolute differences at least one
      # contributes at least its weight to every absolute moment. Only
      # evaluate powers when this common lower bound is inconclusive.
      dt <- abs(lf - lm)
      minimum <- max(sum(w[dt >= 1 & j != mode]), .Machine$double.xmin)
      threshold <- control$sum_tol * minimum
      if (all(bound <= threshold)) break
      dx <- abs(j - mode)
      # The fifth moments are usually the first to fail.
      for (h in length(bound):1L) {
        if (bound[h] <= threshold) next
        sm <- sum(w * dx^spec$p[h] * dt^spec$q[h])
        if (!is.finite(bound[h]) ||
            bound[h] > control$sum_tol * max(sm, .Machine$double.xmin)) {
          ok <- FALSE
          break
        }
      }
      if (ok) break
    }
    extra <- max(8, ceiling((hi - lo + 1) / 2))
    lo <- max(0, lo - extra)
    hi <- hi + extra
  }
  pr <- w / sw
  mean <- sum(pr * j)
  list(a = a, nu = nu, y = j, lf = lf, p = pr,
       logZ = mode * a - nu * lm + log(sw), mean = mean,
       variance = sum(pr * (j - mean)^2))
}

.cmp_mean_one <- function(mu, nu, control) {
  if (!is.finite(mu) || mu < 0 || !is.finite(nu) || nu <= 0)
    stop("CMP requires a nonnegative finite mean and positive finite nu", call. = FALSE)
  if (mu == 0) return(list(a = -Inf, nu = nu, y = 0, lf = 0, p = 1,
                          logZ = 0, mean = 0, variance = 0))
  a <- if (mu < 1) log(mu) else nu * log(mu + max(0, (nu - 1) / (2 * nu)))
  if (!is.finite(a)) a <- log(mu)
  lower <- -Inf
  upper <- Inf
  for (iter in seq_len(control$max_iter)) {
    z <- .cmp_series(a, nu, control)
    err <- z$mean - mu
    if (abs(err) <= control$mean_tol * mu) return(z)
    if (err < 0) lower <- a else upper <- a
    step <- err / z$variance
    next_a <- a - step
    if (!is.finite(next_a) || next_a <= lower || next_a >= upper || abs(step) > 10) {
      next_a <- if (is.finite(lower) && is.finite(upper)) (lower + upper) / 2 else
        a + if (err < 0) 1 else -1
    }
    a <- next_a
  }
  stop("CMP mean inversion failed: max_iter exhausted", call. = FALSE)
}

# Strict scalar recycling, also used by the distribution callbacks.
.cmp_recycle <- function(...) {
  x <- list(...)
  if (any(lengths(x) == 0L)) return(lapply(x, function(z) z[integer()]))
  n <- max(lengths(x))
  if (any(!lengths(x) %in% c(1L, n))) stop("incompatible CMP argument lengths", call. = FALSE)
  lapply(x, rep_len, length.out = n)
}
.cmp_moments <- function(mu, nu, control = .cmp_control()) {
  v <- .cmp_recycle(mu, nu)
  .count_moments(v[[1L]], v[[2L]], control, .cmp_mean_one)
}

# Taylor coefficients of A(a + da, nu + dnu). Centring protects cumulants
# against cancellation. Differentiating A with respect to a needs one
# more order than the requested likelihood derivatives.
.cmp_A <- function(z, order) {
  spec <- .count_jet_specs[[order + 1L]]
  m <- matrix(0, length(z), length(spec$p))
  means <- vapply(z, `[[`, numeric(1), "mean")
  ets <- vapply(z, function(s) sum(s$p * s$lf), numeric(1))
  # The highest pure dispersion term disappears when differentiating in a.
  terms <- 4:(ncol(m) - 1L)
  for (r in seq_along(z)) {
    s <- z[[r]]
    x <- s$y - means[r]
    t <- ets[r] - s$lf
    for (k in terms) {
      m[r, k] <- sum(s$p * x^spec$p[k] * t^spec$q[k]) / spec$divisors[k]
    }
  }
  # m starts at degree two, so log(1 + m) = m - m^2/2 through degree five.
  ans <- m - .count_jet_mul(m, m, spec) / 2
  ans[, 1L] <- vapply(z, `[[`, numeric(1), "logZ")
  ans[, 2L] <- means
  ans[, 3L] <- -ets
  ans
}

# Substitute the increments in log rate and dispersion. Only mixed terms
# require another product. The dispersion powers stay fixed throughout
# the inversion because dnu depends on log dispersion alone.
.cmp_compose <- function(coef, da, nu_powers, order) {
  spec <- .count_jet_specs[[order]]
  a_powers <- .count_jet_powers(da, order)
  out <- matrix(0, nrow(da), ncol(da))
  for (k in 2:ncol(da)) {
    p <- spec$p[k]
    q <- spec$q[k]
    term <- if (p == 0L) {
      nu_powers[[q]]
    } else if (q == 0L) {
      a_powers[[p]]
    } else {
      .count_jet_mul(a_powers[[p]], nu_powers[[q]], spec)
    }
    out <- out + coef[, k] * term
  }
  out
}

# Likelihood in (mu, log(nu)), or (log(mu), log(nu)) for predictors.
.cmp_lljet <- function(y, mu, nu, z, predictor = FALSE, order = 4L) {
  spec <- .count_jet_specs[[order]]
  A <- .cmp_A(z, order)
  dnu <- dmu <- da <- matrix(0, length(z), length(spec$p))
  for (k in seq_len(order)) {
    dnu[, .count_jet_col(0, k)] <- nu / factorial(k)
    if (predictor) dmu[, .count_jet_col(k, 0)] <- mu / factorial(k)
  }
  if (!predictor) dmu[, 2L] <- 1
  nu_powers <- .count_jet_powers(dnu, order)
  Aa <- A[, .count_jet_col(spec$p + 1L, spec$q), drop = FALSE]
  for (k in seq_along(spec$p)) Aa[, k] <- Aa[, k] * (spec$p[k] + 1L)
  variance <- vapply(z, `[[`, numeric(1), "variance")
  if (any(!is.finite(variance) | variance <= 0)) {
    stop("CMP variance is numerically zero or nonfinite", call. = FALSE)
  }

  # Each formal Newton correction fixes one more degree of da. Keep the
  # same four corrections at every order so lower derivatives agree.
  for (i in 1:4) {
    da <- da + (dmu - .cmp_compose(Aa, da, nu_powers, order)) / variance
  }
  lf <- lgamma(y + 1)
  out <- y * da - lf * dnu - .cmp_compose(A, da, nu_powers, order)
  out[, 1L] <- y * vapply(z, `[[`, numeric(1), "a") - nu * lf - A[, 1L]
  if (any(!is.finite(out)) || any(!is.finite(da))) {
    stop("CMP likelihood derivatives exceed numerical range", call. = FALSE)
  }
  # Return da for exact expected observed derivatives (affine in y).
  list(ll = out, da = da)
}
