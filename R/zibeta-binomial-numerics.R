# Taylor coefficients of the inverse-logit through order four.
.zibb_logistic_taylor <- function(eta) {
  p <- stats::plogis(eta)
  q <- stats::plogis(-eta)
  pq <- p * q
  cbind(p, pq, pq * (q - p) / 2, pq * (1 - 6 * pq) / 6,
    pq * (q - p) * (1 - 12 * pq) / 24)
}

# For an endpoint with probability near one, the log-rising differences in
# the general beta-binomial kernel can lose the small log mass. With rare
# probability p, the endpoint log mass is sum_k log(1 - p * phi/(phi + k)).
.zibb_beta_derivatives <- function(y, trials, eta, order) {
  bb <- .bb_derivatives(y, trials, eta, order)
  left <- y == 0 & eta[, 1L] < -18
  right <- y == trials & eta[, 1L] > 18
  large <- which((left | right) & trials > 1024)
  if (length(large)) {
    # The log mass is the integral of the log-rising slope over the shift
    # log(1-p). Its midpoint error is O(p^2) relative, below roundoff here.
    shift <- -.bb_softplus(-abs(eta[large, 1L]))
    slope <- .dirmult_rising(eta[large, 2L] + shift / 2, trials[large], 1L)$A
    bb$l0[large] <- shift * slope
  }
  endpoint <- which((left | right) & trials > 1 & trials <= 1024)
  if (!length(endpoint)) return(bb)
  s <- .zinb_jet_spec(order)
  degree <- rowSums(s$a)
  for (i in endpoint) {
    k <- seq_len(trials[i]) - 1
    sign <- if (left[i]) 1 else -1
    p <- .zibb_logistic_taylor(sign * eta[i, 1L])
    c <- .zibb_logistic_taylor(eta[i, 2L] - log(k))
    product <- sweep(c[, s$a[, 2L] + 1L, drop = FALSE], 2L,
      p[s$a[, 1L] + 1L] * sign^s$a[, 1L] * (s$a[, 3L] == 0), `*`)
    center <- product[, 1L]
    value <- .zinb_jcompose(product, c(list(log1p(-center)),
      lapply(seq_len(order), function(j) -factorial(j - 1L) / (1 - center)^j)), s)
    de <- colSums(value) * s$fact
    bb$l0[i] <- de[1L]
    for (d in seq_len(order)) {
      ix <- which(degree == d & s$a[, 3L] == 0)
      bb[[paste0("l", d)]][i, ] <- de[ix]
    }
  }
  bb
}

.zibb_derivatives <- function(y, trials, eta, order = 4L) {
  bb <- .zibb_beta_derivatives(y, trials, eta, order)
  s <- .zinb_jet_spec(order)
  degree <- rowSums(s$a)
  ell <- matrix(0, length(y), nrow(s$a))
  ell[, 1L] <- bb$l0
  for (d in seq_len(order)) {
    ix <- which(degree == d & s$a[, 3L] == 0)
    ell[, ix] <- sweep(bb[[paste0("l", d)]], 2L, s$fact[ix], `/`)
  }
  z <- .zinb_jvar(eta[, 3L], 3L, s)
  log_weight <- -.zinb_jsoftplus(z, s)
  out <- ell + log_weight
  ix <- which(y == 0 & trials > 0)
  if (length(ix)) {
    # log(F(0)) = log(1 - (1-zi)*(1-P_BB(0))). Near one, compute
    # it from the complement to retain small log masses and derivatives.
    bb_zero <- ell[ix, , drop = FALSE]
    bb_zero[, 1L] <- pmin(0, bb_zero[, 1L])
    zw <- log_weight[ix, , drop = FALSE]
    missing <- -expm1(bb_zero[, 1L]) * exp(zw[, 1L])
    near <- missing <= 0.5
    if (any(near)) {
      aa <- bb_zero[near, , drop = FALSE]
      pp <- -.zinb_jexp(aa, s)
      pp[, 1L] <- -expm1(aa[, 1L])
      pp <- .zinb_jmul(.zinb_jexp(zw[near, , drop = FALSE], s), pp, s)
      v <- pp[, 1L]
      out[ix[near], ] <- .zinb_jcompose(pp, c(list(log1p(-v)),
        lapply(seq_len(order), function(j) -factorial(j - 1L) / (1 - v)^j)), s)
    }
    if (any(!near)) {
      # log-sum-exp of the two zero masses, factoring out the larger term.
      log_zi <- -.zinb_jsoftplus(-z[ix[!near], , drop = FALSE], s)
      log_bb <- zw[!near, , drop = FALSE] + bb_zero[!near, , drop = FALSE]
      zi_larger <- log_zi[, 1L] >= log_bb[, 1L]
      high <- low <- log_bb
      high[zi_larger, ] <- log_zi[zi_larger, , drop = FALSE]
      low[!zi_larger, ] <- log_zi[!zi_larger, , drop = FALSE]
      out[ix[!near], ] <- high + .zinb_jsoftplus(low - high, s)
    }
  }
  out[trials == 0, ] <- 0
  ans <- list(l0 = out[, 1L])
  for (d in seq_len(order)) {
    ix <- which(degree == d)
    ix <- ix[base::order(-s$a[ix, 1L], -s$a[ix, 2L])]
    ans[[paste0("l", d)]] <- sweep(out[, ix, drop = FALSE], 2L, s$fact[ix], `*`)
  }
  ans
}

.zibb_moments <- function(mu, phi, zi, trials, eta = NULL) {
  q <- 1 - mu
  weight <- 1 - zi
  if (!is.null(eta)) {
    mu <- stats::plogis(eta[, 1L])
    q <- stats::plogis(-eta[, 1L])
    zi <- stats::plogis(eta[, 3L])
    weight <- stats::plogis(-eta[, 3L])
  }
  component_mean <- trials * mu
  component_var <- component_mean * q * (1 + (trials - 1) / (1 + phi))
  list(mean = weight * component_mean,
    variance = weight * (component_var + zi * component_mean^2))
}

.zibb_log1mexp <- function(a) {
  ans <- numeric(length(a))
  small <- a < -log(2)
  ans[small] <- log1p(-exp(a[small]))
  ans[!small] <- log(-expm1(a[!small]))
  ans
}

# Near the ends of very large supports, subtracting two log rising
# factorials of order m log(m) loses precision. For modest shapes the
# log-beta form only subtracts terms on the scale of the shorter tail.
.bb_tail_log_mass <- function(k, m, eta) {
  ans <- .zibb_beta_derivatives(k, m, eta, 0L)$l0
  use <- which(m > 1024 & eta[, 2L] < log(1024) & abs(eta[, 1L]) <= 18)
  if (length(use)) {
    a <- exp(eta[use, 2L] - .bb_softplus(-eta[use, 1L]))
    b <- exp(eta[use, 2L] - .bb_softplus(eta[use, 1L]))
    ans[use] <- lchoose(m[use], k[use]) +
      lbeta(k[use] + a, (m[use] - k[use]) + b) - lbeta(a, b)
  }
  ans
}

# Enumerate blocks so allocating the support is never required. Re-anchor
# each block with the beta-binomial kernel to limit error from accumulation.
.zibb_beta_logsum <- function(first, last, m, eta) {
  if (last - first >= 1e6)
    stop("Beta-binomial diagnostic tail requires more than one million terms",
         call. = FALSE)
  total <- -Inf
  log_a <- -.bb_softplus(-eta[1L]) + eta[2L]
  log_b <- -.bb_softplus(eta[1L]) + eta[2L]
  repeat {
    end <- first + min(1023, last - first)
    anchor <- .bb_tail_log_mass(first, m, matrix(eta, 1L))
    lp <- anchor
    if (end > first) {
      k <- seq.int(first, end - 1)
      step <- log(m - k) - log(k + 1) + .gpoisson_logadd(log_a, log(k)) -
        .gpoisson_logadd(log_b, log(m - k - 1))
      lp <- anchor + c(0, cumsum(step))
    }
    top <- max(lp)
    if (is.finite(top)) total <- .gpoisson_logadd(total, top + log(sum(exp(lp - top))))
    if (end == last) break
    first <- end + 1
  }
  min(total, 0)
}

.zibb_distribution <- function(mu, phi, zi, trials, eta = NULL) {
  n <- length(trials)
  mu <- rep_len(mu, n)
  phi <- rep_len(phi, n)
  zi <- rep_len(zi, n)
  if (any(!is.finite(trials) | trials < 0 | trials != floor(trials) | trials > 2^53) ||
      any(!is.finite(mu) | mu < 0 | mu > 1) || any(!is.finite(phi) | phi <= 0) ||
      any(!is.finite(zi) | zi < 0 | zi > 1))
    stop("Beta-binomial diagnostics require valid probabilities, positive precision and integer trial totals up to 2^53", call. = FALSE)
  if (is.null(eta)) eta <- cbind(stats::qlogis(mu), log(phi), stats::qlogis(zi))
  mu <- stats::plogis(eta[, 1L])
  log_weight <- -.bb_softplus(eta[, 3L])
  log_zi <- -.bb_softplus(-eta[, 3L])
  all_zero <- trials == 0 | eta[, 1L] == -Inf | eta[, 3L] == Inf
  component_max <- eta[, 1L] == Inf
  component_eta <- eta[, 1:2, drop = FALSE]
  lp0 <- numeric(n)
  regular <- which(!all_zero & !component_max)
  lp0[regular] <- pmin(0, .bb_tail_log_mass(numeric(length(regular)), trials[regular],
    component_eta[regular, , drop = FALSE]))
  lp0[!all_zero & component_max] <- -Inf
  log_p0 <- .gpoisson_logadd(log_zi, log_weight + lp0)
  zero_complement <- log_weight + .zibb_log1mexp(lp0)
  near_one <- zero_complement <= -log(2)
  log_p0[near_one] <- .zibb_log1mexp(zero_complement[near_one])
  log_p0[all_zero] <- 0

  log_cdf_one <- function(i, at, lower_tail) {
    if (is.na(at)) return(NA_real_)
    if (at < 0) return(if (lower_tail) -Inf else 0)
    m <- trials[i]
    if (at >= m || all_zero[i]) return(if (lower_tail) 0 else -Inf)
    # Beta(1, 1) gives equal mass to all counts, including the two
    # endpoints. Compute the smaller ratio before taking a complement.
    if (component_eta[i, 1L] == 0 && phi[i] == 2 && log_zi[i] == -Inf) {
      count <- if (lower_tail) at + 1 else m - at
      other <- if (lower_tail) m - at else at + 1
      if (count <= other) return(log(count / (m + 1)))
      return(log1p(-other / (m + 1)))
    }
    if (at == 0 || component_max[i]) {
      if (lower_tail) return(log_p0[i])
      return(zero_complement[i])
    }
    if (at == m - 1) {
      lp <- log_weight[i] + pmin(0, .bb_tail_log_mass(m, m,
        component_eta[i, , drop = FALSE]))
      return(if (lower_tail) .zibb_log1mexp(lp) else lp)
    }
    beta_cdf <- function(at, lower) {
      # The symmetric odd-trial midpoint is exactly a half. Even a small
      # summation error here can move a median by an entire count.
      if (component_eta[i, 1L] == 0 && at == (m - 1) / 2) return(-log(2))
      if (component_eta[i, 1L] == 0 && phi[i] == 2)
        return(log(if (lower) at + 1 else m - at) - log(m + 1))
      if (lower) .zibb_beta_logsum(0, at, m, component_eta[i, ]) else
        .zibb_beta_logsum(at + 1, m, m, component_eta[i, ])
    }
    beta_lower <- at < (m - 1) / 2
    lp <- beta_cdf(at, beta_lower)
    # Avoid an enormous second sum when the short tail gives a reliable
    # complement. A probability near one still needs the opposite tail.
    if (lp > -log(2) && (m <= 1e6 || lp > -1e-5)) {
      beta_lower <- !beta_lower
      lp <- beta_cdf(at, beta_lower)
    }
    if (beta_lower) {
      log_lower <- min(0, .gpoisson_logadd(log_zi[i], log_weight[i] + lp))
      if (log_lower <= -log(2))
        return(if (lower_tail) log_lower else .zibb_log1mexp(log_lower))
      lp <- .zibb_log1mexp(lp)
    }
    log_upper <- log_weight[i] + lp
    if (lower_tail) .zibb_log1mexp(log_upper) else log_upper
  }
  cdf <- function(q, log_p = FALSE, lower_tail = TRUE) {
    q <- rep_len(q, n)
    lp <- vapply(seq_len(n), function(i) log_cdf_one(i, floor(q[i]), lower_tail), numeric(1))
    if (log_p) lp else exp(lp)
  }
  qf <- function(p, log_p = FALSE, lower_tail = TRUE) {
    p <- rep_len(p, n)
    if (any(p > (if (log_p) 0 else 1), na.rm = TRUE) ||
        (!log_p && any(p < 0, na.rm = TRUE)))
      stop("Beta-binomial probabilities must lie in [0, 1]", call. = FALSE)
    target <- if (log_p) p else log(p)
    left_end <- if (lower_tail) -Inf else 0
    right_end <- if (lower_tail) 0 else -Inf
    vapply(seq_len(n), function(i) {
      pr <- target[i]
      if (is.na(pr)) return(NA_real_)
      if (all_zero[i] || pr == left_end) return(0)
      if (pr == right_end) return(trials[i])
      if (pr > -log(2)) {
        pr <- .zibb_log1mexp(pr)
        lower <- !lower_tail
      } else {
        lower <- lower_tail
      }
      # Absorb roundoff when a probability lands on a CDF step.
      tol <- 8 * .Machine$double.eps * max(1, abs(pr))
      reached <- function(k) {
        z <- log_cdf_one(i, k, lower)
        # A rounded ordinary probability near one can lose many digits
        # on conversion to the other tail. Recognize equality on the input
        # scale without weakening comparisons for tiny log probabilities.
        if (!log_p && lower != lower_tail && -expm1(z) == p[i]) return(TRUE)
        if (lower) z >= pr - tol else z <= pr + tol
      }
      if (reached(0)) return(0)
      m <- trials[i]
      # Bracket from the requested tail before bisection. A quantile near
      # the end of a very large support can then avoid summing its middle.
      step <- 1
      if (lower) {
        lo <- hi <- 1
        while (hi < m && !reached(hi)) {
          lo <- hi + 1
          step <- min(m, 2 * step)
          hi <- step
        }
      } else {
        hi <- m
        while (step < m && reached(m - step)) {
          hi <- m - step
          step <- min(m, 2 * step)
        }
        lo <- m - step + 1
      }
      while (lo < hi) {
        k <- lo + floor((hi - lo) / 2)
        if (reached(k)) hi <- k else lo <- k + 1
      }
      lo
    }, numeric(1))
  }
  log_lik <- function(y) {
    y <- rep_len(y, n)
    ans <- rep(-Inf, n)
    valid <- which(is.finite(y) & y == floor(y) & y >= 0 & y <= trials)
    zeros <- valid[y[valid] == 0]
    ans[zeros] <- log_p0[zeros]
    positive <- valid[y[valid] > 0 & !all_zero[valid]]
    point <- positive[component_max[positive] & y[positive] == trials[positive]]
    ans[point] <- log_weight[point]
    ordinary <- positive[!component_max[positive]]
    ans[ordinary] <- log_weight[ordinary] + .zibb_beta_derivatives(y[ordinary], trials[ordinary],
      component_eta[ordinary, , drop = FALSE], 0L)$l0
    ans[is.na(y)] <- NA_real_
    ans
  }
  rd <- function() {
    ans <- numeric(n)
    active <- which(!all_zero & stats::runif(n) < exp(log_weight))
    a <- exp(-.bb_softplus(-eta[active, 1L]) + eta[active, 2L])
    b <- exp(-.bb_softplus(eta[active, 1L]) + eta[active, 2L])
    p <- numeric(length(active))
    regular <- a > 0 & b > 0
    p[regular] <- stats::rbeta(sum(regular), a[regular], b[regular])
    p[b == 0 & a > 0] <- 1
    both <- a == 0 & b == 0
    p[both] <- stats::runif(sum(both)) < mu[active[both]]
    ans[active] <- stats::rbinom(length(active), trials[active], p)
    ans
  }
  c(.zibb_moments(mu, phi, zi, trials, eta), list(p0 = exp(log_p0), cdf = cdf,
    cdf_left = function(q, log_p = FALSE, lower_tail = TRUE)
      cdf(ceiling(q) - 1, log_p, lower_tail), qf = qf, rd = rd, log_lik = log_lik))
}
