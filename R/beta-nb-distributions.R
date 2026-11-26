.beta_nb_recycle <- function(...) {
  args <- list(...)
  sizes <- lengths(args)
  if (any(sizes == 0L)) return(lapply(args, function(x) x[integer()]))
  n <- max(sizes)
  if (any(!sizes %in% c(1L, n)))
    stop("beta-negative binomial arguments must be scalar or have a common length", call. = FALSE)
  lapply(args, rep_len, length.out = n)
}

.beta_nb_moments <- function(mu, size, shape) {
  variance <- rep(NA_real_, length(mu))
  has_var <- which(shape > 1)
  log_mu <- log(mu[has_var])
  r <- size[has_var]
  variance[has_var] <- exp(log_mu + .bb_softplus(log_mu - log(r)) +
    .bb_softplus(log1p(r) - log(shape[has_var] - 1)))
  list(mean = mu, variance = variance)
}

.beta_nb_draw <- function(size, alpha, beta) {
  args <- .beta_nb_recycle(size, alpha, beta)
  size <- args[[1L]]; alpha <- args[[2L]]; beta <- args[[3L]]
  out <- rep(NA_real_, length(size))
  keep <- which(!is.na(size) & !is.na(alpha) & !is.na(beta))
  if (!length(keep)) return(out)

  # The Poisson rate is Gamma(size) * Gamma(beta) / Gamma(alpha), with
  # independent unit-rate gammas. Augment small shapes to keep gamma draws
  # away from underflow, combining the corrections before rescaling.
  log_gamma <- function(shape) {
    small <- shape < 1
    correction <- numeric(length(shape))
    correction[small] <- log(stats::runif(sum(small)))
    list(body = log(stats::rgamma(length(shape), shape + small)), correction = correction)
  }
  r <- size[keep]; a <- alpha[keep]; b <- beta[keep]
  draw_r <- log_gamma(r); draw_a <- log_gamma(a); draw_b <- log_gamma(b)
  scale <- pmin(1, r, a, b)
  adjustment <- (draw_r$correction * (scale / r) + draw_b$correction * (scale / b) -
    draw_a$correction * (scale / a)) / scale
  rate <- exp(draw_r$body + draw_b$body - draw_a$body + adjustment)
  finite <- is.finite(rate)
  out[keep[finite]] <- stats::rpois(sum(finite), rate[finite])
  out[keep[!finite]] <- Inf
  out
}

# On the logit scale use the smaller probability as the beta-function input,
# to retain either endpoint. At very small x, the log beta CDF has leading
# term a * log(x) - log(a) - lbeta(a, b), with error of order b*x.
.beta_nb_beta_log_cdf <- function(t, a, b) {
  left <- t <= 0
  log_x <- -.bb_softplus(abs(t))
  series <- log_x + ifelse(left, log(max(1, b)), log(max(1, a))) < log(1e-12)
  out <- numeric(length(t))
  # The beta routine may report underflow in its computation of the
  # opposite tail even when it returns an accurate log probability.
  withCallingHandlers({
    ix <- left & !series
    out[ix] <- stats::pbeta(exp(log_x[ix]), a, b, log.p = TRUE)
    ix <- !left & !series
    out[ix] <- stats::pbeta(exp(log_x[ix]), b, a, lower.tail = FALSE, log.p = TRUE)
  }, warning = function(w) {
    if (grepl("underflow", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
  })
  ix <- left & series
  out[ix] <- pmin(0, a * log_x[ix] - log(a) - lbeta(a, b))
  ix <- !left & series
  out[ix] <- .ordbeta_log1mexp(pmax(0, log(b) + lbeta(a, b) - b * log_x[ix]))
  out
}

.beta_nb_beta_log_density <- function(t, a, b) {
  left <- t <= 0
  log_x <- -.bb_softplus(abs(t))
  jacobian <- -.bb_softplus(t) - .bb_softplus(-t)
  out <- numeric(length(t))
  series <- log_x < -700
  ix <- !series & left
  out[ix] <- stats::dbeta(exp(log_x[ix]), a, b, log = TRUE) + jacobian[ix]
  ix <- !series & !left
  out[ix] <- stats::dbeta(exp(log_x[ix]), b, a, log = TRUE) + jacobian[ix]
  ix <- series & left
  out[ix] <- a * log_x[ix] - exp(log(b) + log_x[ix]) - lbeta(a, b)
  ix <- series & !left
  out[ix] <- b * log_x[ix] - exp(log(a) + log_x[ix]) - lbeta(a, b)
  out
}

# For U ~ Beta(a, b), integrate Pr(P <= U) for P ~ Beta(alpha, beta).
# The integrand on the logit scale is log-concave. Centre it at its mode
# and scale each flank by its unit drop, to resolve narrow peaks, broad
# tails and probabilities that underflow on the original scale.
.beta_nb_log_beta_mix <- function(a, b, alpha, beta) {
  # The leading endpoint term integrates to E[U^alpha] / (alpha*B).
  # Its relative error is bounded by max(1, beta)*(a+alpha)/(b-1),
  # via the beta moment under the U^alpha-tilted beta distribution.
  error <- if (b > 1) exp(log(max(1, beta)) + log(a + alpha) - log(b - 1)) else Inf
  if (beta == 1 || error < 0.01) {
    moment <- if (alpha < 0.01 * a) lbeta(a + b, alpha) - lbeta(a, alpha) else
      lbeta(a + alpha, b) - lbeta(a, b)
    lp <- moment - log(alpha) - lbeta(alpha, beta)
    if (beta == 1) return(min(0, lp))
    if (lp < log(0.75) && error < max(1e-13, 4 * .Machine$double.eps * abs(lp))) return(lp)
  }
  log_integrand <- function(t) .beta_nb_beta_log_density(t, a, b) +
    .beta_nb_beta_log_cdf(t, alpha, beta)
  slope <- function(t) {
    base <- exp(log(a) - .bb_softplus(t)) - exp(log(b) - .bb_softplus(-t))
    log_rate <- .beta_nb_beta_log_density(t, alpha, beta) - .beta_nb_beta_log_cdf(t, alpha, beta)
    base + exp(min(log(alpha), log_rate))
  }
  centre <- log(a) - log(b)
  if (slope(centre) > 0) {
    # The upper bracket is at least twelve logit units into both beta laws'
    # right tails. Expand it if a very small b delays the crossing.
    hi <- max(centre, log(alpha) - log(beta)) + 12
    while (slope(hi) > 0) hi <- centre + 2 * (hi - centre)
    centre <- stats::uniroot(slope, c(centre, hi), tol = 1e-11)$root
  }
  height <- log_integrand(centre)
  if (!is.finite(height))
    stop("beta-negative binomial tail integration lost numerical precision", call. = FALSE)

  # Subtracting the mode height sets the precision of the scaled integral.
  tolerance <- max(2e-10, min(1e-3, 64 * .Machine$double.eps * abs(height)))

  curvature <- exp(log(max(a, b)) + log1p(min(a, b) / max(a, b)) -
    .bb_softplus(centre) - .bb_softplus(-centre))
  step <- min(1, 1 / sqrt(curvature))
  integrate_flank <- function(direction) {
    fall <- function(distance) pmax(-.Machine$double.xmax,
      log_integrand(centre + direction * distance) - height + 1)
    width <- step
    while (fall(width) > 0 && width < .Machine$double.xmax / 2) width <- 2 * width
    if (fall(width) <= 0) width <- width * stats::uniroot(function(t) fall(t * width),
      c(0, 1), tol = 1e-8)$root
    # After the unit drop, log concavity bounds the integrand by exp(-x).
    area <- stats::integrate(function(x)
      exp(log_integrand(centre + direction * (x * width)) - height),
      0, 42, rel.tol = tolerance, subdivisions = 200L)$value
    log(width) + log(area)
  }
  flanks <- c(integrate_flank(-1), integrate_flank(1))
  top <- max(flanks)
  min(0, height + top + log(sum(exp(flanks - top))))
}

.beta_nb_log_cdf_one <- function(q, size, alpha, beta, lower.tail) {
  if (q < 0) return(if (lower.tail) -Inf else 0)
  if (q == Inf) return(if (lower.tail) 0 else -Inf)
  # The mass is symmetric in size and beta. Using the smaller beta threshold
  # shape also makes its logit distribution less concentrated.
  shapes <- sort(c(size, beta))
  size <- shapes[1L]; beta <- shapes[2L]
  k <- floor(q)
  if (k <= 255) {
    mass <- .beta_nb_log_mass(seq.int(0, k), size, alpha, beta)
    top <- max(mass)
    lp <- if (top == -Inf) -Inf else top + log(sum(exp(mass - top)))
    if (lp <= log(0.9)) return(if (lower.tail) lp else .ordbeta_log1mexp(-lp))
    small_lower <- FALSE
  } else {
    # Under the conditional negative binomial CDF, U ~ Beta(size, k + 1)
    # is the beta threshold. Its logit mode is a guide to the smaller tail.
    small_lower <- .beta_nb_beta_log_cdf(log(size) - log1p(k), alpha, beta) > -log(2)
  }
  tail_mix <- function(lower) {
    if (lower) .beta_nb_log_beta_mix(k + 1, size, beta, alpha) else
      .beta_nb_log_beta_mix(size, k + 1, alpha, beta)
  }
  lp <- tail_mix(small_lower)
  if (lp > log(0.75)) {
    small_lower <- !small_lower
    lp <- tail_mix(small_lower)
  }
  if (lower.tail == small_lower) lp else .ordbeta_log1mexp(-lp)
}

.beta_nb_quantile_one <- function(lp, size, alpha, beta, lower.tail) {
  if (lp == -Inf) return(if (lower.tail) 0 else Inf)
  if (lp == 0) return(if (lower.tail) Inf else 0)
  small_lower <- if (lower.tail) lp <= -log(2) else lp > -log(2)
  target <- if (small_lower == lower.tail) lp else .ordbeta_log1mexp(-lp)
  fuzz <- 8 * .Machine$double.eps * max(1, abs(target))
  reached <- function(k) {
    v <- .beta_nb_log_cdf_one(k, size, alpha, beta, small_lower)
    if (small_lower) v >= target - fuzz else v <= target + fuzz
  }
  if (reached(0)) return(0)
  lo <- 0; hi <- 1; power <- 1
  while (!reached(hi)) {
    if (hi == 2^53) return(Inf)
    lo <- hi; power <- 2 * power
    hi <- if (power < 53) 2^power - 1 else 2^53
  }
  while (hi - lo > 1) {
    k <- if (lo > 0 && hi / 2 > lo) floor(exp((log(lo) + log(hi)) / 2)) else
      floor(lo + (hi - lo) / 2)
    if (k == lo || k == hi) k <- floor(lo + (hi - lo) / 2)
    if (k == lo || k == hi) break
    if (reached(k)) hi <- k else lo <- k
  }
  hi
}

.beta_nb_probability <- function(x, size, alpha, beta, quantile, lower.tail, log.p) {
  for (flag in list(lower.tail, log.p)) if (!is.logical(flag) || length(flag) != 1L || is.na(flag))
    stop("tail and log flags must be TRUE or FALSE", call. = FALSE)
  args <- .beta_nb_recycle(x, size, alpha, beta)
  x <- args[[1L]]; size <- args[[2L]]; alpha <- args[[3L]]; beta <- args[[4L]]
  for (shape in list(size, alpha, beta)) if (any(!is.na(shape) & (!is.finite(shape) | shape <= 0)))
    stop("beta-negative binomial parameters must be finite and positive", call. = FALSE)
  if (quantile && any(!is.na(x) & if (log.p) x > 0 else x < 0 | x > 1))
    stop("beta-negative binomial probabilities must lie in [0, 1]", call. = FALSE)
  out <- rep(NA_real_, length(x))
  keep <- which(!is.na(x) & !is.na(size) & !is.na(alpha) & !is.na(beta))
  if (quantile && !log.p) x <- log(x)
  calc <- if (quantile) .beta_nb_quantile_one else .beta_nb_log_cdf_one
  for (i in keep) out[i] <- calc(x[i], size[i], alpha[i], beta[i], lower.tail)
  if (quantile || log.p) out else exp(out)
}

.beta_nb_cdf <- function(q, size, alpha, beta, lower.tail = TRUE, log.p = FALSE) {
  .beta_nb_probability(q, size, alpha, beta, FALSE, lower.tail, log.p)
}

.beta_nb_quantile <- function(p, size, alpha, beta, lower.tail = TRUE, log.p = FALSE) {
  .beta_nb_probability(p, size, alpha, beta, TRUE, lower.tail, log.p)
}
