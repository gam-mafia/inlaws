.von_mises_parameters <- function(mu) {
  if (!is.matrix(mu) || !is.numeric(mu) || ncol(mu) != 2L)
    stop("von Mises parameters must be a numeric matrix with mu and kappa columns")
  if (any(!is.na(mu[, 1L]) & !is.finite(mu[, 1L])) ||
      any(!is.na(mu[, 2L]) & (!is.finite(mu[, 2L]) | mu[, 2L] < 0)))
    stop("von Mises requires finite directions and nonnegative finite concentrations")
  mu
}

.von_mises_probability_input <- function(x, n) {
  if (!is.numeric(x) || !length(x) %in% c(1L, n))
    stop("probabilities or quantiles must be numeric, scalar or one per parameter row")
  rep_len(x, n)
}

# Integrate one radial segment on [a, a + width] within [0, pi]. Use the
# density at a as the scale so the quadrature also resolves small log tails.
.von_mises_log_segment <- function(a, width, kappa, log_normalizer) {
  root <- sqrt(kappa)
  # The log-density drop at displacement d is at least kappa*sin(a)*d/pi
  # and 2*kappa*d^2/pi^2. Omit the part with a log-density drop beyond 50.
  width <- pmin(width, (50*pi)/(kappa*pmax(0, sin(a))), (5*pi)/root)
  rule <- .gauss_legendre(48L)
  delta <- outer(width, (rule$nodes + 1)/2)
  loss <- (root*sin(a + delta/2)) * (2*root*sin(delta/2))
  log(width) + log(drop(exp(-loss) %*% (rule$weights/2))) -
    2*(root*sin(a/2))^2 - log_normalizer
}

# Split the requested arc into monotone pieces at the mode and its antipode.
.von_mises_log_arc <- function(lo, hi, mu, kappa, log_normalizer) {
  lp <- rep(-Inf, length(mu))
  for (shift in c(-2*pi, 0, 2*pi)) {
    mode <- mu + shift
    for (side in c(-1L, 1L)) {
      a <- pmax(lo, mode + min(0, side)*pi)
      b <- pmin(hi, mode + max(0, side)*pi)
      i <- which(b > a)
      if (!length(i)) next
      from <- if (side < 0L) mode[i] - b[i] else a[i] - mode[i]
      piece <- .von_mises_log_segment(from, b[i] - a[i], kappa[i], log_normalizer[i])
      top <- pmax(lp[i], piece)
      j <- which(is.finite(top))
      lp[i[j]] <- top[j] + log(exp(lp[i[j]] - top[j]) + exp(piece[j] - top[j]))
    }
  }
  lp
}

.von_mises_log_cdf <- function(q, mu, kappa, log_normalizer, lower.tail) {
  q <- pmax(-pi, pmin(pi, q))
  lp <- .von_mises_log_arc(rep(-pi, length(q)), q, mu, kappa, log_normalizer)
  symmetric <- q == 0 & (mu == 0 | mu == -pi | kappa == 0)
  lp[symmetric] <- -log(2)
  # Both tails use the same smaller arc and its complement. Computing a long
  # arc directly would lose precision when it contains essentially all mass.
  upper <- lp > -log(2)
  i <- which(upper)
  if (length(i)) lp[i] <- .von_mises_log_arc(q[i], rep(pi, length(i)),
    mu[i], kappa[i], log_normalizer[i])
  complement <- lower.tail == upper
  lp[complement] <- log1p(-exp(lp[complement]))
  lp
}

.von_mises_probability <- function(q, mu, lower.tail = TRUE, log.p = FALSE) {
  .von_mises_parameters(mu)
  q <- .von_mises_probability_input(q, nrow(mu))
  lp <- rep(NA_real_, length(q))
  i <- which(!is.na(q) & !is.na(mu[, 1L]) & !is.na(mu[, 2L]))
  if (length(i)) {
    kappa <- mu[i, 2L]
    lp[i] <- .von_mises_log_cdf(q[i], .von_mises_wrap(mu[i, 1L]), kappa,
      log(2*pi) + .von_mises_log_i0_scaled(kappa), rep_len(lower.tail, length(i)))
  }
  if (log.p) lp else exp(lp)
}

.von_mises_quantile <- function(p, mu, lower.tail = TRUE, log.p = FALSE) {
  .von_mises_parameters(mu)
  p <- .von_mises_probability_input(p, nrow(mu))
  out <- rep(NA_real_, length(p))
  invalid <- which(if (log.p) p > 0 else p < 0 | p > 1)
  if (length(invalid)) {
    warning("NaNs produced")
    out[invalid] <- NaN
    p[invalid] <- NA_real_
  }
  i <- which(!is.na(p) & !is.na(mu[, 1L]) & !is.na(mu[, 2L]))
  if (!length(i)) return(out)
  lp <- if (log.p) p[i] else log(p[i])
  direction <- .von_mises_wrap(mu[i, 1L])
  kappa <- mu[i, 2L]
  lower <- ifelse(lp <= -log(2), lower.tail, !lower.tail)
  target <- pmin(lp, log(-expm1(lp)))
  q <- ifelse(lower, -pi, pi)
  symmetric <- lp == -log(2) & (direction == 0 | direction == -pi | kappa == 0)
  q[symmetric] <- 0

  j <- which(is.finite(target) & !symmetric)
  if (length(j)) {
    direction <- direction[j]
    kappa <- kappa[j]
    tail <- lower[j]
    prob <- target[j]
    norm <- log(2*pi) + .von_mises_log_i0_scaled(kappa)
    # Start near the mode for concentrated distributions so small angular
    # scales around zero can be resolved. Verify the bracket across the cut.
    span <- (pi/sqrt(2))*sqrt(-prob + 40)/sqrt(kappa)
    lo <- pmax(-pi, direction - span)
    hi <- pmin(pi, direction + span)
    value <- .von_mises_log_cdf(lo, direction, kappa, norm, tail)
    outside <- ifelse(tail, value > prob, value < prob)
    lo[outside] <- -pi
    value <- .von_mises_log_cdf(hi, direction, kappa, norm, tail)
    outside <- ifelse(tail, value < prob, value > prob)
    hi[outside] <- pi
    active <- seq_along(j)
    while (length(active)) {
      mid <- lo[active] + (hi[active] - lo[active])/2
      moving <- mid > lo[active] & mid < hi[active]
      active <- active[moving]
      mid <- mid[moving]
      v <- .von_mises_log_cdf(mid, direction[active], kappa[active], norm[active], tail[active])
      below <- ifelse(tail[active], v < prob[active], v > prob[active])
      lo[active[below]] <- mid[below]
      hi[active[!below]] <- mid[!below]
    }
    q[j] <- hi
  }
  out[i] <- q
  out
}

.von_mises_random <- function(mu) {
  .von_mises_parameters(mu)
  kappa <- mu[, 2L]
  theta <- rep(NA_real_, nrow(mu))
  # Uniform rejection has acceptance at least exp(-1)*I0(1) for kappa <= 1.
  i <- which(kappa <= 1 & !is.na(mu[, 1L]))
  while (length(i)) {
    delta <- stats::runif(length(i), -pi, pi)
    accept <- log(stats::runif(length(i))) <= -2*kappa[i]*sin(delta/2)^2
    theta[i[accept]] <- delta[accept]
    i <- i[!accept]
  }
  # The chord inequality sin(|delta|/2) >= |delta|/pi gives a normal
  # rejection envelope with standard deviation pi/(2*sqrt(kappa)).
  i <- which(kappa > 1 & !is.na(mu[, 1L]))
  root <- sqrt(kappa)
  while (length(i)) {
    z <- stats::rnorm(length(i))
    delta <- (pi/2)*z/root[i]
    accept <- abs(delta) <= pi & log(stats::runif(length(i))) <=
      pmin(0, z^2/2 - 2*(root[i]*sin(delta/2))^2)
    theta[i[accept]] <- delta[accept]
    i <- i[!accept]
  }
  .von_mises_wrap(theta + .von_mises_wrap(mu[, 1L]))
}

.von_mises_residual_values <- function(y, mu, wt, type) {
  delta <- .von_mises_difference(y, mu[, 1L])
  if (type == "response") return(delta)
  wt <- rep_len(if (is.null(wt)) 1 else wt, length(y))
  kappa <- mu[, 2L]
  out <- if (type == "deviance") {
    2*sqrt(kappa)*sin(delta/2)*sqrt(wt)
  } else {
    # Var(sin(Y - mu)) = (I1(kappa) / I0(kappa)) / kappa.
    variance <- rep(NA_real_, length(y))
    variance[which(kappa <= sqrt(.Machine$double.eps))] <- 0.5
    i <- which(kappa > sqrt(.Machine$double.eps))
    variance[i] <- .von_mises_resultant(kappa[i])/kappa[i]
    sine <- sin(delta)
    sine[which(delta == -pi)] <- 0
    (sine/sqrt(variance))*sqrt(wt)
  }
  out[which(wt == 0)] <- 0
  out
}

.von_mises_deviance <- function(y, mu, wt) {
  .von_mises_residual_values(y, mu, wt, "deviance")^2
}

.von_mises_diagnostics <- function(mu, wt, eta, link) {
  .von_mises_parameters(mu)
  direction <- .von_mises_wrap(mu[, 1L])
  kappa <- mu[, 2L]
  direction[which(kappa == 0 | is.na(kappa))] <- NA_real_
  variance <- .von_mises_resultant(kappa, complement = TRUE)
  list(mean = direction, variance = variance, continuous = TRUE,
    mean_available = all(is.finite(direction)), variance_available = all(is.finite(variance)),
    moment_reason = "The circular mean direction is undefined at zero concentration.",
    cdf = function(q, log_p = FALSE, lower_tail = TRUE)
      .von_mises_probability(q, mu, lower.tail = lower_tail, log.p = log_p),
    qf = function(p, log_p = FALSE, lower_tail = TRUE)
      .von_mises_quantile(p, mu, lower.tail = lower_tail, log.p = log_p),
    rd = function() .von_mises_random(mu),
    log_lik = function(y) {
      # Use the fitting calculation when possible. Near the angular cut
      # the rounded direction can lose a small but meaningful displacement.
      ell <- if (is.null(eta)) {
        .von_mises_log_density(y, mu[, 1L], kappa)
      } else {
        if (length(y) == 1L) y <- rep_len(y, nrow(mu))
        .von_mises_eval(y, eta[, 1L], eta[, 2L], link = link)[, 1L]
      }
      .inlaws_weighted_log_lik(ell, wt)
    },
    diagnostic_residuals = function(y, type) .von_mises_residual_values(y, mu, wt, type))
}
