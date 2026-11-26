.logistic_normal_cdf <- function(location, factors, ref, component_names = NULL) {
  force(factors)
  force(component_names)
  n <- nrow(location)
  m <- ncol(location)
  parts <- m + 1L
  labels <- list(rownames(location), component_names)
  means <- matrix(0, n, parts)
  means[, -ref] <- location
  if (m == 1L) means[, ref] <- -location[, 1L]

  # Relative to a non-reference part k, the common shift of the other
  # log-ratios corresponds to shifting just the original kth coordinate.
  direction_index <- integer(parts)
  direction_index[ref] <- 1L
  direction_index[-ref] <- seq_len(m) + 1L

  function(q, log_p = FALSE, lower_tail = TRUE) {
    q <- matrix(rep_len(q, n * parts), n, parts, dimnames = labels)
    threshold <- stats::qlogis(pmin(pmax(q, 0), 1))
    if (m == 1L) {
      sd <- vapply(factors, function(L) L[1L, 1L], numeric(1L))
      q[] <- stats::pnorm(threshold, means, sd, lower.tail = lower_tail, log.p = log_p)
      return(q)
    }

    # The standard-normal CDF already gives the exact support limits and
    # missing values. Replace just the entries strictly inside the support.
    q[] <- stats::pnorm(threshold, lower.tail = lower_tail, log.p = TRUE)
    inside <- is.finite(threshold)
    if (any(inside)) {
      rule <- .logistic_normal_rule(m - 1L)
      log_weights <- log(rule$weights)
      for (i in which(rowSums(inside) > 0L)) {
        L <- factors[[i]]
        loadings <- matrix(0, parts, m)
        loadings[-ref, ] <- L
        row_scale <- apply(abs(L), 1L, max)
        scales <- c(min(row_scale), row_scale)
        directions <- forwardsolve(L / row_scale, cbind(scales[1L] / row_scale, -diag(m)))
        for (k in which(inside[i, ])) {
          j <- direction_index[k]
          direction <- directions[, j]
          largest <- max(abs(direction))
          unit <- direction / largest
          norm <- sqrt(sum(unit^2))
          sd <- (scales[j] / largest) / norm
          basis <- qr.Q(qr(unit / norm), complete = TRUE)[, -1L, drop = FALSE]
          relative <- sweep(loadings[-k, , drop = FALSE], 2L, loadings[k, ], "-")
          slope <- relative %*% basis
          intercept <- means[i, -k] - means[i, k]
          centered <- sweep(rule$nodes %*% t(slope), 2L, intercept, "+")

          # Given the orthogonal Gaussian coordinates, the logit of the
          # component is Gaussian with this location and the common-shift SD.
          peak <- as.numeric(do.call(pmax, unname(asplit(centered, 2L))))
          conditional_mean <- -(peak + log(rowSums(exp(centered - peak))))
          log_terms <- log_weights + stats::pnorm(threshold[i, k], conditional_mean, sd,
            lower.tail = lower_tail, log.p = TRUE)
          peak <- max(log_terms)
          approx <- if (peak == -Inf) peak else
            min(0, peak + log(sum(exp(log_terms - peak))))
          if (m == 2L && max(abs(slope)) > 4 * sd)
            approx <- .logistic_normal_cdf_sharp(threshold[i, k], intercept,
              drop(slope), sd, lower_tail, approx)
          q[i, k] <- approx
        }
      }
    }
    if (log_p) q else exp(q)
  }
}

# In three parts the remaining integral is one-dimensional. Near singularity,
# split at the transitions of the conditional CDF so a fixed Gaussian rule
# cannot skip a narrow transition between successive nodes.
.logistic_normal_cdf_sharp <- function(threshold, intercept, slope, sd, lower_tail, approx) {
  contrast <- function(z) {
    a <- intercept[1L] + slope[1L] * z
    b <- intercept[2L] + slope[2L] * z
    threshold + pmax(a, b) + log1p(exp(-abs(a - b)))
  }
  limits <- c(-12, 12)
  # The log-sum-exp is convex. Its stationary point splits the two
  # monotone intervals when the affine terms have opposite slopes.
  if (all(slope != 0) && sign(slope[1L]) != sign(slope[2L])) {
    turn <- (log(abs(slope[2L])) - log(abs(slope[1L])) -
      (intercept[1L] - intercept[2L])) / (slope[1L] - slope[2L])
    if (turn > limits[1L] && turn < limits[2L]) limits <- sort(c(limits, turn))
  }
  knots <- c(limits, 0)
  for (i in seq_len(length(limits) - 1L)) {
    interval <- limits[i + 0:1]
    end <- contrast(interval)
    for (level in unique(c(-8, 0, 8) * sd)) {
      if (level > min(end) && level < max(end)) {
        root <- stats::uniroot(function(z) contrast(z) - level, interval,
          f.lower = end[1L] - level, f.upper = end[2L] - level, tol = 1e-12)
        knots <- c(knots, root$root)
      }
    }
  }

  # Integrate the smaller tail and convert back on the log scale. The
  # fixed rule remains useful in tails too small for ordinary integration.
  flip <- approx > log(.5)
  tail <- if (flip) !lower_tail else lower_tail
  density <- function(z) stats::pnorm(contrast(z), sd = sd, lower.tail = tail) * stats::dnorm(z)
  knots <- sort(unique(knots))
  value <- sum(vapply(seq_len(length(knots) - 1L), function(i)
    stats::integrate(density, knots[i], knots[i + 1L], rel.tol = 1e-9,
      abs.tol = 1e-13)$value, numeric(1L)))
  if (value < 1e-12) approx else if (flip) log1p(-value) else log(value)
}
