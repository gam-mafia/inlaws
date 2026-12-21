# Adaptive Gauss-Hermite integration for multinomial logistic-normal counts.
# Given unnormalised rates r_j, integrate the product of independent Poisson
# masses with means exp(h)*r_j over dh, then multiply by N. The gamma integral
# gives the multinomial mass including the counting constant. Independent
# Gaussian log-rate errors can therefore be integrated one at a time.
.mln_rule <- function(n) {
  gh <- .logistic_normal_hermite(n)
  list(x = gh$nodes, logw = log(gh$weights) + gh$nodes^2 / 2)
}

# Solve x + v exp(x) = a + v y for the log rate at the conditional
# mode. Start on its upper side so Newton steps decrease monotonically.
.mln_mode <- function(a, y, v) {
  t <- a + v * y
  lv <- log(v)
  x <- pmin(t, log1p(pmax(t + lv, 0)) - lv)
  for (iter in 1:15) {
    rate <- exp(x)
    step <- (x - a + v * (rate - y)) / (1 + v * rate)
    x <- x - step
    if (max(abs(step)) < 1e-10) break
  }
  x
}

# Change the standardised coordinate from z to z - c*z^2 + c^2*z^3.
# This cancels the leading skew term in the exponent near the mode, while
# keeping a positive Jacobian on the whole line. Particularly useful at N=1.
.mln_grid <- function(rule, c) {
  z <- rep(rule$x, each = length(c))
  cz <- c * z
  list(delta = z * (1 - cz + cz^2),
       logw = rep(rule$logw, each = length(c)) + log1p(cz * (3 * cz - 2)))
}

.mln_normalise <- function(logw, n) {
  dim(logw) <- c(n, length(logw) / n)
  shift <- logw[cbind(seq_len(n), max.col(logw, ties.method = "first"))]
  prob <- exp(logw - shift)
  mass <- rowSums(prob)
  list(logmass = shift + log(mass), prob = prob / mass)
}

# Laplace locations and curvatures only place the outer quadrature nodes.
# The likelihood itself integrates both levels, including the reference.
.mln_log_rate_mode <- function(mu, y, sd) {
  n <- nrow(y)
  v <- sd^2
  total <- rowSums(y)
  top <- mu[cbind(seq_len(n), max.col(mu, ties.method = "first"))]
  h <- log(total) - top - log(rowSums(exp(mu - top)))
  for (iter in 1:12) {
    rate <- exp(.mln_mode(mu + h, y, v))
    b <- 1 / (1 + v * rate)
    info <- rowSums(rate * b)
    step <- rowSums(y - rate - 0.5 * (1 - b) * b) / info
    h <- h + step
    if (max(abs(step)) < 1e-6) break
  }
  list(h = h, rate = rate, b = b, info = info)
}

.mln_outer <- function(mu, y, sd, rule) {
  mode <- .mln_log_rate_mode(mu, y, sd)
  total <- rowSums(y)
  h <- mode$h
  width <- 1 / sqrt(mode$info)
  grid <- .mln_grid(rule, rowSums(mode$rate * mode$b^3) * width^3 / 6)
  list(h = h + width * grid$delta,
       logw = grid$logw + log(total * width * sqrt(2 * pi)))
}

# At each outer node integrate the category-specific log-rate error.
# Differentiate under the integral, then take posterior expectations.
# For a mean perturbation d, translate the Gaussian integration variable
# by -a*d standard deviations. This gives the same integral for every d
# but avoids cancellation for large counts. A log SD perturbation rescales
# the Gaussian density at fixed deviation, giving score z^2 - 1.
.mln_inner <- function(base, y, sd, rule, order, estimate) {
  if (.mln_stage() >= 1L) {
    ans <- .Call(C_mln_inner, as.double(base), as.double(y), as.double(sd),
                 rule$x, rule$logw, order, estimate)
    keys <- if (estimate) c("logmass", "m", "s", "mm", "ms", "ss",
                            "mmm", "mms", "mss", "sss") else
      c("logmass", "m", "mm", "mmm")
    names(ans) <- keys[seq_along(ans)]
    return(ans)
  }
  len <- length(base)
  v <- sd^2
  x <- .mln_mode(base, y, v)
  rate <- exp(x)
  b <- 1 / (1 + v * rate)
  width <- sqrt(b)
  grid <- .mln_grid(rule, (1 - b) * sd * width / 6)
  z <- sd * (y - rate) + width * grid$delta
  lograte <- x + sd * width * grid$delta
  lambda <- exp(lograte)
  lp <- y * lograte - lambda - lgamma(y + 1)
  if (any(y > 1e5)) {
    use <- lambda > .Machine$double.xmin
    lp[use] <- stats::dpois(rep_len(y, length(lambda))[use], lambda[use], log = TRUE)
  }
  w <- .mln_normalise(grid$logw + lp - 0.5 * z^2, len)
  out <- list(logmass = w$logmass + log(width))
  if (!order) return(out)
  # Far-tail rates can overflow when cubed, even though their posterior
  # weights have already underflowed to zero.
  lambda[w$prob == 0] <- 0
  avg <- function(x) rowSums(w$prob * x)
  a <- sd * rate * b
  g <- b * (y - lambda) + a * z
  out$m <- avg(g)
  g <- g - out$m
  if (estimate) {
    s <- z^2 - 1
    out$s <- avg(s)
    s <- s - out$s
  }
  if (order < 2L) return(out)
  gg <- -b^2 * lambda - a^2
  out$mm <- avg(gg + g^2)
  if (estimate) {
    gs <- -2 * a * z
    ss <- -2 * z^2
    out$ms <- avg(gs + g * s)
    out$ss <- avg(ss + s^2)
  }
  if (order < 3L) return(out)
  out$mmm <- avg(-b^3 * lambda + g * (3 * gg + g^2))
  if (estimate) {
    out$mms <- 2 * a^2 + avg(2 * g * gs + s * (gg + g^2))
    out$mss <- avg(-2 * gs + 2 * s * gs + g * (ss + s^2))
    out$sss <- avg(-2 * ss + s * (3 * ss + s^2))
  }
  out
}

# Group by observation after integrating the independent log rates.
# Conditional on h, only derivatives involving a single category and
# its log SD can be non-zero. Integrating h induces the remaining
# cross-terms via the covariance and third central moment of the scores.
.mln_block <- function(mu, y, sd, rule, order, group, tri, metric = NULL,
                       nthreads = 1L) {
  if (.mln_stage() >= 2L) {
    if (!is.double(mu)) storage.mode(mu) <- "double"
    if (!is.double(y)) storage.mode(y) <- "double"
    if (!is.double(sd)) storage.mode(sd) <- "double"
    if (is.null(metric)) {
      ans <- .Call(C_mln_block, mu, y, sd, rule$x, rule$logw, order, group, nthreads)
      names(ans) <- c("l0", "l1", "l2", "l3")[seq_along(ans)]
    } else {
      ans <- .Call(C_mln_block_trace, mu, y, sd, rule$x, rule$logw, group, metric, nthreads)
      names(ans) <- c("l0", "l1", "l2", "contracted")
    }
    return(ans)
  }
  n <- nrow(y)
  J <- ncol(y)
  K <- J - 1L
  k <- seq_len(K)
  estimate <- length(group) > 0L
  G <- if (estimate) max(group) else 0L
  p <- K + G
  outer <- .mln_outer(mu, y, sd, rule)
  h <- outer$h
  ii <- rep(seq_len(n), length(rule$x))
  nh <- length(ii)
  inner <- .mln_inner(as.vector(mu[ii, ] + h), as.vector(y[ii, ]),
                      as.vector(sd[ii, ]), rule, order, estimate)
  for (key in names(inner)) dim(inner[[key]]) <- c(nh, J)
  w <- .mln_normalise(outer$logw + rowSums(inner$logmass), n)
  out <- list(l0 = w$logmass)
  if (!order) return(out)

  grad <- inner$m[, k, drop = FALSE]
  if (estimate) {
    # group is in the same internal order as mu, with the reference last.
    # Derivatives involving only an SD accumulate over its categories.
    # Mixed log-ratio and SD partials involve just that logit's group.
    total <- function(x) {
      if (G == 1L) return(rowSums(x))
      if (G == J) return(x[, order(group), drop = FALSE])
      t(rowsum(t(x), group))
    }
    scale <- K + seq_len(G)
    mixed <- K + group[k]
    grad <- cbind(grad, total(inner$s))
  }
  out$l1 <- vapply(seq_len(p), function(j)
    rowSums(w$prob * grad[, j]), numeric(n))
  dim(out$l1) <- c(n, p)
  if (order < 2L) return(out)
  g <- grad - out$l1[ii, , drop = FALSE]
  # The packed Hessian order is (11, 12, ..., 1p, 22, ...).
  pair <- which(upper.tri(tri$i2, diag = TRUE), arr.ind = TRUE)
  pair <- pair[order(tri$i2[pair]), , drop = FALSE]
  d2 <- diag(tri$i2)
  hess <- inner$mm[, k, drop = FALSE]
  if (estimate) {
    d2 <- c(d2[k], tri$i2[cbind(k, mixed)], d2[scale])
    hess <- cbind(hess, inner$ms[, k, drop = FALSE], total(inner$ss))
  }
  out$l2 <- matrix(0, n, nrow(pair))
  if (order == 3L) {
    # Map a pair and a third index to each packed triple, once per block.
    ids <- rep(seq_len(nrow(pair)), p + 1L - pair[, 2L])
    first <- pair[ids, 1L]
    second <- pair[ids, 2L]
    third <- sequence(p + 1L - pair[, 2L], from = pair[, 2L])
    out$l3 <- matrix(0, n, length(ids))
    d3 <- tri$i3[cbind(k, k, k)]
    t3 <- inner$mmm[, k, drop = FALSE]
    if (estimate) {
      d3 <- c(d3, tri$i3[cbind(k, k, mixed)], tri$i3[cbind(k, mixed, mixed)],
              tri$i3[cbind(scale, scale, scale)])
      t3 <- cbind(t3, inner$mms[, k, drop = FALSE], inner$mss[, k, drop = FALSE],
                  total(inner$sss))
    }
  }
  for (i in seq_len(n)) {
    at <- seq.int(i, nh, by = n)
    wi <- w$prob[i, ]
    gi <- g[at, , drop = FALSE]
    hi <- hess[at, , drop = FALSE]
    h2 <- crossprod(gi, wi * gi)[pair]
    h2[d2] <- h2[d2] + drop(crossprod(wi, hi))
    out$l2[i, ] <- h2
    if (order == 3L) {
      gg <- gi[, pair[, 1L], drop = FALSE] * gi[, pair[, 2L], drop = FALSE]
      gg[, d2] <- gg[, d2, drop = FALSE] + hi
      cov <- matrix(0, p, nrow(pair))
      cov[, d2] <- crossprod(wi * gi, hi)
      val <- crossprod(wi * gi, gg)[cbind(third, ids)] +
        cov[cbind(first, tri$i2[cbind(second, third)])] +
        cov[cbind(second, tri$i2[cbind(first, third)])]
      val[d3] <- val[d3] + drop(crossprod(wi, t3[at, , drop = FALSE]))
      out$l3[i, ] <- val
    }
  }
  out
}

.mln_deriv <- function(y, eta, wt, family, order = 3L, retain = FALSE,
                       metric = NULL) {
  direct <- !is.null(metric)
  if (direct && (order != 3L || .mln_stage() < 2L || retain))
    stop("Direct contractions require native third derivatives without caching")
  n <- nrow(y)
  J <- ncol(y)
  K <- J - 1L
  eta <- as.matrix(eta)
  wt <- if (is.null(wt)) rep(1, n) else rep_len(wt, n)
  active <- wt > 0
  if (family$rank)
    return(.mln_factor_deriv(y, eta, wt, family, order, retain = retain, metric = metric))
  ref <- family$refcat
  if (is.character(ref)) ref <- match(ref, colnames(y))
  perm <- c(seq_len(J)[-ref], ref)
  estimate <- is.null(family$sigma)
  if (!estimate && all(family$sigma == 0))
    return(.multinomial_deriv(y[, c(ref, perm[-J]), drop = FALSE], eta, wt, order,
                              native = .mln_stage() >= 2L, metric = metric))
  mu <- cbind(eta[, seq_len(K), drop = FALSE], 0)
  group <- family$sd.group[perm]
  sd <- if (estimate) exp(eta[, K + group, drop = FALSE]) else
    matrix(rep_len(family$sigma, J)[perm], n, J, byrow = TRUE)
  ok <- rowSums(!is.finite(eta)) == 0 & rowSums(!is.finite(sd) | sd >= 1e4) == 0
  if (any(!ok & active)) return(list(l = -Inf, l0 = ifelse(ok, 0, -Inf)))
  mu[!ok, ] <- sd[!ok, ] <- 0
  # Native quadrature computes modes in blocks and accumulates moments
  # one row at a time. Unit weights (including the likelihoods at factor
  # nodes) allow writing directly into the result.
  if (.mln_stage() >= 2L && all(wt == 1)) {
    block <- .mln_block(mu, y[, perm, drop = FALSE], sd, family$rule,
                        order, group, family$tri, metric, family$nthreads)
    return(c(list(l = sum(block$l0)), block))
  }
  # Write directly to the final packed matrices. Stacking the entire set
  # of blocks before weighting can triple the peak storage for l3.
  p <- family$nlp
  l0 <- numeric(n)
  if (order >= 1L) l1 <- matrix(0, n, p)
  if (order >= 2L) l2 <- matrix(0, n, choose(p + 1L, 2L))
  if (order >= 3L) {
    third <- if (direct) "contracted" else "l3"
    l3 <- matrix(0, n, if (direct) p else choose(p + 2L, 3L))
  }
  # Keep the outer Newton stopping groups in sync with mln_block() in C.
  size <- max(1L, floor(2e5 / (J * family$nodes^2)))
  for (start in seq.int(1L, n, by = size)) {
    ix <- seq.int(start, min(start + size - 1L, n))
    block <- .mln_block(
      mu[ix, , drop = FALSE], y[ix, perm, drop = FALSE], sd[ix, , drop = FALSE],
      family$rule, order, group, family$tri, if (direct) metric[ix, , drop = FALSE],
      family$nthreads)
    l0[ix] <- block$l0
    if (order >= 1L) l1[ix, ] <- wt[ix] * block$l1
    if (order >= 2L) l2[ix, ] <- wt[ix] * block$l2
    if (order >= 3L) l3[ix, ] <- wt[ix] * block[[third]]
  }
  result <- list(l = sum(wt[active] * l0[active]), l0 = l0)
  if (order >= 1L) result$l1 <- l1
  if (order >= 2L) result$l2 <- l2
  if (order >= 3L) result[[third]] <- l3
  result
}
