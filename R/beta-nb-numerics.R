.beta_nb_log_mass <- function(y, size, alpha, beta) {
  # The mass is symmetric in size and beta. Use the smaller shape in the
  # binomial coefficient and in the shift of the first beta argument.
  small <- pmin(size, beta)
  large <- pmax(size, beta)
  log_choose <- -lbeta(small, y + 1) - log(small + y)
  log_choose[y == 0] <- 0
  log_mass <- log_choose + (lbeta(alpha + small, large + y) - lbeta(alpha, large))

  # If both mixing shapes are large relative to their shifts, the two
  # log beta terms can be large and nearly equal. Expand the ratio using a
  # beta function for each shift instead.
  shifted <- which(pmin(alpha, large) > 100 * pmax(small, y))
  if (length(shifted)) {
    a <- rep_len(alpha, length(log_mass))[shifted]
    b <- rep_len(large, length(log_mass))[shifted]
    r <- rep_len(small, length(log_mass))[shifted]
    z <- rep_len(y, length(log_mass))[shifted]
    ratio <- lbeta(a + b, r) - lbeta(a, r)
    positive <- z > 0
    ratio[positive] <- ratio[positive] +
      (lbeta(a[positive] + b[positive] + r[positive], z[positive]) -
         lbeta(b[positive], z[positive]))
    log_mass[shifted] <- log_choose[shifted] + ratio
  }
  concentrated <- which(pmin(y, alpha, small) >= 1e5 & pmax(y, alpha, large) >= 1e8)
  if (length(concentrated)) {
    cell <- cbind(y = rep_len(y, length(log_mass))[concentrated],
      r = rep_len(small, length(log_mass))[concentrated],
      b = rep_len(large, length(log_mass))[concentrated],
      a = rep_len(alpha, length(log_mass))[concentrated])
    central <- .beta_nb_concentrated_mass(cell)
    log_mass[concentrated[!is.na(central)]] <- central[!is.na(central)]
  }
  pmin(log_mass, 0)
}

# For large shapes and counts near the center, rewrite the Stirling
# expansion as the deviance of a 2 by 2 table with cells y, r, b, alpha.
# The four deviations from independence have the same absolute value.
.beta_nb_concentrated_mass <- function(cell) {
  total <- rowSums(cell)
  delta <- cell[, 2L] * (cell[, 3L] / total) - cell[, 1L] * (cell[, 4L] / total)
  near <- is.finite(total) & rowSums(abs(delta) <= cell / 10) == 4L
  ans <- rep.int(NA_real_, nrow(cell))
  if (!any(near)) return(ans)
  x <- cell[near, , drop = FALSE]
  total <- total[near]
  margin <- cbind(x[, 1L] + x[, 2L], x[, 3L] + x[, 4L],
                  x[, 1L] + x[, 3L], x[, 2L] + x[, 4L])
  deviation <- outer(delta[near], c(-1, 1, 1, -1))
  ratio <- deviation / x
  v <- ratio / (2 - ratio)
  series <- v^3 / 3
  for (k in seq.int(5L, 15L, by = 2L)) series <- series + v^k / k
  deviance <- rowSums(deviation * v + x * (2 * series))
  correction <- (rowSums(1 / margin) - 1 / total - rowSums(1 / x)) / 12
  ans[near] <- -deviance - log(x[, 1L]) + correction +
    (log(total) + rowSums(log(x)) - rowSums(log(margin)) - log(2 * pi)) / 2
  ans
}

# Scaled differences x^k [psi^(k-1)(x+h) - psi^(k-1)(x)]. Scaling keeps
# intermediate powers of small shapes out of the likelihood derivatives.
.beta_nb_psi_difference <- function(x, h, order) {
  ans <- matrix(0, length(x), order)
  small <- x < 1
  medium <- x >= 1 & x < 64
  large <- x >= 64
  a <- x[small]
  b <- a + h[small]
  log_ratio <- log1p(h[small] / a)
  for (k in seq_len(order)) {
    derivative <- k - 1L
    # Shift past the pole of psi at zero with its recurrence.
    ans[small, k] <- a^k * (psigamma(b + 1, derivative) - psigamma(a + 1, derivative)) -
      (-1)^k * factorial(derivative) * (-expm1(-k * log_ratio))
    a1 <- x[medium]
    ans[medium, k] <- a1^k * (psigamma(a1 + h[medium], derivative) - psigamma(a1, derivative))
  }
  if (any(large)) {
    a <- x[large]
    ratio <- log1p(h[large] / a)
    ans[large, ] <- .beta_nb_psi_asymptotic(a, order, ratio)
  }
  ans
}

# Terms from the differentiated asymptotic expansion of psi(x). With a log
# ratio, compute the change in each inverse power directly.
.beta_nb_psi_asymptotic <- function(x, order, ratio = NULL) {
  power <- c(1, 2, 4, 6, 8, 10)
  coefficient <- c(-1/2, -1/12, 1/120, -1/252, 1/240, -1/132)
  scaled <- outer(1 / x, power - 1L, `^`)
  ans <- matrix(0, length(x), order)
  ans[, 1L] <- if (is.null(ratio)) x * log(x) else x * ratio
  for (k in seq_len(order)) {
    term <- scaled
    if (!is.null(ratio)) term <- term * expm1(-outer(ratio, power + k - 1L))
    ans[, k] <- ans[, k] + drop(term %*% coefficient)
    if (k > 1L) {
      leading <- if (is.null(ratio)) 1 else expm1(-(k - 1L) * ratio)
      ans[, k] <- ans[, k] + ((-1)^(k - 2L) * factorial(k - 2L) * leading) * x
    }
    coefficient <- -coefficient * (power + k - 1L)
  }
  ans
}

# The mixed derivatives involving both size and beta include only the
# negative log Gamma of the total shape, so no psi difference is needed.
.beta_nb_psi_total <- function(x, order) {
  ans <- matrix(0, length(x), order)
  small <- x < 1
  medium <- x >= 1 & x < 64
  large <- x >= 64
  for (k in 2:order) {
    ans[small, k] <- x[small]^k * psigamma(x[small] + 1, k - 1L) -
      (-1)^k * factorial(k - 1L)
    ans[medium, k] <- x[medium]^k * psigamma(x[medium], k - 1L)
  }
  if (any(large)) ans[large, ] <- .beta_nb_psi_asymptotic(x[large], order)
  ans
}

# For log(shape), an order-d derivative is a linear combination of
# shape^k times the k-th natural derivative, with Stirling numbers as the
# coefficients. Combine these terms before packing indices for mgcv.
.beta_nb_deriv <- function(y, eta, wt = NULL, order = 2L) {
  n <- length(y)
  wt <- if (is.null(wt)) rep.int(1, n) else rep_len(wt, n)
  shape <- exp(eta)
  active <- wt > 0
  good <- rowSums(is.finite(shape) & shape > 0) == 3L &
    is.finite(y + rowSums(shape))
  fit <- which(active & good)
  l0 <- rep.int(-Inf, n)
  l0[!active] <- 0
  y <- y[fit]
  shape <- shape[fit, , drop = FALSE]
  r <- shape[, 1L]
  a <- shape[, 2L]
  b <- shape[, 3L]
  l0[fit] <- .beta_nb_log_mass(y, r, a, b)
  ret <- list(l = sum(wt[active] * l0[active]), l0 = l0)
  if (order == 0L) return(ret)

  ar <- a + r
  ab <- a + b
  total <- ar + b + y
  pair_ar <- -.beta_nb_psi_difference(ar, b + y, order)
  pair_ab <- -.beta_nb_psi_difference(ab, r + y, order)
  k <- seq_len(order)
  r_ar <- outer(r / ar, k, `^`)
  a_ar <- outer(a / ar, k, `^`)
  a_ab <- outer(a / ab, k, `^`)
  b_ab <- outer(b / ab, k, `^`)
  pure <- list(
    .beta_nb_psi_difference(r, y, order) + r_ar * pair_ar,
    .beta_nb_psi_difference(a, r, order) + a_ab * pair_ab,
    .beta_nb_psi_difference(b, y, order) + b_ab * pair_ab)
  stirling <- rbind(c(1, 0, 0, 0), c(1, 1, 0, 0), c(1, 3, 1, 0), c(1, 7, 6, 1))
  if (order >= 2L) {
    psi_total <- -.beta_nb_psi_total(total, order)
    ratio_total <- lapply(seq_len(3L), function(j) outer(shape[, j] / total, k, `^`))
  }
  for (d in seq_len(order)) {
    ld <- matrix(0, n, choose(d + 2L, 2L))
    column <- 0L
    for (i in d:0L) for (j in (d - i):0L) {
      multiplicity <- c(i, j, d - i - j)
      terms <- which(multiplicity > 0L)
      column <- column + 1L
      if (length(terms) == 1L) {
        value <- drop(pure[[terms]][, seq_len(d), drop = FALSE] %*% stirling[d, seq_len(d)])
      } else {
        value <- numeric(length(fit))
        for (p in seq_len(max(1L, i))) {
          for (q in seq_len(max(1L, j))) {
            for (s in seq_len(max(1L, multiplicity[3L]))) {
              power <- c(p, q, s) * (multiplicity > 0L)
              k_sum <- sum(power)
              term <- if (identical(terms, c(1L, 2L))) {
                pair_ar[, k_sum] * r_ar[, p] * a_ar[, q]
              } else if (identical(terms, c(2L, 3L))) {
                pair_ab[, k_sum] * a_ab[, q] * b_ab[, s]
              } else {
                z <- psi_total[, k_sum]
                for (t in terms) z <- z * ratio_total[[t]][, power[t]]
                z
              }
              value <- value + term * prod(stirling[cbind(multiplicity[terms], power[terms])])
            }
          }
        }
      }
      ld[fit, column] <- wt[fit] * value
    }
    ret[[paste0("l", d)]] <- ld
  }
  ret
}

.beta_nb_stan_log_parameters <- function(eta) {
  cbind(size = eta[, 2L], alpha = .bb_softplus(eta[, 3L]),
        beta = eta[, 1L] - eta[, 2L] + eta[, 3L])
}

.beta_nb_mean_deriv <- function(y, eta, wt = NULL, order = 2L) {
  out <- .beta_nb_deriv(y, .beta_nb_stan_log_parameters(eta), wt, order)
  if (order == 0L) return(out)

  keys <- paste0("l", seq_len(order))
  stan <- out[keys]
  # Partial Bell polynomials for derivatives of log(alpha) = softplus(eta3).
  p <- stats::plogis(eta[, 3L])
  dp <- p * stats::plogis(-eta[, 3L])
  d2p <- dp * (1 - 2 * p)
  d3p <- dp * (1 - 6 * dp)
  chain <- list(list(1), list(p), list(dp, p^2),
    list(d2p, 3 * p * dp, p^3),
    list(d3p, 4 * p * d2p + 3 * dp^2, 6 * p^2 * dp, p^4))

  # On Stan's log scale, the mean derivative is a beta derivative and the
  # size derivative is a size derivative minus a beta derivative. Split the
  # shape derivatives between the linear log(beta) and nonlinear log(alpha)
  # terms, and apply the Bell polynomials to the latter.
  for (d in seq_len(order)) {
    ld <- matrix(0, length(y), choose(d + 2L, 2L))
    col <- 0L
    for (mean_degree in d:0L) for (size_degree in (d - mean_degree):0L) {
      shape_degree <- d - mean_degree - size_degree
      value <- numeric(length(y))
      for (r in 0:size_degree) for (h in 0:shape_degree) {
        weight <- (-1)^(size_degree - r) * choose(size_degree, r) *
          choose(shape_degree, h)
        b <- d - r - h
        alpha_chain <- chain[[h + 1L]]
        for (k in seq_along(alpha_chain)) {
          a <- if (h == 0L) 0L else k
          # The packed tensor lists the r blocks in decreasing order,
          # with b increasing from zero within each block.
          j <- (a + b) * (a + b + 1L) / 2L + b + 1L
          value <- value + weight * alpha_chain[[k]] * stan[[r + a + b]][, j]
        }
      }
      col <- col + 1L
      ld[, col] <- value
    }
    out[[keys[d]]] <- ld
  }
  out
}
