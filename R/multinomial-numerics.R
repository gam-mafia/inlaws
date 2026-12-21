# The first category fixes the reference logit at zero. Remove one maximum
# before summing so log1p() retains the small tail when a category dominates.
.multinomial_prob <- function(eta) {
  logits <- cbind(rep(0, nrow(eta)), eta)
  maximum <- cbind(seq_len(nrow(logits)), max.col(logits, ties.method = "first"))
  logits <- logits - logits[maximum]
  mass <- exp(logits)
  mass[maximum] <- 0
  logp <- logits - log1p(rowSums(mass))
  list(p = exp(logp), logp = logp)
}

# Third and fourth derivatives of log-softmax are negative categorical
# cumulants. Group by index multiplicity to preserve factors of 1 - p in
# the tails. A Dirichlet-multinomial concentration index is outside p.
.inlaws_log_softmax_deriv <- function(index, p, complement) {
  if (any(index > ncol(p))) return(numeric(nrow(p)))
  distinct <- unique(index)
  multiplicity <- tabulate(match(index, distinct))
  distinct <- distinct[order(multiplicity, decreasing = TRUE)]
  a <- p[, distinct[1L]]
  q <- complement[, distinct[1L]]
  if (length(index) == 3L) {
    return(switch(length(distinct),
      -a * q * (q - a),
      a * p[, distinct[2L]] * (q - a),
      -2 * a * p[, distinct[2L]] * p[, distinct[3L]]))
  }
  switch(length(distinct),
    -a * q * (1 - 6 * a * q),
    {
      b <- p[, distinct[2L]]
      if (max(multiplicity) == 3L) a * b * (1 - 6 * a * q)
      else a * b * ((q - a) * (1 - 2 * b) + 2 * a * b)
    },
    -2 * a * p[, distinct[2L]] * p[, distinct[3L]] * (1 - 3 * a),
    6 * a * p[, distinct[2L]] * p[, distinct[3L]] * p[, distinct[4L]])
}

# At large totals the factorials and probability powers cancel near the
# mode. Conditional binomial masses use the stable evaluation in dbinom().
.multinomial_large_log_mass <- function(y, eta) {
  K <- ncol(eta)
  logits <- cbind(rep(0, nrow(y)), eta)
  remaining <- y[, K + 1L]
  tail_max <- logits[, K + 1L]
  tail_log_sum <- out <- numeric(nrow(y))
  for (j in K:1L) {
    difference <- logits[, j] - tail_max
    odds <- difference - tail_log_sum
    log_increment <- log1p(exp(-abs(odds)))
    log_rare <- -abs(odds) - log_increment
    rare <- exp(log_rare)
    reflect <- odds > 0
    successes <- ifelse(reflect, remaining, y[, j])
    failures <- ifelse(reflect, y[, j], remaining)
    remaining <- remaining + y[, j]

    regular <- rare >= .Machine$double.xmin
    out[regular] <- out[regular] +
      stats::dbinom(successes[regular], remaining[regular], rare[regular], log = TRUE)
    # Use log probabilities directly in the subnormal and underflow ranges.
    # Here log(1 - rare) is -rare to machine precision.
    tiny <- !regular
    out[tiny] <- out[tiny] - exp(log(failures[tiny]) + log_rare[tiny])
    observed <- tiny & successes > 0
    out[observed] <- out[observed] + lchoose(remaining[observed], successes[observed]) +
      successes[observed] * log_rare[observed]

    tail_log_sum <- pmax(0, tail_log_sum - pmax(0, difference)) + log_increment
    tail_max <- pmax(tail_max, logits[, j])
  }
  out
}

# Observation derivatives are packed in mgcv's lexicographic order. The
# counting constant contributes to l0 and l, and only l0 is unweighted.
.multinomial_deriv <- function(y, eta, wt = NULL, order = 2L, native = FALSE,
                               metric = NULL) {
  n <- nrow(y)
  K <- ncol(eta)
  wt <- if (is.null(wt)) rep(1, n) else rep_len(wt, n)
  defined <- rowSums(!is.finite(eta)) == 0L
  eta[!defined, ] <- 0
  pr <- .multinomial_prob(eta)
  total <- rowSums(y)
  large <- total > 1e5
  l0 <- numeric(n)
  if (any(large)) {
    l0[large] <- .multinomial_large_log_mass(y[large, , drop = FALSE],
      eta[large, , drop = FALSE])
  }
  small_counts <- y[!large, , drop = FALSE]
  logp <- pr$logp[!large, , drop = FALSE]
  logp[small_counts == 0] <- 0
  l0[!large] <- lgamma(total[!large] + 1) - rowSums(lgamma(small_counts + 1)) +
    rowSums(small_counts * logp)
  l0[!defined | is.nan(l0)] <- -Inf
  active <- wt > 0
  ret <- list(l = sum(wt[active] * l0[active]), l0 = l0)
  if (!order) return(ret)

  wt[!defined] <- 0
  p <- pr$p[, -1L, drop = FALSE]
  complement <- -expm1(pr$logp[, -1L, drop = FALSE])
  counts <- y[, -1L, drop = FALSE]
  ret$l1 <- wt * (counts * complement - (total - counts) * p)
  if (order == 1L) return(ret)

  wt_total <- wt * total
  if (native && order %in% 2:3) {
    d <- if (is.null(metric)) as.integer(order) else 2L
    packed <- .Call(C_mln_multinomial, p, complement, wt_total, d)
    ret$l2 <- packed[[1L]]
    if (d == 3L) ret$l3 <- packed[[2L]]
    if (!is.null(metric))
      ret$contracted <- .Call(C_mln_multinomial_trace, p, complement, wt_total, metric)
    return(ret)
  }
  l2 <- matrix(0, n, choose(K + 1L, 2L))
  col <- 0L
  for (i in seq_len(K)) for (j in i:K) {
    col <- col + 1L
    l2[, col] <- wt_total * p[, i] * if (i == j) -complement[, i] else p[, j]
  }
  ret$l2 <- l2
  if (order == 2L) return(ret)

  l3 <- matrix(0, n, choose(K + 2L, 3L))
  col <- 0L
  for (i in seq_len(K)) for (j in i:K) for (k in j:K) {
    col <- col + 1L
    l3[, col] <- wt_total * .inlaws_log_softmax_deriv(c(i, j, k), p, complement)
  }
  ret$l3 <- l3
  if (order == 3L) return(ret)

  l4 <- matrix(0, n, choose(K + 3L, 4L))
  col <- 0L
  for (i in seq_len(K)) for (j in i:K) for (k in j:K) for (l in k:K) {
    col <- col + 1L
    l4[, col] <- wt_total * .inlaws_log_softmax_deriv(c(i, j, k, l), p, complement)
  }
  ret$l4 <- l4
  ret
}
