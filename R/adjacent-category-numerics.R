.acat_design <- function(R) {
  category <- seq_len(R)
  design <- -outer(category, seq_len(R - 1L), `>`)
  design[, 1L] <- category - 1L
  design
}

.acat_log_prob <- function(eta, design) {
  R <- nrow(design)
  log_prob <- matrix(NA_real_, nrow(eta), R)
  defined <- rowSums(!is.finite(eta)) == 0L
  if (!any(defined)) return(log_prob)
  eta <- eta[defined, , drop = FALSE]
  n <- nrow(eta)
  q <- R - 1L

  # Scale only near the floating-point limit, where subtracting predictors
  # or adding gaps would otherwise overflow. Powers of two preserve the
  # differences of large, nearly equal predictors.
  large <- rowSums(abs(eta) > .Machine$double.xmax / (2 * R)) > 0
  scale <- rep(1, n)
  if (any(large)) {
    scale[large] <- 2^ceiling(log2(2 * R))
    eta[large, ] <- eta[large, , drop = FALSE] / scale[large]
  }
  # Keep a compensation for the gaps and their cumulative scores so small
  # differences survive both large common scores and cancellation.
  high <- low <- matrix(0, n, R)
  location <- eta[, 1L]
  high[, 2L] <- location
  for (j in seq_len(q)[-1L]) {
    threshold <- -eta[, j]
    gap <- location + threshold
    total <- high[, j] + gap
    high[, j + 1L] <- total
    low[, j + 1L] <- low[, j] + .acat_sum_error(location, threshold, gap) +
      .acat_sum_error(high[, j], gap, total)
  }

  # Subtract the two parts separately before restoring the original scale.
  # The correction can change which score is largest when the scores tie
  # to working precision. Split off the largest mass for log1p().
  peak <- cbind(seq_len(n), max.col(high, ties.method = "first"))
  score <- (high - high[peak]) + (low - low[peak])
  peak[, 2L] <- max.col(score, ties.method = "first")
  score <- ((high - high[peak]) + (low - low[peak])) * scale
  mass <- exp(score)
  mass[peak] <- 0
  log_prob[defined, ] <- score - log1p(rowSums(mass))
  log_prob
}

.acat_sum_error <- function(a, b, total) {
  larger_b <- abs(b) > abs(a)
  error <- (a - total) + b
  error[larger_b] <- (b[larger_b] - total[larger_b]) + a[larger_b]
  error
}

.acat_derivatives <- function(y, eta, wt, design, tri, order) {
  n <- nrow(eta)
  q <- ncol(eta)
  wt <- rep_len(if (is.null(wt)) 1 else wt, n)
  log_prob <- .acat_log_prob(eta, design)
  observed <- log_prob[cbind(seq_len(n), y)]
  l0 <- numeric(n)
  active <- wt > 0
  l0[active] <- wt[active] * observed[active]
  l0[is.na(l0)] <- -Inf
  out <- list(l = sum(l0), l0 = l0)
  if (!order) return(out)

  # The score is the difference between observed and expected category
  # statistics. Higher derivatives are negative joint cumulants of the
  # statistics. Center first at the modal category so its contribution to the
  # means is exactly zero even when its probability rounds to one.
  p <- exp(log_prob)
  defined <- !is.na(p[, 1L])
  p[!defined, ] <- 0
  wt[!defined] <- 0
  mode <- max.col(p, ties.method = "first")
  centered <- vector("list", q)
  l1 <- matrix(0, n, q)
  for (j in seq_len(q)) {
    delta <- rep(design[, j], each = n) - rep(design[mode, j], nrow(design))
    dim(delta) <- dim(p)
    expected <- rowSums(p * delta)
    l1[, j] <- (design[y, j] - design[mode, j] - expected) * wt
    centered[[j]] <- delta - expected
  }
  out$l1 <- l1
  if (order < 2L) return(out)

  # Store symmetric terms in mgcv's packed order and reuse covariances in
  # the fourth-order cumulant (fourth central moment minus three pairings).
  cov <- matrix(0, n, choose(q + 1L, 2L))
  for (i in seq_len(q)) for (j in i:q)
    cov[, tri$i2[i, j]] <- rowSums(p * centered[[i]] * centered[[j]])
  out$l2 <- -cov * wt
  if (order < 3L) return(out)

  l3 <- matrix(0, n, choose(q + 2L, 3L))
  for (i in seq_len(q)) for (j in i:q) {
    pair <- p * centered[[i]] * centered[[j]]
    for (k in j:q) l3[, tri$i3[i, j, k]] <- -rowSums(pair * centered[[k]])
  }
  out$l3 <- l3 * wt
  if (order < 4L) return(out)

  l4 <- matrix(0, n, choose(q + 3L, 4L))
  i2 <- tri$i2
  for (i in seq_len(q)) for (j in i:q) {
    pair <- p * centered[[i]] * centered[[j]]
    for (k in j:q) {
      triple <- pair * centered[[k]]
      for (l in k:q) {
        moment <- rowSums(triple * centered[[l]])
        l4[, tri$i4[i, j, k, l]] <- cov[, i2[i, j]] * cov[, i2[k, l]] +
          cov[, i2[i, k]] * cov[, i2[j, l]] + cov[, i2[i, l]] * cov[, i2[j, k]] - moment
      }
    }
  }
  out$l4 <- l4 * wt
  out
}
