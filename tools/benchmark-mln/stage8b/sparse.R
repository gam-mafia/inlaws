# Smolyak combination of standard-normal rules. By default level j uses
# Gauss-Hermite order 2*j + 1. The nested option uses 1, 3 and then 9 nodes,
# repeating the 9-point rule at all higher levels. Level zero is the origin.
# Apply the per-observation mode and curvature transform afterwards.
# Signed weights must stay signed when accumulating likelihoods and moments.
mln_sparse_rule <- function(rank, level, nested = FALSE) {
  count <- function(x, lower) {
    is.numeric(x) && length(x) == 1L && is.finite(x) &&
      x >= lower && x == floor(x)
  }
  stopifnot(count(rank, 1), count(level, 0), is.logical(nested),
    length(nested) == 1L, !is.na(nested))

  # Enumerate indices with a given sum without expanding a full hypercube.
  compositions <- function(total, d) {
    if (d == 1L) return(matrix(total, 1L))
    do.call(rbind, lapply(0:total, function(i) {
      cbind(i, compositions(total - i, d - 1L))
    }))
  }
  hermite <- getFromNamespace(".logistic_normal_hermite", "inlaws")
  if (nested) {
    # Extend the three-node rule to degree 15. For S = Z^2, solve
    # E[S^k (S - 3) P(S)] = 0 for k = 1, 2, 3 to get the monic cubic P.
    three <- hermite(3L)
    roots <- polyroot(c(-78.75, 157.5, -26.25, 1))
    stopifnot(max(abs(Im(roots))) < 1e-12, all(Re(roots) > 0))
    positive <- sort(c(three$nodes[1L], sqrt(Re(roots))))
    # Weights of S from the first five even moments of Z. Split each
    # nonzero weight equally across the two signs.
    V <- outer(0:4, c(0, positive^2), function(k, s) s^k)
    w <- solve(V, c(1, 1, 3, 15, 105))
    nine <- list(nodes = c(rev(positive), 0, -positive),
      weights = c(rev(w[-1L]) / 2, w[1L], w[-1L] / 2))
    level <- min(level, 2L * rank)
    rules <- list(hermite(1L), three, nine)[pmin(0:level, 2L) + 1L]
  } else {
    rules <- lapply(2L * (0:level) + 1L, hermite)
  }
  # Use integer keys so coalescing shared nodes requires no decimal rounding.
  axis <- unique(unlist(lapply(rules, "[[", "nodes")))
  ids <- lapply(rules, function(r) match(r$nodes, axis))
  block <- function(index, coefficient) {
    grid <- expand.grid(lapply(rules[index], function(r) seq_along(r$nodes)),
      KEEP.OUT.ATTRS = FALSE)
    w <- coefficient
    for (j in seq_len(rank)) {
      i <- index[j]
      w <- w * rules[[i]]$weights[grid[[j]]]
      grid[[j]] <- ids[[i]][grid[[j]]]
    }
    cbind(as.matrix(grid), w)
  }
  blocks <- lapply(0:min(level, rank - 1L), function(k) {
    indices <- compositions(level - k, rank) + 1L
    coefficient <- (-1)^k * choose(rank - 1L, k)
    do.call(rbind, lapply(seq_len(nrow(indices)), function(i) {
      block(indices[i, ], coefficient)
    }))
  })
  all <- do.call(rbind, blocks)
  index <- all[, seq_len(rank), drop = FALSE]
  key <- do.call(paste, as.data.frame(index))
  w <- all[, rank + 1L]
  sums <- rowsum(cbind(w, abs(w)), key, reorder = FALSE)
  # Drop numerical zeros relative to the contributions at each node.
  keep <- abs(sums[, 1L]) > 64 * .Machine$double.eps * sums[, 2L]
  unique_index <- index[!duplicated(key), , drop = FALSE]
  nodes <- matrix(axis[unique_index[keep, , drop = FALSE]], ncol = rank)
  weights <- sums[keep, 1L]
  stopifnot(abs(sum(weights) - 1) < 1e-12 * sum(abs(weights)))
  list(nodes = nodes, weights = unname(weights / sum(weights)))
}
