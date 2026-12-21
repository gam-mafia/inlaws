# Nested Smolyak quadrature for independent standard normals.
# The one-dimensional rules have 1, 3 and 9 nodes at levels 0, 1 and 2.
.mln_sparse_grid <- function(level, rank = 3L) {
  # For S = Z^2, extend the shared nodes 0 and 3. The cubic P supplying
  # three new roots solves E[S^k (S - 3) P(S)] = 0 for k = 1, 2, 3.
  # Matching the first five moments of S then integrates Z to degree 15.
  roots <- polyroot(c(-78.75, 157.5, -26.25, 1))
  s <- c(0, 3, sort(Re(roots)))
  w <- solve(outer(0:4, s, function(k, x) x^k), c(1, 1, 3, 15, 105))
  rule <- cbind(c(1, 0, 0, 0, 0), c(2 / 3, 1 / 3, 0, 0, 0), w)
  # Split the nonzero nodes equally between their two signs.
  axis <- c(sqrt(s), -sqrt(s[-1L]))
  rule[-1L, ] <- rule[-1L, ] / 2
  rule <- rbind(rule, rule[-1L, ])

  # Sum products of rule differences with total level at most 'level'.
  # The last axis telescopes to a single rule. Stop once the total
  # level is exhausted. Visit the other axes in a fixed order.
  delta <- rule
  delta[, 2:3] <- rule[, 2:3] - rule[, 1:2]
  ix <- as.matrix(expand.grid(rep(list(1:9), rank), KEEP.OUT.ATTRS = FALSE))
  # A point can contribute only if the sum of its entry levels fits.
  entry <- c(0L, 1L, 2L, 2L, 2L, 1L, 2L, 2L, 2L)
  keep <- rowSums(matrix(entry[ix], ncol = rank)) <= level
  ix <- ix[keep, , drop = FALSE]
  weights <- magnitude <- numeric(nrow(ix))
  add <- function(j, budget, terms) {
    if (j == rank) {
      value <- terms * rule[ix[, j], min(2L, budget) + 1L]
      weights <<- weights + value
      magnitude <<- magnitude + abs(value)
    } else for (k in 0:min(2L, budget))
      add(j + 1L, budget - k, terms * delta[ix[, j], k + 1L])
  }
  add(1L, level, 1)
  # At rank five some terms cancel exactly in real arithmetic. Remove
  # round-off relative to the contributions at that point, preserving
  # genuinely small weights in the tails.
  keep <- abs(weights) > 64 * .Machine$double.eps * magnitude
  list(nodes = matrix(axis[ix[keep, , drop = FALSE]], ncol = rank),
       weights = weights[keep] / sum(weights))
}

# Store the fixed rule once per family. Sorting positive nodes first
# permits stable incremental subtraction when the rule is sliced.
.mln_sparse_rule <- function(level, rank = 3L) {
  grid <- .mln_sparse_grid(level, rank)
  ix <- order(grid$weights < 0)
  nodes <- grid$nodes[ix, , drop = FALSE]
  w <- grid$weights[ix]
  list(nodes = nodes, logw = log(abs(w)) + rowSums(nodes^2) / 2,
       signs = sign(w))
}

# At high orders the Hermite eigensolver may return zero tail weights.
# Count the nodes actually retained, both for indexing and cache sizing.
.mln_factor_count <- function(family, rule = .mln_rule(family$factor_nodes)) {
  if (!is.null(family$sparse.grid)) nrow(family$sparse.grid$nodes)
  else if (family$rank) length(rule$x)^family$rank else 0
}

# Starting from absolute contributions normalised to sum to one, recover
# the signed integral and the weights for integrating conditional moments.
# A small net contribution amplifies rounding error by its reciprocal.
.mln_signed <- function(post, signs) {
  neg <- signs < 0
  prob <- post$prob
  prob[, neg] <- -prob[, neg, drop = FALSE]
  net <- rowSums(prob)
  if (any(!is.finite(net) | net <= sqrt(.Machine$double.eps)))
    stop("Nonpositive or unstable sparse quadrature mass. Refit with sparse_level = NULL.",
         call. = FALSE)
  list(logmass = post$logmass + log(net), prob = prob / net)
}
