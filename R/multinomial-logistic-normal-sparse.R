# Nested Smolyak quadrature for three independent standard normals.
# The one-dimensional rules have 1, 3 and 9 nodes at levels 0, 1 and 2.
.mln_sparse_grid <- function(level) {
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
  # The third axis telescopes to a single rule. Levels 4 and 5 allow
  # all nine pairs of levels on the first two axes.
  delta <- rule
  delta[, 2:3] <- rule[, 2:3] - rule[, 1:2]
  ix <- as.matrix(expand.grid(1:9, 1:9, 1:9))
  weights <- numeric(nrow(ix))
  for (i in 0:2) for (j in 0:2) {
    k <- min(2L, level - i - j)
    weights <- weights + delta[ix[, 1L], i + 1L] * delta[ix[, 2L], j + 1L] *
      rule[ix[, 3L], k + 1L]
  }
  keep <- weights != 0
  list(nodes = matrix(axis[ix[keep, ]], ncol = 3L),
       weights = weights[keep] / sum(weights))
}

# Store the fixed rule once per family. Sorting positive nodes first
# permits stable incremental subtraction when the rule is sliced.
.mln_sparse_rule <- function(level) {
  grid <- .mln_sparse_grid(level)
  ix <- order(grid$weights < 0)
  nodes <- grid$nodes[ix, , drop = FALSE]
  w <- grid$weights[ix]
  list(nodes = nodes, logw = log(abs(w)) + rowSums(nodes^2) / 2,
       signs = sign(w))
}

.mln_factor_count <- function(family) {
  if (!is.null(family$sparse.grid)) nrow(family$sparse.grid$nodes)
  else if (family$rank) family$factor_nodes^family$rank else 0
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
