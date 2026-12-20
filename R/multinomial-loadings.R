# The logits are [I L] times the vector of direct predictors and scores.
# Keep the predictors separate in mgcv so each can have its own penalties.
.multinomial_logits <- function(eta, loadings) {
  if (is.null(loadings)) return(eta)
  K <- nrow(loadings)
  if (!is.matrix(eta) || ncol(eta) != K + ncol(loadings))
    stop("Expected K direct predictors followed by one score per loading column",
         call. = FALSE)
  eta[, seq_len(K), drop = FALSE] +
    tcrossprod(eta[, K + seq_len(ncol(loadings)), drop = FALSE], loadings)
}

# For a packed derivative of order r, first place the entries with r direct
# indices. Then contract one index at a time with a loading column. For
# example D(i,s,t) = sum_j L[j,t] D(i,s,j) uses previously computed D(i,s,j).
# Symmetry allows us to use sorted prefixes and append only a final index
# at least as large as the last prefix index. No dense Kronecker products.
.inlaws_loading_plan <- function(K, d, index, r) {
  p <- K + d
  prefix <- utils::combn(p + r - 2L, r - 1L) - (seq_len(r - 1L) - 1L)
  last <- prefix[r - 1L, ]
  scores <- colSums(prefix > K)
  # The first array dimension varies fastest. Hold the remaining r-1
  # dimensions fixed, using symmetry to look up unsorted indices.
  offset <- colSums((prefix - 1L) * p ^ seq_len(r - 1L))
  direct <- unlist(lapply(seq_len(K), function(j) index[offset[last <= j] + j]))
  blocks <- list()
  for (s in 0:(r - 1L)) for (j in seq_len(d)) {
    base <- offset[scores == s & last <= K + j]
    blocks[[length(blocks) + 1L]] <- list(
      from = matrix(index[as.vector(outer(base, seq_len(K), "+"))], nrow = length(base)),
      to = index[base + K + j], score = j)
  }
  list(direct = sort(direct), blocks = blocks, size = choose(p + r - 1L, r))
}

# Like the family's packed indices, build only the orders requested by the
# optimiser. In particular BFGS never needs the fourth-order plan.
.inlaws_loading_plans <- function(K, d, tri) {
  force(K)
  force(d)
  force(tri)
  plans <- new.env(parent = emptyenv())
  delayedAssign("l2", .inlaws_loading_plan(K, d, tri$i2, 2L), assign.env = plans)
  delayedAssign("l3", .inlaws_loading_plan(K, d, tri$i3, 3L), assign.env = plans)
  delayedAssign("l4", .inlaws_loading_plan(K, d, tri$i4, 4L), assign.env = plans)
  plans
}

.inlaws_loading_deriv <- function(z, loadings, plans, order) {
  if (!order) return(z)
  z$l1 <- cbind(z$l1, z$l1 %*% loadings)
  if (order == 1L) return(z)
  n <- nrow(z$l1)
  # Limit the temporary matrix for each contraction to about 8 MB.
  chunk <- max(1L, floor(1e6 / (n * nrow(loadings))))
  for (key in paste0("l", 2:order)) {
    plan <- plans[[key]]
    out <- matrix(0, n, plan$size)
    out[, plan$direct] <- z[[key]]
    for (block in plan$blocks) {
      for (start in seq.int(1L, length(block$to), by = chunk)) {
        ix <- start:min(length(block$to), start + chunk - 1L)
        x <- out[, as.vector(block$from[ix, , drop = FALSE]), drop = FALSE]
        dim(x) <- c(n * length(ix), nrow(loadings))
        out[, block$to[ix]] <- x %*% loadings[, block$score]
      }
    }
    z[[key]] <- out
  }
  z
}
