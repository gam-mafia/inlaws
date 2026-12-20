# A short multinomial fit removes variation explained by the mean predictors
# before looking for a factor. Work on count proportions, including zeros.
# The pooled starting probabilities are positive by response validation.
.mln_factor_pilot <- function(r, w, ref, X, offset, E) {
  J <- ncol(r)
  pooled <- colSums(w * r) / sum(w)
  pooled <- pmax(pooled, .Machine$double.eps)
  if (is.null(X)) {
    if (!length(offset)) return(matrix(pooled, nrow(r), J, byrow = TRUE))
    # The null model retains the formula offsets and refits the intercepts.
    X <- matrix(1, nrow(r), J - 1L)
    attr(X, "lpi") <- as.list(seq_len(J - 1L))
  }

  # Keep shared coefficients shared. The scale and loading blocks play no
  # role in this pilot.
  jj <- attr(X, "lpi")[seq_len(J - 1L)]
  cols <- unique(unlist(jj, use.names = FALSE))
  x <- X[, cols, drop = FALSE]
  jj <- lapply(jj, match, table = cols)
  attr(x, "lpi") <- jj
  off <- .dirichlet_eta(x, numeric(length(cols)), offset)
  if (all(off == 0) && all(x == 1))
    return(matrix(pooled, nrow(r), J, byrow = TRUE))
  off <- sweep(off, 2L, log(pooled[-ref]) - log(pooled[ref]), "+")
  if (!length(cols)) return(.logistic_normal_center(off, ref))

  # Downweight the initial penalty. A large trial smoothing parameter
  # can otherwise leave nearly the entire trend in the residuals.
  penalty <- if (is.null(E)) matrix(0, 0L, length(cols)) else
    E[, cols, drop = FALSE] / sqrt(sum(w))
  scale <- sqrt(colSums(w * x^2) + colSums(penalty^2))
  scale[scale == 0] <- 1
  x <- sweep(x, 2L, scale, "/")
  penalty <- sweep(penalty, 2L, scale, "/")
  response <- r[, c(ref, seq_len(J)[-ref]), drop = FALSE]
  loss <- function(b, gradient = FALSE) {
    pr <- .multinomial_prob(off + .dirichlet_eta(x, b, NULL))
    eb <- drop(penalty %*% b)
    if (!gradient) return(-sum(w * response * pr$logp) + sum(eb^2) / 2)
    g <- drop(crossprod(penalty, eb))
    for (j in seq_along(jj)) {
      ix <- jj[[j]]
      residual <- w * (pr$p[, j + 1L] - response[, j + 1L])
      g[ix] <- g[ix] + drop(crossprod(x[, ix, drop = FALSE], residual))
    }
    g
  }
  fit <- stats::optim(numeric(length(cols)), loss, function(b) loss(b, TRUE),
                      method = "L-BFGS-B", control = list(maxit = 75L))
  .logistic_normal_center(off + .dirichlet_eta(x, fit$par, NULL), ref)
}

# Zero loadings are a stationary point. Estimate directions in centred
# logit coordinates, then express them relative to the selected reference.
.mln_factor_pilot_matrix <- function(y, wt, family, X = NULL, offset = NULL, E = NULL) {
  J <- ncol(y)
  q <- family$rank
  ref <- family$refcat
  if (is.null(wt)) wt <- rep(1, nrow(y))
  total <- rowSums(y)
  r <- y / total
  # Counting precision matters most at small totals. Cap the influence
  # of deep samples, since each still contains just one composition.
  w <- (wt / max(wt)) * total / (total + J)
  p <- .mln_factor_pilot(r, J * w, ref, X, offset, E)

  # For h a small logit perturbation, delta p / p = h - sum(p * h).
  # Limit amplification in cells with less than one expected count.
  # Subtract multinomial noise using the unbiased within-row covariance
  # (diag(r) - r r') / (N - 1) before centring the logits.
  keep <- wt > 0 & total > 1
  w <- w[keep] / sum(w[keep])
  total <- total[keep]
  p <- p[keep, , drop = FALSE]
  r <- r[keep, , drop = FALSE]
  inv <- 1 / pmax(p, 1 / total)
  residual <- (r - p) * inv
  observed <- r * inv
  u <- w / (total - 1)
  V <- crossprod(residual, w * residual) + crossprod(observed, u * observed)
  diag(V) <- diag(V) - colSums(u * observed * inv)
  P <- diag(J) - 1 / J
  V <- P %*% V %*% P

  # Project away the constant direction before extracting multiple factors.
  # Even when several estimated eigenvalues are nonpositive we need a set
  # of independent, nonconstant directions to initialise the optimiser.
  if (q > 1L) {
    U <- stats::contr.helmert(J)
    U <- sweep(U, 2L, sqrt(colSums(U^2)), "/")
  }

  # Alternate between the leading directions and the group variances.
  # For A = P diag(v) P, tr(A) = (J-1) mean(v) and
  # A[j,j] = (1-2/J) v[j] + mean(v)/J.
  h <- matrix(0, J, q)
  group <- family$sd.group
  if (!length(group)) v <- rep_len(family$sigma, J)^2
  for (iter in seq_len(if (length(group)) 5L else 1L)) {
    if (length(group)) {
      d <- diag(V) - rowSums(h^2)
      raw <- (d - sum(d) / (J * (J - 1))) / (1 - 2 / J)
      v <- pmax(0, (rowsum(raw, group)[, 1L] / tabulate(group))[group])
    }
    A <- V - P %*% (v * P)
    if (q > 1L) A <- crossprod(U, A %*% U)
    eig <- eigen(A, symmetric = TRUE)
    direction <- eig$vectors[, seq_len(q), drop = FALSE]
    if (q > 1L) direction <- U %*% direction
    h <- sweep(direction, 2L, sqrt(pmax(0, eig$values[seq_len(q)])), "*")
  }

  # A weak or absent signal still needs a nonzero start. Bound the
  # initial spread to keep the first quadrature evaluation well scaled.
  for (j in seq_len(q)) {
    if (diff(range(h[, j])) < 1e-8)
      h[, j] <- if (q == 1L) seq(-1, 1, length.out = J) * 0.1 else direction[, j] * 0.1
    spread <- diff(range(h[, j]))
    h[, j] <- h[, j] * min(1.2, max(0.15, spread)) / spread
  }
  sweep(h[-ref, , drop = FALSE], 2L, h[ref, ], "-")
}

.mln_factor_start <- function(y, wt, family, X = NULL, offset = NULL, E = NULL) {
  if (family$rank > 1L && !is.null(X)) return(family$loading.start)
  B <- .mln_factor_pilot_matrix(y, wt, family, X, offset, E)
  if (family$rank == 1L) {
    loadings <- drop(B)
    return(loadings * sign(loadings[which.max(abs(loadings))]))
  }
  # The null fit uses the same fixed zero locations as the fitted model.
  B <- .mln_factor_triangular(B, family$anchors)
  B[family$loading.map]
}
