# Each column pivot of t(B) selects the row with the largest remaining
# length after projecting out the earlier pivots. Rows index non-reference
# categories. Select them once at setup and keep them fixed during fitting.
.mln_factor_anchors <- function(B) {
  qr(t(B), LAPACK = TRUE)$pivot[seq_len(ncol(B))]
}

# For the selected rows A, t(A) = Q R implies A Q = t(R). Use unpivoted
# QR here to honour the chosen order, including for the null-model pilot.
.mln_factor_triangular <- function(B, anchors) {
  Q <- qr.Q(qr(t(B[anchors, , drop = FALSE]), tol = 0))
  B <- B %*% Q
  block <- B[anchors, , drop = FALSE]
  block[upper.tri(block)] <- 0
  # A user-specified anchor or a null fit can have a vanishing pivot.
  # Nudge that starting value away from the zero-loading stationary point.
  diag(block)[abs(diag(block)) < 1e-8] <- 0.075
  B[anchors, ] <- block
  sweep(B, 2L, sign(diag(block)), "*")
}

# Return an orthogonal transformation for both loadings and row scores.
# Centre over all categories, including the reference, so changing the
# reporting reference cannot affect the axes.
.mln_factor_rotation <- function(B, rotation, target = NULL) {
  q <- ncol(B)
  if (rotation == "triangular") return(diag(q))
  X <- sweep(B, 2L, colMeans(B), "-")
  if (rotation == "procrustes") {
    if (!is.matrix(target) || !is.numeric(target) || !identical(dim(target), dim(B)) ||
        any(!is.finite(target)))
      stop("Supply a finite numeric target matrix of the same dimensions as the loadings",
           call. = FALSE)
    if (!is.null(rownames(B)) && !is.null(rownames(target)) &&
        !identical(rownames(B), rownames(target)))
      stop("Supply target rows in the original category order", call. = FALSE)
    Y <- sweep(target, 2L, colMeans(target), "-")
    s <- svd(crossprod(X, Y))
    return(tcrossprod(s$u, s$v))
  }

  # Unnormalised varimax also works with zero rows in the centred matrix.
  Q <- switch(rotation,
    principal = svd(X, nu = 0L)$v,
    varimax = if (q == 1L || !any(X != 0)) diag(q) else
      stats::varimax(X, normalize = FALSE)$rotmat,
    stop("Unknown factor rotation", call. = FALSE)
  )
  axes <- X %*% Q
  for (j in seq_len(q)) {
    if (axes[which.max(abs(axes[, j])), j] < 0) Q[, j] <- -Q[, j]
  }
  Q
}
