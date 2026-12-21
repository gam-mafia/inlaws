# Reconstruct the observed penalized system in prediction coordinates.
# J - 1 independent smooths each have a single penalty and no shared
# columns. The GAM scale is one, so the inverse must equal Vp.
penalized_system <- function(g, curvature) {
  K <- g$family$K
  beta <- coef(g)
  H <- -curvature
  rhs <- matrix(0, length(beta), K)
  penalties <- vector("list", K)
  for (j in seq_len(K)) {
    sm <- g$smooth[[j]]
    ix <- sm$first.para:sm$last.para
    S <- g$sp[j] * sm$S[[1L]]
    H[ix, ix] <- H[ix, ix] + S
    rhs[ix, j] <- -S %*% beta[ix]
    penalties[[j]] <- list(ix = ix, S = S)
  }
  V <- chol2inv(chol(H))
  check <- max(abs(V - g$Vp))
  stopifnot(check < 1e-5)
  db <- V %*% rhs
  list(H = H, V = V, check = check, db = db, penalties = penalties)
}

subtract_penalties <- function(dH, penalties) {
  for (j in seq_along(dH)) {
    s <- penalties[[j]]
    dH[[j]][s$ix, s$ix] <- dH[[j]][s$ix, s$ix] - s$S
  }
  dH
}
