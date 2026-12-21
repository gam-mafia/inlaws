.inlaws_gamlss_ncv <- function(X, y, wt, nei, beta, family, llf, H = NULL,
                              Hi = NULL, R = NULL, offset = NULL, dH = NULL,
                              db = NULL, deriv = FALSE, nt = 1,
                              subset_family = NULL) {
  n <- nrow(X)
  jj <- attr(X, "lpi")
  predictors <- seq_along(jj)
  rows <- nei$d
  m <- length(rows)
  wt <- rep_len(if (is.null(wt)) 1 else wt, n)
  off <- lapply(predictors, function(j) {
    if (length(offset) < j || is.null(offset[[j]])) return(numeric(n))
    rep_len(offset[[j]], n)
  })
  # mgcv supplies the weighted row likelihood and packed predictor
  # derivatives at the full fit in llf. Reuse these for both criteria.
  # Only exact NCV needs a second likelihood evaluation on held-out rows.
  mln <- identical(family$family, "multinomial_logistic_normal")
  # Cholesky downdates can disagree with the full signed Hessian. Use the
  # native conjugate-gradient solver for predictions and smoothing derivatives.
  if (!is.null(R)) {
    H <- crossprod(R)
    if (deriv >= 0) Hi <- chol2inv(R)
  }
  stage <- if (mln) .mln_stage() else 0L
  if (deriv > 0 && stage >= 5L) {
    # The full signed deletion Hessian is common to all smoothing
    # directions. Compute their right hand sides together.
    updates <- .Call(C_mln_deletion, X, jj, beta, H, Hi, dH, db,
                     llf$l1, llf$l2, llf$l3, as.integer(nei$a),
                     as.integer(nei$ma), as.integer(rows), as.integer(nei$md),
                     stage >= 6L)
    held_out <- updates$eta
    for (j in predictors) held_out[, j] <- held_out[, j] + off[[j]][rows]
    d_held_out <- updates$deta
    cg_iterations <- updates$iterations
  } else {
    if (deriv < 0) {
      updates <- .inlaws_gamlss_jackknife(X, nei, beta, llf, H, off, R)
    } else {
      # Ask mgcv only for deletion predictions. Score them below using
      # the correct response rows and offsets for this family.
      native_family <- family
      native_family$qapprox <- FALSE
      native_family$ll <- function(y, ..., eta) list(l = 0, l1 = eta * 0)
      native_ll <- llf
      native_ll$gamma <- 1
      updates <- utils::getFromNamespace("gamlss.ncv", "mgcv")(
        X, seq_len(n), wt, nei, beta, native_family, native_ll, H = H, Hi = Hi,
        R = NULL, offset = off, dH = dH, db = db, deriv = deriv, nt = nt)
    }
    cg_iterations <- updates$error
    held_out <- attr(updates$NCV, "eta.cv")
    d_held_out <- attr(updates$NCV, "deta.cv")
  }
  if (any(!is.finite(cg_iterations) | cg_iterations >= 200L))
    stop(family$family, " NCV deletion solve failed to converge")
  if (any(!is.finite(held_out)) || (deriv != 0 && any(!is.finite(d_held_out))))
    stop(family$family, " NCV deletion solve returned non-finite predictions or derivatives")
  gamma <- if (is.null(llf$gamma)) 1 else llf$gamma
  quadratic <- isTRUE(family$qapprox)
  if (quadratic) {
    eta <- vapply(predictors, function(j)
      drop(X[rows, jj[[j]], drop = FALSE] %*% beta[jj[[j]]]) + off[[j]][rows], numeric(m))
    dim(eta) <- c(m, length(predictors))
    delta <- held_out - eta
    native <- stage >= 3L
    if (native) {
      h_delta <- .Call(C_mln_hdelta, llf$l2, delta, as.integer(rows))
      if (deriv > 0) third_delta <- .Call(C_mln_qcv, llf$l3, delta, as.integer(rows))
    } else {
      h_delta <- matrix(0, m, length(predictors))
      for (j in predictors) for (k in predictors) {
        h_delta[, j] <- h_delta[, j] + llf$l2[rows, family$tri$i2[j, k]] * delta[, k]
      }
    }
    score <- -sum(llf$l0[rows]) -
      gamma * sum((llf$l1[rows, , drop = FALSE] + h_delta / 2) * delta)
  } else {
    response <- if (is.matrix(y)) y[rows, , drop = FALSE] else y[rows]
    bounds <- attr(y, "censor")
    if (!is.null(bounds)) attr(response, "censor") <- bounds[rows]
    held_family <- if (is.null(subset_family)) family else subset_family(family, rows)
    cv <- family$ll(response, X[rows, , drop = FALSE], beta, wt[rows], held_family,
      eta = held_out, deriv = as.integer(deriv > 0), ncv = TRUE)
    score <- -gamma * cv$l
    if (gamma != 1) score <- score - (1 - gamma) * sum(llf$l0[rows])
  }
  grad <- Vg <- NULL
  if (deriv > 0) {
    contributions <- matrix(0, m, ncol(db))
    # A deletion can put a held-out response outside parameter-dependent
    # support. The infinite score rejects the trial without an NA gradient.
    if (is.finite(score)) for (j in predictors) {
      dc <- d_held_out[seq_len(m) + (j - 1L) * m, , drop = FALSE]
      d0 <- X[rows, jj[[j]], drop = FALSE] %*% db[jj[[j]], , drop = FALSE]
      contributions <- contributions - (1 - gamma) * llf$l1[rows, j] * d0
      if (quadratic) {
        contributions <- contributions - gamma * (llf$l1[rows, j] + h_delta[, j]) * dc
        if (native) {
          third <- third_delta[, j]
        } else {
          third <- numeric(m)
          for (k in predictors) for (l in predictors) {
            third <- third + llf$l3[rows, family$tri$i3[j, k, l]] * delta[, k] * delta[, l]
          }
        }
        contributions <- contributions - (gamma / 2) * third * d0
      } else {
        contributions <- contributions - gamma * cv$l1[, j] * dc
      }
    }
    grad <- colSums(contributions)
    Vg <- crossprod(contributions)
  }
  if (is.nan(score) || any(!is.finite(grad)))
    stop(family$family, " NCV criterion or gradient is non-finite")
  attr(score, "eta.cv") <- held_out
  if (deriv != 0) attr(score, "deta.cv") <- d_held_out
  # gam.fit5 expects a count of failed Cholesky downdates, not CG iterations.
  list(NCV = score, NCV1 = grad, error = 0L, Vg = Vg, cg.iterations = cg_iterations)
}

# The native CG helper has an uninitialized negative-deriv buffer in mgcv 1.9-4.
# Compute the coefficient deletion updates directly for jackknife output.
.inlaws_gamlss_jackknife <- function(X, nei, beta, llf, H, offset, R = NULL) {
  jj <- attr(X, "lpi")
  predictors <- seq_along(jj)
  eta <- matrix(0, length(nei$d), length(jj))
  delta <- matrix(0, length(nei$ma), length(beta))
  # Small coefficient systems are cheaper to solve directly. Only reuse
  # a well-conditioned Cholesky factor supplied for the full fit.
  reuse <- length(beta) >= 60L && !is.null(R) &&
    isTRUE(rcond(R, triangular = TRUE) > .Machine$double.eps^0.25)
  previous_a <- previous_d <- 0L
  for (i in seq_along(nei$ma)) {
    rows <- nei$a[previous_a + seq_len(nei$ma[i] - previous_a)]
    ix <- previous_d + seq_len(nei$md[i] - previous_d)
    pred <- nei$d[ix]
    change <- NULL
    if (reuse && length(jj) * length(rows) <= length(beta) / 4)
      change <- .inlaws_small_deletion(X, rows, llf, H, R, jj)
    if (is.null(change)) {
      held_hessian <- H
      score <- numeric(length(beta))
      column <- 0L
      for (j in predictors) {
        xj <- X[rows, jj[[j]], drop = FALSE]
        score[jj[[j]]] <- score[jj[[j]]] + drop(crossprod(xj, llf$l1[rows, j]))
        for (k in j:length(jj)) {
          column <- column + 1L
          block <- crossprod(xj, X[rows, jj[[k]], drop = FALSE] * llf$l2[rows, column])
          held_hessian[jj[[j]], jj[[k]]] <- held_hessian[jj[[j]], jj[[k]], drop = FALSE] + block
          if (j != k) held_hessian[jj[[k]], jj[[j]]] <-
            held_hessian[jj[[k]], jj[[j]], drop = FALSE] + t(block)
        }
      }
      change <- solve(held_hessian, score)
    }
    delta[i, ] <- change
    for (j in predictors) {
      eta[ix, j] <- drop(X[pred, jj[[j]], drop = FALSE] %*%
        (beta[jj[[j]]] - delta[i, jj[[j]]])) + offset[[j]][pred]
    }
    previous_a <- nei$ma[i]
    previous_d <- nei$md[i]
  }
  list(NCV = structure(0, eta.cv = eta, deta.cv = delta), error = 0L)
}

# Stack the deleted design rows D in predictor order, with the matching
# scores g and signed log-likelihood Hessian W. The direct system is
# (H + D' W D) change = D' g. With A = H^-1 D', solve the smaller system
# (I + W D A) u = g and use change = A u. W need not be invertible.
.inlaws_small_deletion <- function(X, rows, llf, H, R, jj) {
  n <- length(rows)
  rank <- n * length(jj)
  D <- matrix(0, rank, ncol(X))
  W <- matrix(0, rank, rank)
  column <- 0L
  for (j in seq_along(jj)) {
    a <- (j - 1L) * n + seq_len(n)
    D[a, jj[[j]]] <- X[rows, jj[[j]], drop = FALSE]
    for (k in j:length(jj)) {
      b <- (k - 1L) * n + seq_len(n)
      column <- column + 1L
      W[cbind(a, b)] <- W[cbind(b, a)] <- llf$l2[rows, column]
    }
  }
  g <- as.vector(llf$l1[rows, , drop = FALSE])
  A <- backsolve(R, backsolve(R, t(D), transpose = TRUE))
  small <- diag(rank) + W %*% (D %*% A)
  u <- tryCatch(solve(small, g, tol = sqrt(.Machine$double.eps)),
                error = function(e) NULL)
  if (is.null(u)) return(NULL)
  change <- drop(A %*% u)
  # Check the original system, independently of the triangular solves.
  error <- H %*% change - crossprod(D, g - W %*% (D %*% change))
  if (!all(is.finite(error)) ||
      max(abs(error)) > 1e-10 * max(1, abs(crossprod(D, g)))) return(NULL)
  change
}
