# Map positions in unique(group) into blocks of long design rows. Do this
# before estimate.gam() fills in any missing fields with single-row LOO.
.ml_expand_nei <- function(index, nei = NULL, jackknife = NULL,
                           jackknife_scale = "coefficient") {
  n <- nrow(index$row)
  J <- ncol(index$row)
  if (is.null(nei)) nei <- list(a = seq_len(n), ma = seq_len(n))
  if (!is.list(nei) || is.null(nei$a) || is.null(nei$ma) ||
      xor(is.null(nei$d), is.null(nei$md)))
    stop("Supply group indices a and ma, and both d and md for custom predictions",
         call. = FALSE)
  if (length(setdiff(names(nei), c("a", "ma", "d", "md", "jackknife"))))
    stop("Supply only a, ma, d, md and optional jackknife", call. = FALSE)
  .inlaws_check_ncv_nei(nei, NULL, n)
  if (is.null(nei$d)) nei$d <- nei$md <- seq_len(n)
  expand <- function(i) as.vector(t(index$row[i, , drop = FALSE]))
  out <- list(a = expand(nei$a), ma = J * nei$ma,
              d = expand(nei$d), md = J * nei$md, jackknife = FALSE)
  # mgcv's automatic jackknife and residual ratios assume a response per
  # design row. Keep that route off, even for the composition jackknife.
  if (is.null(jackknife)) jackknife <- nei$jackknife
  if (!is.null(jackknife) && !isTRUE(jackknife) && !isFALSE(jackknife))
    stop("Supply TRUE or FALSE for jackknife", call. = FALSE)
  if (isTRUE(jackknife)) out$group.jackknife <- TRUE
  if (jackknife_scale == "probability") out$group.scale <- jackknife_scale
  .ml_check_groups(out, index)
  out
}

# A sample can recur in different neighbourhoods. Its predictions must
# then be normalised and scored separately, even for identical deletions.
.ml_check_groups <- function(nei, index) {
  n <- length(index$id)
  ng <- nrow(index$row)
  J <- ncol(index$row)
  if (is.null(nei$a) || is.null(nei$d) || length(nei$ma) < 2L)
    stop("Supply at least two whole-group neighbourhoods with multinomial_long_nei()",
         call. = FALSE)
  if (!is.null(nei$jackknife) && !isTRUE(nei$jackknife %in% c(0, -1)))
    stop("Request the whole-group jackknife via multinomial_long_nei(..., ",
         "jackknife = TRUE). Leave the row jackknife disabled.", call. = FALSE)
  if (!is.null(nei$group.scale) &&
      (!identical(nei$group.scale, "probability") || !isTRUE(nei$group.jackknife)))
    stop("Use jackknife_scale = 'probability' with jackknife = TRUE in long_nei()",
         call. = FALSE)
  .inlaws_check_ncv_nei(nei, NULL, n)
  keys <- function(rows, end) {
    fold <- rep.int(as.double(seq_along(end)) - 1, diff(c(0, end)))
    key <- index$id[rows] + ng * fold
    if (anyDuplicated(rows + n * fold) || length(unique(key)) * J != length(rows))
      stop("NCV requires whole-group deletions and predictions without duplicates. ",
           "Use multinomial_long_nei() for the long rows.", call. = FALSE)
    key
  }
  deleted <- keys(nei$a, nei$ma)
  predicted <- keys(nei$d, nei$md)
  if (!all(predicted %in% deleted))
    stop("Every predicted group must be deleted in the same neighbourhood", call. = FALSE)
  if (isTRUE(nei$group.jackknife) &&
      (length(nei$md) != ng || any(diff(c(0, nei$md)) != J) ||
       anyDuplicated(index$id[nei$d[nei$md]])))
    stop("The whole-group jackknife requires one neighbourhood per group ",
         "with each group scored exactly once. Use jackknife = FALSE ",
         "for other designs.", call. = FALSE)
  category <- (index$cell[nei$d] - 1L) %/% ng + 1L
  .ml_index(predicted, category, seq_len(J))
}

# Keep the relative weight of every scored occurrence. For smoothing
# selection use one unit per distinct positive-weight target on average.
# The same factor applies when a supplementary score is requested at REML.
.ml_score_scale <- function(index, wt, d) {
  id <- index$id[d[wt[d] > 0]]
  if (!length(id))
    stop("NCV requires at least one scored group with positive weight", call. = FALSE)
  length(id) / ncol(index$row) / length(unique(id))
}

# mgcv computes V.sp and the unconditional coefficient covariance from the
# outer Hessian before family postprocessing. Restore the summed criterion
# and its derivatives here, leaving those covariances and predictions alone.
.ml_sum_ncv <- function(object, nei) {
  r <- .ml_score_scale(object$family$index, object$prior.weights, nei$d)
  if (r == 1) return(object)
  object$NCV <- object$NCV * r
  attr(object$NCV, "mean.repeats") <- r
  if (object$method %in% c("NCV", "QNCV")) {
    object$gcv.ubre <- object$NCV
    if (!is.null(object$NCV1)) object$NCV1 <- object$NCV1 * r
    for (field in c("grad", "hess", "score.hist")) {
      x <- object$outer.info[[field]]
      if (!is.null(x)) object$outer.info[[field]] <- x * r
    }
  }
  object
}

# The likelihood is additive over complete samples. One Newton step gives
# beta.cv = beta - c, with (H - D) c = g at convergence. D and g are the
# information and score of the deleted groups, H includes the penalty.

.ml_ncv <- function(X, y, wt, nei, beta, family, llf, H = NULL, Hi = NULL,
                    R = NULL, offset = NULL, dH = NULL, db = NULL,
                    deriv = FALSE, nt = 1) {
  index <- family$index
  # Recheck at the point of use. Reusing gam(G = ...) skips presetup.
  pred <- .ml_check_groups(nei, index)
  if (!is.null(R)) H <- crossprod(R)
  if (is.null(wt)) wt <- rep(1, length(y))
  r <- .ml_score_scale(index, wt, nei$d)
  support <- .ml_matrix(wt > 0 & y > 0, index)
  occurrences <- colSums(support)
  # Subtracting nearly equal information matrices can leave a spurious
  # positive pivot. Compare pivots with the full fit on each column's scale.
  tol <- sqrt(100 * ncol(H) * .Machine$double.eps * diag(H))
  jackknife <- isTRUE(nei$group.jackknife)
  if (jackknife) {
    n <- as.double(nrow(index$row))
    changes <- matrix(0, length(nei$ma), length(beta))
  }
  dm <- family$nlp == 2L
  jj <- if (dm) attr(X, "lpi") else list(seq_along(beta))
  if (dm) {
    informative <- wt[index$row[, 1L]] > 0 & rowSums(.ml_matrix(y, index)) > 1
    n_info <- sum(informative)
  }
  m <- length(nei$d)
  held <- matrix(0, m, length(jj))
  lp <- as.matrix(llf$lp)
  d_held <- if (deriv) matrix(0, length(held), ncol(db))
  pa <- pd <- 0L
  for (i in seq_along(nei$ma)) {
    a <- nei$a[seq.int(pa + 1L, nei$ma[i])]
    ix <- seq.int(pd + 1L, nei$md[i])
    d <- nei$d[ix]
    pa <- nei$ma[i]
    pd <- nei$md[i]
    groups <- unique(index$id[a])
    if (any(colSums(support[groups, , drop = FALSE]) == occurrences))
      stop("NCV neighbourhood ", i, " leaves a category without positive-weight counts",
           call. = FALSE)
    if (dm) {
      if (sum(informative[groups]) == n_info)
        stop("NCV neighbourhood ", i, " leaves no information on concentration",
             call. = FALSE)
      deleted <- .dml_deletion(groups, llf, family$tri)
      D <- deleted$D
      g <- deleted$g
    } else {
      Z <- llf$Z[a, , drop = FALSE]
      mass <- llf$mass[a]
      D <- crossprod(Z, mass * Z)
      g <- crossprod(Z, llf$score[a])
    }
    U <- tryCatch(chol(H - D), error = function(e) NULL)
    if (is.null(U) || any(diag(U) <= tol))
      stop("Singular NCV deletion in neighbourhood ", i, call. = FALSE)
    solve_deleted <- function(rhs)
      backsolve(U, backsolve(U, rhs, transpose = TRUE))
    # Solve for beta.cv directly using the retained likelihood. This
    # includes any small full-fit score left at convergence. Otherwise a
    # weak penalty can amplify that error for a deleted sample effect.
    retained <- (-llf$lbb - D) %*% beta + (llf$lb - g)
    beta_cv <- solve_deleted(retained)
    change <- beta - beta_cv
    if (jackknife) {
      # mgcv's direct delete-k convention, with groups as observations.
      # Omitting entirely zero-weight groups cannot perturb the fit.
      k <- length(groups)
      if (any(wt[a] > 0)) changes[i, ] <- sqrt((n - k) / (n * k)) * change
    }
    if (deriv) {
      # gam.fit5 supplies the derivative of -H, including the penalty.
      # dg = -D db. For multinomial counts dD uses the third central moment.
      dD <- if (dm) deleted$dD(change, db) else
        crossprod(Z, (mass * drop(Z %*% change)) * (Z %*% db))
      rhs <- -D %*% db + dD
      for (j in seq_len(ncol(db)))
        rhs[, j] <- rhs[, j] + drop(dH[[j]] %*% change)
      db_cv <- db - solve_deleted(rhs)
    }
    for (j in seq_along(jj)) {
      k <- jj[[j]]
      Xd <- X[d, k, drop = FALSE]
      held[ix, j] <- lp[d, j] - drop(Xd %*% change[k])
      if (deriv)
        d_held[ix + (j - 1L) * m, ] <- Xd %*% db_cv[k, , drop = FALSE]
    }
  }
  if (any(!is.finite(held)) || any(!is.finite(d_held)))
    stop("Non-finite ", family$family, " NCV prediction or derivative", call. = FALSE)

  if (!dm) held <- as.vector(held)
  score <- if (dm)
    .dml_cv_score(llf, family, pred, held, d_held, y, wt, nei$d, db) else
    .ml_cv_score(llf, family, pred, held, d_held, y, wt, nei$d, db, X)
  value <- score$value / r
  grad <- Vg <- NULL
  if (deriv) {
    # Score each prediction with its own training fold before combining
    # gradients for the same original count vector. Use the same scale
    # for the criterion, gradient and curvature seen by the optimiser.
    joint <- score$joint
    if (r > 1) {
      id <- index$id[nei$d[pred$row[, 1L]]]
      joint <- rowsum(joint, id, reorder = FALSE) / r
    }
    grad <- colSums(joint)
    Vg <- crossprod(joint)
    attr(value, "deta.cv") <- d_held
  }
  if (!is.finite(value) || any(!is.finite(grad)))
    stop("Non-finite ", family$family, " NCV criterion or gradient", call. = FALSE)
  if (jackknife) attr(value, "group.jackknife") <- crossprod(changes)
  attr(value, "eta.cv") <- held
  list(NCV = value, NCV1 = grad, error = 0L, Vg = Vg)
}

.ml_cv_score <- function(llf, family, pred, held, d_held, y, wt, d, db, X) {
  index <- family$index
  deriv <- !is.null(d_held)
  joint <- NULL
  gamma <- if (is.null(llf$gamma)) 1 else llf$gamma
  first <- d[pred$row[, 1L]]
  full <- sum(llf$l0[index$id[first]])
  quadratic <- isTRUE(family$qapprox)
  if (quadratic) {
    delta <- held - llf$lp[d]
    centre <- rowsum(llf$p[d] * delta, pred$id, reorder = FALSE)
    centred <- delta - centre[pred$id]
    value <- -full - gamma * sum(llf$score[d] * delta - llf$mass[d] * centred^2 / 2)
    cv_score <- llf$score[d] - llf$mass[d] * centred
  } else {
    counts <- .ml_matrix(y[d], pred)
    logits <- .ml_logits(held, pred)
    cv <- .multinomial_deriv(counts, logits, wt[first], order = 0L)
    value <- -gamma * cv$l - (1 - gamma) * full
    if (deriv) {
      p <- .multinomial_prob(logits)$p[pred$cell]
      cv_score <- wt[d] * (y[d] - rowSums(counts)[pred$id] * p)
    }
  }
  if (deriv) {
    contributions <- -gamma * cv_score * d_held -
      (1 - gamma) * llf$score[d] * (X[d, , drop = FALSE] %*% db)
    if (quadratic) {
      # Differentiate the full-fit curvature as well as the held logits.
      contributions <- contributions + (gamma / 2 * llf$mass[d] * centred^2) *
        (llf$Z[d, , drop = FALSE] %*% db)
    }
    joint <- rowsum(contributions, pred$id, reorder = FALSE)
  }
  list(value = value, joint = joint)
}

# Group g contributes T' l1 to the score and -T' l2 T to the information,
# where T maps the coefficients to log ratios and one log concentration.
.dml_deletion <- function(groups, llf, tri) {
  J <- length(llf$design)
  P <- ncol(llf$design[[1L]])
  g <- numeric(P)
  D <- matrix(0, P, P)
  matrices <- lapply(groups, function(i)
    do.call(rbind, lapply(llf$design, function(x) x[i, , drop = FALSE])))
  for (j in seq_along(groups)) {
    i <- groups[j]
    T <- matrices[[j]]
    g <- g + drop(crossprod(T, llf$l1[i, ]))
    h <- matrix(llf$l2[i, tri$i2], J, J)
    D <- D - crossprod(T, h %*% T)
  }
  # Contract the third derivative with the deletion change first. This
  # avoids forming a third-order array on the coefficient scale.
  dD <- function(change, db) {
    out <- matrix(0, P, ncol(db))
    for (j in seq_along(groups)) {
      T <- matrices[[j]]
      third <- matrix(llf$l3[groups[j], tri$i3], J * J, J)
      h <- matrix(third %*% (T %*% change), J, J)
      out <- out - crossprod(T, h %*% (T %*% db))
    }
    out
  }
  list(g = g, D = D, dD = dD)
}

# Each complete count vector occurs exactly once within its neighbourhood.
# Evaluate on the scale of log ratios and log concentration, even though
# mgcv stores both predictors on every long row.
.dml_cv_score <- function(llf, family, pred, held, d_held, y, wt, d, db) {
  first <- d[pred$row[, 1L]]
  i <- family$index$id[first]
  full <- sum(llf$l0[i])
  eta <- .dml_eta(held, pred)
  gamma <- if (is.null(llf$gamma)) 1 else llf$gamma
  quadratic <- isTRUE(family$qapprox)
  deriv <- !is.null(d_held)
  if (quadratic) {
    delta <- eta - llf$eta[i, , drop = FALSE]
    h_delta <- matrix(0, nrow(delta), ncol(delta))
    for (j in seq_len(ncol(delta))) for (k in seq_len(ncol(delta))) {
      h_delta[, j] <- h_delta[, j] + llf$l2[i, family$tri$i2[j, k]] * delta[, k]
    }
    l1 <- llf$l1[i, , drop = FALSE]
    value <- -full - gamma * sum((l1 + h_delta / 2) * delta)
    cv_score <- l1 + h_delta
  } else {
    cv <- .dirmult_deriv(.ml_matrix(y[d], pred), eta, wt[first], order = as.integer(deriv))
    value <- -gamma * cv$l - (1 - gamma) * full
    cv_score <- cv$l1
  }
  joint <- NULL
  if (deriv) {
    # Gradient of the criterion with respect to the full-fit predictors.
    # For QNCV the curvature varies with the smoothing parameters too.
    score0 <- (1 - gamma) * llf$l1[i, , drop = FALSE]
    if (quadratic) for (j in seq_len(ncol(delta))) for (k in seq_len(ncol(delta))) {
      for (l in seq_len(ncol(delta))) {
        score0[, j] <- score0[, j] + gamma / 2 *
          llf$l3[i, family$tri$i3[j, k, l]] * delta[, k] * delta[, l]
      }
    }
    joint <- matrix(0, length(i), ncol(db))
    for (j in seq_len(ncol(db))) {
      dc <- .dml_eta(matrix(d_held[, j], ncol = 2L), pred)
      joint[, j] <- -gamma * rowSums(cv_score * dc)
    }
    for (j in seq_along(llf$design)) {
      d0 <- llf$design[[j]][i, , drop = FALSE] %*% db
      joint <- joint - score0[, j] * d0
    }
  }
  list(value = value, joint = joint)
}

# Compare the two covariances on the scale of fitted category probabilities.
# Undo the initial change of basis on X to match V and Ve. In a two-formula
# model, only columns used by the logit predictor have nonzero derivatives.
.ml_probability_scale <- function(object, G, V) {
  index <- object$family$index
  lp <- as.matrix(object$linear.predictors)[, 1L]
  p <- .multinomial_prob(.ml_logits(lp, index))$p[index$cell]
  k <- if (object$family$nlp == 2L) attr(G$X, "lpi")[[1L]] else seq_len(ncol(G$X))
  rows <- index$row[object$prior.weights[index$row[, 1L]] > 0, , drop = FALSE]

  # Accumulate D'D on blocks of complete groups. Never form the covariance
  # of all fitted probabilities, which is quadratic in the number of rows.
  gram <- matrix(0, length(k), length(k))
  size <- max(1L, 8192L %/% ncol(rows))
  for (start in seq.int(1L, nrow(rows), by = size)) {
    block <- rows[start:min(start + size - 1L, nrow(rows)), , drop = FALSE]
    i <- as.vector(block)
    id <- rep(seq_len(nrow(block)), ncol(block))
    X <- mgcv::Sl.initial.repara(G$Sl, G$X[i, , drop = FALSE],
                                  inverse = TRUE, both.sides = FALSE, cov = FALSE)
    X <- X[, k, drop = FALSE]
    centre <- rowsum(p[i] * X, id, reorder = FALSE)
    D <- p[i] * (X - centre[id, , drop = FALSE])
    gram <- gram + crossprod(D)
  }
  numerator <- sum(gram * V[k, k, drop = FALSE])
  denominator <- sum(gram * object$Ve[k, k, drop = FALSE])
  if (!is.finite(denominator) || denominator <= 0 ||
      !is.finite(numerator) || numerator < 0)
    stop("Cannot scale the jackknife on fitted probabilities. ",
         "Check the probability variances or use jackknife_scale = 'coefficient'.",
         call. = FALSE)
  numerator / denominator
}

# gam.outer has already restored the fitted coefficient basis and the usual
# covariance matrices. Restore the deletion covariance to the same basis
# before applying mgcv's direct jackknife correction for smoothing bias.
.ml_jackknife <- function(object, G, scale) {
  if (!object$method %in% c("NCV", "QNCV"))
    stop("The whole-group jackknife requires method = 'NCV' or 'QNCV'", call. = FALSE)
  V <- attr(object$NCV, "group.jackknife", exact = TRUE)
  if (is.null(V)) stop("Missing whole-group jackknife covariance", call. = FALSE)
  attr(object$NCV, "group.jackknife") <- NULL
  attr(object$gcv.ubre, "group.jackknife") <- NULL
  if (any(object$bdrop)) {
    keep <- !object$bdrop
    padded <- matrix(0, length(keep), length(keep))
    padded[keep, keep] <- V
    V <- padded
  }
  V <- mgcv::Sl.repara(object$rp, V, inverse = TRUE)
  V <- mgcv::Sl.initial.repara(G$Sl, V, inverse = TRUE)
  # Keep the actual deletion covariance, including any null directions.
  object$long.jackknife <- V
  if (identical(scale, "probability")) {
    # A coefficient-scale eigenvalue floor would reintroduce dependence
    # on the choice of units, especially for singular deletion matrices.
    alpha <- .ml_probability_scale(object, G, V)
    object$jackknife.scale <- "probability"
  } else {
    V <- utils::getFromNamespace("pdef", "mgcv")(V)
    alpha <- sum(diag(V)) / sum(diag(object$Ve))
    object$jackknife.scale <- "coefficient"
  }
  if (!is.finite(alpha))
    stop("Cannot scale the whole-group jackknife covariance", call. = FALSE)
  adjusted <- V + alpha * (object$Vp - object$Ve)
  attr(object$Ve, "Vp") <- object$Vp
  attr(object$Ve, "inv.learn") <- alpha
  if (!is.null(object$Vc)) object$Vc <- object$Vc - object$Vp + adjusted
  object$Vp <- adjusted
  object
}

#' Unadjusted whole-group jackknife covariance
#'
#' Extract the coefficient covariance from the one-step deletions requested
#' with [long_nei()]. Use this to examine the effect of the correction for
#' smoothing bias used in the fitted model.
#'
#' @param object A [multinomial_long()] or [dirmult_long()] model fitted
#'   using NCV or QNCV and `long_nei(..., jackknife = TRUE)`.
#'
#' @details
#' For each neighbourhood, let \eqn{d_i} be the difference between the
#' fitted coefficients and the one-step estimate after deleting
#' \eqn{k_i} groups, with smoothing parameters held fixed. With \eqn{n}
#' groups the returned matrix is
#' \deqn{\sum_i \frac{n - k_i}{n k_i} d_i d_i^T.}
#' The deletion sizes and \eqn{n} count all groups, including those with
#' zero weight. Deleting only zero-weight groups contributes zero.
#'
#' This matrix can be singular. With the default `jackknife_scale = "coefficient"` in [long_nei()],
#' mgcv's direct jackknife convention first puts a small positive floor
#' on eigenvalues. Write \eqn{V_j} for that result, \eqn{V_p} for the
#' original Bayesian coefficient covariance and \eqn{V_e} for the
#' frequentist covariance. The default `vcov(object)` returns
#' \deqn{V_j + a (V_p - V_e), \quad a =
#'       \mathrm{tr}(V_j) / \mathrm{tr}(V_e).}
#' The experimental `jackknife_scale = "probability"` uses the raw
#' deletion covariance \eqn{V_j} without the eigenvalue floor. Let
#' \eqn{D} be the Jacobian of the fitted category probabilities at all
#' positive-weight groups. The adjustment uses the same formula with
#' \deqn{a = \mathrm{tr}(D V_j D^T) / \mathrm{tr}(D V_e D^T).}
#' Each group contributes once. The weights and count totals have
#' already entered the fit and deletion steps. Concentration alone has
#' no effect on a mean probability in [dirmult_long()]. The same
#' multiplier applies to the correction for all coefficients.
#'
#' This ratio is invariant to invertible linear changes of coefficient
#' basis that preserve the model and penalty. It depends on the fitted
#' design and can leave the adjusted covariance singular. Neither
#' correction moves the fitted curve or guarantees coverage when the
#' penalty oversmooths it. Both retain mgcv's additional covariance for
#' smoothing parameter uncertainty when requested with
#' `vcov(object, unconditional = TRUE)`.
#'
#' Inspect the chosen scale with `object$jackknife.scale` and the
#' multiplier with `attr(object$Ve, "inv.learn")`.
#'
#' The default ratio of traces depends on the units and coding of the
#' coefficients. Changing predictor units or the reference category can
#' change adjusted standard errors even for the same fitted probabilities.
#' To compare the raw covariance across codings, transform each matrix to
#' the same probability contrasts using the corresponding derivatives.
#' The raw covariance alone does not correct for smoothing bias.
#'
#' @return A square matrix with rows and columns named as in
#'   `coef(object)`, before the eigenvalue adjustment and bias correction.
#' @examples
#' library("mgcv")
#' d <- data.frame(site = rep(1:4, each = 3),
#'                 taxon = factor(rep(letters[1:3], 4)),
#'                 count = c(2, 0, 3, 5, 1, 4, 1, 4, 1, 3, 2, 2))
#' m <- gam(count ~ taxon, family = multinomial_long(d$site, d$taxon),
#'          data = d, method = "NCV",
#'          nei = long_nei(d$site, d$taxon, jackknife = TRUE))
#' long_jackknife_covariance(m)
#' # Use fitted probabilities to compare variances across codings.
#' rows <- long_nei(d$site, d$taxon, jackknife = TRUE,
#'                  jackknife_scale = "probability")
#' fit <- gam(count ~ taxon, family = multinomial_long(d$site, d$taxon),
#'            data = d, method = "NCV", nei = rows)
#' attr(fit$Ve, "inv.learn")
#' @export
long_jackknife_covariance <- function(object) {
  if (!inherits(object, "gam") ||
      !object$family$family %in% c("multinomial_long", "dirmult_long"))
    stop("Supply a fitted multinomial_long or dirmult_long model", call. = FALSE)
  V <- object[["long.jackknife"]]
  if (is.null(V))
    stop("Raw covariance unavailable. Refit with this version of inlaws, ",
         "NCV or QNCV and long_nei(..., jackknife = TRUE).", call. = FALSE)
  nm <- names(stats::coef(object))
  dimnames(V) <- list(nm, nm)
  V
}
