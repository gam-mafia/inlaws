#' Dirichlet-multinomial counts with one row per category in each group
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Fit overdispersed multinomial counts with two formulas in [mgcv::gam()].
#' The first models category logits. The second models the log concentration
#' shared by all categories in a group. Use `~ 1` for constant concentration.
#'
#' @inheritParams multinomial_long
#' @param object A model fitted using `dirmult_long()`.
#'
#' @details
#' Each group contributes one Dirichlet-multinomial probability mass for
#' the counts conditional on their total. The mean probabilities are the
#' softmax of the category logits. Multiplying these probabilities by the
#' concentration gives the Dirichlet shape parameters. Small concentrations
#' increase variation between samples. As concentration increases, the
#' distribution approaches the multinomial.
#'
#' As in [multinomial_long()], the first formula drops the shared
#' intercept. Include predictors that vary between categories within
#' groups, for example a category factor with treatment contrasts.
#' The second formula retains its intercept. Its predictors and offsets
#' must be constant within each group. Specify offsets with `offset()`
#' in the appropriate formula.
#'
#' Give every row in a group the same case weight. Each group needs a
#' positive total and each category must occur in a positive-weight group.
#' Groups with total one contribute information on category probabilities
#' only. Unpenalised concentration effects must be identifiable using just
#' the positive-weight groups with totals greater than one. The family
#' checks the category contrasts and concentration design together with
#' their penalties. See [multinomial_long()] for constraints on smooths.
#' Filter complete groups before constructing the family.
#'
#' The full-data logit separation check described in [multinomial_long()]
#' holds concentration fixed for groups with totals above one. Separation
#' increases the probability of the observed counts at unchanged penalty,
#' so a finite maximiser cannot exist. Check `fit$long.separated` before
#' interpreting coefficients or standard errors. This check is separate
#' from the concentration boundary warnings below.
#'
#' Use `method = "REML"`, `"NCV"` or `"QNCV"` with BFGS for smoothing
#' selection. For NCV and QNCV, the default omits each complete group in
#' turn. Use [long_nei()] for custom neighbourhoods or whole-group
#' jackknife covariance. Each deletion must leave a positive-weight group
#' with a total greater than one. The held-out predictors in
#' `attr(fit$NCV, "eta.cv")` are logits and log concentrations in expanded
#' prediction row order. See [multinomial_long()] for how repeated targets
#' affect the score and smoothing uncertainty. The default jackknife
#' correction depends on coefficient coding. The experimental option
#' `jackknife_scale = "probability"` in [long_nei()] uses the mean category
#' probabilities to estimate one multiplier for the entire correction,
#' including concentration effects. See [long_jackknife_covariance()]
#' for details and the unadjusted covariance. Use [n_compositions()]
#' and [composition_bic()] for comparisons based on independent groups.
#'
#' `predict(object, type = "link")` and `fitted(object)` give logits and
#' log concentrations. Use `predict_dirmult_long()` for mean category
#' probabilities and concentrations. With `se.fit = TRUE`, set
#' `unconditional = TRUE` to include smoothing parameter uncertainty in
#' both sets of standard errors. Predictions condition on any fitted
#' random effects. As for [dirmult()], deviance is minus twice the weighted
#' joint log likelihood and the null model retains the formula offsets.
#' Deviance residuals are the square roots of these group contributions.
#' Response and Pearson residuals use the beta-binomial margins. The default
#' in gratia is randomised quantile residuals. The residual panel uses
#' fitted category probabilities. With grouped support in gratia,
#' `fitted_values()` and `fitted_samples()` on the link scale return
#' both `logit` and `log.concentration`. See [family_diagnostics] and
#' [grouped_response_draws()] for joint response simulation.
#'
#' @section Concentration boundaries and sampling:
#' If every informative group has counts in a single category, the
#' likelihood favours concentration tending to zero. At the opposite
#' boundary, little extra variation can leave the upper limit unbounded.
#' The family warns for single-category compositions throughout or fitted
#' concentrations below `1e-6` or above `1e6` in informative groups.
#' It also warns if a pointwise 95% Gaussian interval on the log scale
#' would overflow or underflow when converted to concentration.
#' Gaussian coefficient draws are a local approximation and can be
#' unreliable near either boundary. If a predicted concentration is
#' outside the numerical range, use
#' `predict(object, type = "link", se.fit = TRUE)` to work with log
#' concentration and its standard error.
#'
#' With an unpenalised log concentration intercept, increasing the
#' intercept indefinitely leaves the penalty unchanged and the likelihood
#' tends to a positive multinomial likelihood. A flat prior on this
#' intercept therefore gives an improper posterior, even with a finite
#' maximum. The family supplies no additional prior and disables
#' Metropolis-Hastings sampling for all `dirmult_long()` fits in versions
#' of gratia that support `gratia_mh_unavailable`. Direct calls to
#' [mgcv::gam.mh()] bypass this safeguard. User-supplied coefficient
#' draws remain available through [grouped_response_draws()].
#'
#' @return `dirmult_long()` returns a `general.family` object.
#'   `predict_dirmult_long()` returns a matrix in input row order with
#'   columns `probability` and `concentration`. The latter repeats the
#'   group's concentration on every category row. With `se.fit = TRUE`
#'   the result is a list of matrices `fit` and `se.fit`.
#' @seealso [dirmult()] for counts in a matrix with one row per group.
#' @examples
#' library("mgcv")
#' set.seed(438)
#' n <- 60L
#' d <- data.frame(site = rep(seq_len(n), each = 3),
#'                 species = factor(rep(c("a", "b", "c"), n)),
#'                 depth = rep(runif(n), each = 3))
#' d$count <- as.vector(vapply(seq_len(n), function(i) {
#'   shape <- c(1, 2, 3) * exp(d$depth[3 * i])
#'   drop(rmultinom(1, 30, rgamma(3, shape)))
#' }, integer(3)))
#' m <- gam(list(count ~ species, ~ depth), data = d, method = "REML",
#'          family = dirmult_long(d$site, d$species))
#' nd <- d[6:1, ]
#' predict_dirmult_long(m, nd, nd$site, nd$species, se.fit = TRUE)
#' @export
dirmult_long <- function(group, category) {
  index <- .ml_index(group, category)
  .long_family(index, list(
    family = "dirmult_long", nlp = 2L,
    gratia_predictors = c("logit", "log.concentration"),
    link = rep("identity", 2L), linfo = rep(list(stats::make.link("identity")), 2L),
    drop.intercept = c(TRUE, FALSE), tri = .dirmult_tri(ncol(index$row)),
    ll = .dml_ll, preinitialize = .dml_prepare,
    gratia_mh_unavailable = paste0(
      "In dirmult_long() an unpenalised log concentration intercept gives ",
      "an improper posterior at the multinomial limit. No proper prior is supplied."),
    initialize = expression({
      nobs <- length(y)
      n <- rep(1, nobs)
      if (is.null(weights)) weights <- rep(1, nobs)
      if (is.null(start))
        start <- family$initial(y, x, weights, offset, E, family$index)
    }),
    initial = .dml_initial, finish = .dml_finish
  ))
}

# BLAS operations on repeated smooth basis rows can differ by a few ulps.
# Scale each comparison separately so a large offset cannot mask a change
# in a covariate, and allow absolute round-off near zero.
.dml_check_concentration <- function(x, index, offset = NULL, link = NULL) {
  ref <- index$row[index$id, 1L]
  differs <- function(a, b, scale = 1) {
    tol <- 64 * .Machine$double.eps * pmax(1, abs(a), abs(b), scale)
    any(!is.finite(a)) || any(abs(a - b) > tol)
  }
  # A large offset may nearly cancel the intercept on the link scale.
  if (is.null(offset)) offset <- 0
  if (differs(x, x[ref, , drop = FALSE]) ||
      (length(offset) > 1L && differs(offset, offset[ref])) ||
      (!is.null(link) && differs(link, link[ref], abs(offset))))
    stop("Concentration predictors and offsets must be constant within each group",
         call. = FALSE)
}

.dml_prepare <- function(G) {
  jj <- attr(G$X, "lpi")
  if (length(jj) != 2L || any(lengths(jj) == 0L) ||
      !all(unlist(jj) %in% seq_len(ncol(G$X))))
    stop("Use a category formula and a log concentration formula with dirmult_long",
         call. = FALSE)
  data <- .long_validate(G)
  if (all(rowSums(data$counts)[data$w > 0] == 1))
    stop("Concentration is not identifiable when all informative totals equal one",
         call. = FALSE)
  phi <- G$X[, jj[[2L]], drop = FALSE]
  off <- if (length(G$offset) >= 2L) G$offset[[2L]]
  .dml_check_concentration(phi, G$family$index, off)
  .long_check_rank(G, data)
}

# Take differences against the first category before calling the wide
# likelihood. Keep just one copy of each group's log concentration.
.dml_eta <- function(lp, index) {
  cbind(.ml_logits(lp[, 1L], index), lp[index$row[, 1L], 2L])
}

.dml_offset <- function(offset, index) {
  lp <- matrix(0, length(index$cell), 2L)
  for (j in seq_len(min(length(offset), 2L))) {
    if (!is.null(offset[[j]])) lp[, j] <- offset[[j]]
  }
  .dml_eta(lp, index)
}

# Zero padding keeps coefficient indices aligned across predictors.
.dml_design <- function(X, index) {
  jj <- attr(X, "lpi")
  ref <- index$row[, 1L]
  lapply(seq_len(ncol(index$row)), function(j) {
    M <- matrix(0, length(ref), ncol(X))
    if (j == ncol(index$row)) {
      M[, jj[[2L]]] <- X[ref, jj[[2L]], drop = FALSE]
    } else {
      M[, jj[[1L]]] <- X[index$row[, j + 1L], jj[[1L]], drop = FALSE] -
        X[ref, jj[[1L]], drop = FALSE]
    }
    M
  })
}

.dml_initial <- function(y, X, wt, offset, E, index) {
  counts <- .ml_matrix(y, index)
  w <- wt[index$row[, 1L]]
  off <- .dml_offset(offset, index)
  pooled <- colSums(counts * w) + 0.5
  logits <- matrix(log(pooled[-1L] / pooled[1L]), nrow(counts), ncol(counts) - 1L,
                   byrow = TRUE)
  logphi <- .dirmult_initial_phi(counts, w, logits, off[, ncol(off)])
  target <- cbind(.ml_logits(log(y + 0.5), index), logphi) - off

  # Simultaneously regress the empirical log ratios and the starting log
  # concentration on their respective designs, including any penalties.
  design <- .dml_design(X, index)
  H <- crossprod(E)
  b <- numeric(ncol(X))
  for (j in seq_along(design)) {
    M <- design[[j]]
    H <- H + crossprod(M, w * M)
    b <- b + drop(crossprod(M, w * target[, j]))
  }
  eg <- eigen(H, symmetric = TRUE)
  keep <- eg$values > max(eg$values) * .Machine$double.eps^.75
  V <- eg$vectors[, keep, drop = FALSE]
  drop(V %*% (crossprod(V, b) / eg$values[keep]))
}

.dml_finish <- function(object, G) {
  index <- object$family$index
  counts <- .ml_matrix(object$y, index)
  w <- object$prior.weights[index$row[, 1L]]
  off <- .dml_offset(G$offset, index)
  object$deviance <- -2 * object$l
  object$null.deviance <- .dirmult_null(counts, w, as.list(as.data.frame(off)))
  attr(object, "gratia.default_residual_type") <- "quantile"
  eta <- object$linear.predictors
  colnames(eta) <- object$family$gratia_predictors
  object$linear.predictors <- object$fitted.values <- eta
  informative <- w > 0 & rowSums(counts) > 1
  logphi <- eta[index$row[informative, 1L], 2L]
  pure <- rowSums(counts[informative, , drop = FALSE] > 0) == 1L
  lower <- all(pure) || any(logphi < log(1e-6))
  upper <- any(logphi > log(1e6))
  if (lower)
    warning("Near the zero concentration boundary in dirmult_long(). ",
            "Concentration may be weakly identified and Gaussian draws unreliable.",
            call. = FALSE)
  if (upper)
    warning("Large dirmult_long concentration near the multinomial boundary. ",
            "Concentration may be weakly identified and Gaussian draws unreliable.",
            call. = FALSE)
  if (!lower && !upper) {
    # A nearly flat likelihood can stop the optimiser well below 1e6.
    # Return the group design to the coefficient basis of Vp before
    # checking the central Gaussian interval on the log scale.
    k <- attr(G$X, "lpi")[[2L]]
    Z <- mgcv::Sl.initial.repara(G$Sl, G$X[index$row[informative, 1L], , drop = FALSE],
                                  inverse = TRUE, both.sides = FALSE, cov = FALSE)
    Z <- Z[, k, drop = FALSE]
    se <- sqrt(pmax(0, rowSums((Z %*% object$Vp[k, k, drop = FALSE]) * Z)))
    width <- stats::qnorm(0.975) * se
    if (any(!is.finite(exp(logphi + width)) | exp(logphi - width) == 0))
      warning("Weakly identified concentration in dirmult_long(). ",
              "A 95% Gaussian interval extends outside the numerical range ",
              "of positive concentrations. Gaussian draws may be unreliable.",
              call. = FALSE)
  }
  object
}

.dml_ll <- function(y, X, coef, wt, family, offset = NULL, deriv = 0L,
                    d1b = NULL, fh = NULL, eta = NULL, ncv = FALSE,
                    sandwich = FALSE, ...) {
  if (sandwich || !is.null(eta) || !(deriv %in% 0:2 || (ncv && deriv == 3L)))
    stop("dirmult_long supports REML, NCV and QNCV with BFGS", call. = FALSE)
  index <- family$index
  if (is.null(wt)) wt <- rep(1, length(y))
  ref <- index$row[, 1L]
  w <- wt[ref]
  counts <- .ml_matrix(y, index)
  lp <- .dirichlet_eta(X, coef, offset)
  eta <- .dml_eta(lp, index)
  order <- if (!deriv) 0L else if (deriv == 1L) 2L else 3L
  z <- .dirmult_deriv(counts, eta, w, order = if (ncv) order else 0L,
                      shape_order = order)
  z$l0 <- ifelse(w == 0, 0, w * z$l0)
  if (!deriv || !is.finite(z$l)) return(z)

  # The log shape of each Dirichlet component is log(phi) + log(p).
  # R is the group design for log(phi), Z the centred design for log(p),
  # and W their sum. All three are on the full coefficient scale.
  jj <- attr(X, "lpi")
  id <- index$id
  p <- z$shape$p[index$cell]
  R <- matrix(0, length(ref), ncol(X))
  R[, jj[[2L]]] <- X[ref, jj[[2L]], drop = FALSE]
  Z <- X
  Z[, -jj[[1L]]] <- 0
  centre <- rowsum(p * Z, id, reorder = FALSE)
  Z <- Z - centre[id, , drop = FALSE]
  W <- Z + R[id, , drop = FALSE]

  a <- z$shape$a
  a0 <- z$shape$a0
  z$shape <- NULL
  A <- matrix(a$A, nrow(counts), ncol(counts))
  sa <- rowSums(A)
  phi.score <- sa - a0$A
  # The leading terms cancel analytically at high concentration.
  large <- a0$A > rowSums(counts) / 2
  if (any(large))
    phi.score[large] <- (rowSums(matrix(a$dA, nrow(counts))) - a0$dA)[large]
  z$lb <- drop(crossprod(Z, wt * A[index$cell]) + crossprod(R, w * phi.score))
  d2 <- wt * a$D2[index$cell]
  mass <- wt * p * sa[id]
  z$lbb <- crossprod(W, d2 * W) - crossprod(R, (w * a0$D2) * R) -
    crossprod(Z, mass * Z)
  if (ncv) {
    z$lp <- lp
    z$eta <- eta
    z$design <- .dml_design(X, index)
  }
  if (deriv < 2L) return(z)

  # Along each smoothing direction, dZ = dW = -sum(p * Z * dlogp)
  # within a group. Terms involving dZ vanish in the centred covariance.
  # The two dW terms involve only the group sums of d2 * W.
  dlogp <- Z %*% d1b
  dphi <- R %*% d1b
  dshape <- dlogp + dphi[id, , drop = FALSE]
  dsa <- rowsum(d2 * dshape, id, reorder = FALSE)
  dm <- mass * dlogp + p * dsa[id, , drop = FALSE]
  dd2 <- (wt * a$D3[index$cell]) * dshape
  dd0 <- (w * a0$D3) * dphi
  B <- rowsum(d2 * W, id, reorder = FALSE)
  if (deriv == 3L) {
    z$d1H <- lapply(seq_len(ncol(d1b)), function(j) {
      dW <- -rowsum((p * dlogp[, j]) * Z, id, reorder = FALSE)
      term <- crossprod(dW, B)
      crossprod(W, dd2[, j] * W) - crossprod(R, dd0[, j] * R) -
        crossprod(Z, dm[, j] * Z) + term + t(term)
    })
  } else {
    # REML needs just the trace against the inverse penalized information.
    ZV <- Z %*% fh
    z$d1H <- colSums(rowSums((W %*% fh) * W) * dd2) -
      colSums(rowSums((R %*% fh) * R) * dd0) -
      colSums(rowSums(ZV * Z) * dm) -
      2 * colSums((p * rowSums(ZV * B[id, , drop = FALSE])) * dlogp)
  }
  z
}
