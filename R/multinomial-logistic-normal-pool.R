#' Partially pool multinomial logistic-normal log standard deviations
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Shrink estimated log standard deviations (SDs) towards a common value
#' or towards separate values within groups. The mean log ratios retain
#' their own models. This can stabilise estimation for rare categories.
#'
#' @param G An unfitted setup from [mgcv::gam()] with `fit = FALSE` and
#'   [multinomial_logistic_normal()]. Supply at least two estimated log SDs
#'   with intercept-only formulas. The formula helper does this by default
#'   for `dispersion = "category"`.
#' @param by Optional vector of group labels, one per log SD predictor.
#'   With `dispersion = "category"`, give labels in response column order,
#'   including the reference. If some categories already share SDs, give
#'   labels in dispersion group number order. The default pools all SDs
#'   towards a single centre.
#' @param sp Leave as `NULL` to estimate one smoothing parameter named
#'   `sd.pool`. Supply a positive finite number to fix the penalty strength.
#'
#' @details
#' For log SD intercepts `b`, the penalty subtracted from the log likelihood
#' is `sp / 2 * sum((b - m)^2)`, where each element of `m` is the mean
#' log SD in the corresponding pool. The pool means are unpenalised.
#' A singleton pool receives no penalty. Increasing `sp` brings SDs closer
#' to their pool's geometric mean. Use the original setup for unpooled
#' estimation, or specify `dispersion` in the family for exact equality.
#'
#' The penalty describes similarity across category or group parameters.
#' With positive `rank` the penalty pools the log SDs of the independent
#' deviations and leaves the residual factor loadings free.
#'
#' Pass the returned setup to `gam(G = ...)` and specify the smoothness
#' criterion and optimiser on that call. The pooling penalty follows the
#' ordinary smooth penalties. When estimating all smoothing parameters,
#' `optimizer = "efs"` with REML can be useful for many categories.
#' Use outer BFGS if some smoothing parameters are fixed and others free.
#' NCV and QNCV continue to delete whole samples. The null deviance uses
#' the same unpenalised intercept-only comparison as the original family.
#' Keep the setup for refits. The original formula alone does not encode
#' this extra penalty.
#'
#' @return A modified `gam.prefit` object for [mgcv::gam()].
#' @seealso [multinomial_logistic_normal()]
#' @export
#' @examples
#' set.seed(463)
#' sites <- data.frame(x = runif(120, -1, 1))
#' mu <- cbind(0, sites$x, -sites$x)
#' z <- matrix(rnorm(360), 120, 3)
#' rates <- exp(mu + sweep(z, 2, c(0.35, 0.75, 0.55), "*"))
#' sites$counts <- t(vapply(seq_len(nrow(sites)), function(i) {
#'   drop(rmultinom(1, size = 50 + i %% 35, prob = rates[i, ]))
#' }, integer(3)))
#' fam <- multinomial_logistic_normal(2, dispersion = "category")
#' forms <- multinomial_logistic_normal_formula(counts ~ x, fam)
#' setup <- mgcv::gam(forms, data = sites, family = fam, fit = FALSE)
#' pooled <- multinomial_logistic_normal_pool(setup)
#' fit <- mgcv::gam(G = pooled, method = "REML")
#' fit$sp["sd.pool"]
#' exp(fitted(fit)[1, 3:5])
multinomial_logistic_normal_pool <- function(G, by = NULL, sp = NULL) {
  if (!inherits(G, "gam.prefit") ||
      !identical(G$family$family, "multinomial_logistic_normal"))
    stop("Supply a multinomial_logistic_normal gam() setup with fit = FALSE",
         call. = FALSE)
  f <- G$family
  if (!is.null(f$sd.pool)) stop("This setup already has a pooling penalty")
  k <- f$n.sd
  if (k < 2L) stop("Pooling requires at least two estimated log SDs")
  if (!is.null(sp) && (!is.numeric(sp) || !is.null(dim(sp)) || length(sp) != 1L ||
                       !is.finite(sp) || sp <= 0))
    stop("sp must be NULL or one positive finite penalty strength")
  if (is.null(by)) by <- rep.int(1L, k)
  if (!(is.character(by) || is.factor(by) || is.numeric(by)) ||
      !is.null(dim(by)) || length(by) != k || anyNA(by) ||
      (is.numeric(by) && any(!is.finite(by))))
    stop("Supply one non-missing pool label per estimated log SD in by")
  group <- match(by, unique(by))
  rank <- k - max(group)
  if (!rank) stop("At least two log SDs must belong to the same pool")

  # Only the intercepts are penalised. Keep the original predictor mapping
  # and coefficients so prediction never needs a transformed design matrix.
  lpi <- attr(G$X, "lpi")
  j <- f$K + seq_len(k)
  ix <- unlist(lpi[j], use.names = FALSE)
  if (any(lengths(lpi[j]) != 1L) || any(diff(ix) != 1L) ||
      !all(vapply(G$assign[j], function(a) length(a) == 1L && a == 0L, TRUE)) ||
      any(ix %in% unlist(lpi[seq_len(f$K)])) || any(G$X[, ix] != 1))
    stop("Use a separate intercept-only formula (~ 1) for each log SD")

  same <- outer(group, group, "==")
  P <- diag(k) - same / rowSums(same)
  # Append to the smoothing-parameter map before estimate.gam computes
  # the rank of the total penalty and its starting smoothing parameters.
  if (!is.null(G$L) || !is.null(sp)) {
    L <- if (is.null(G$L)) diag(length(G$sp)) else G$L
    L <- rbind(L, numeric(ncol(L)))
    if (is.null(sp)) L <- cbind(L, c(numeric(nrow(L) - 1L), 1))
    G$L <- L
  }
  G$S <- c(G$S, list(P))
  G$rank <- c(G$rank, rank)
  G$off <- c(G$off, ix[1L])
  if (is.null(sp)) G$sp <- c(G$sp, sd.pool = -1)
  G$lsp0 <- c(G$lsp0, sd.pool = if (is.null(sp)) 0 else log(unname(sp)))
  G$family$sd.pool <- list(by = by, index = ix, rank = rank, sp = sp)
  G
}

# gam.setup.list does not accept paraPen. Rotating a parametric penalty
# would mix columns assigned to different linear predictors. Assemble the
# extra block in the original coordinates and keep it out of object$smooth.
.mln_pool_penalties <- function(G) {
  pool <- G$family$sd.pool
  i <- length(G$S)
  if (i == 0L || !identical(names(G$lsp0)[i], "sd.pool") ||
      G$off[i] != min(pool$index) || G$rank[i] != pool$rank)
    stop("Refit with the pooled setup returned by multinomial_logistic_normal_pool()")
  term <- list(first.para = min(pool$index), last.para = max(pool$index),
               rank = pool$rank, S = G$S[i], repara = FALSE)
  if (pool$rank == 1L) {
    # mgcv drops the row dimension of a rank-one non-diagonal penalty
    # root. Use its explicit penalty callbacks for this case. Since P
    # projects onto within-pool contrasts, P itself is a square root.
    term$n.sp <- 1L
    term$updateS <- .mln_pool_update
    term$AS <- term$AdS <- .mln_pool_multiply
    term$St <- .mln_pool_root
    term$ldS <- .mln_pool_ldet
  }
  G$smooth <- c(G$smooth, list(term))
  mgcv::Sl.setup(G)
}

.mln_pool_update <- function(lsp, block) {
  # Sl.setup initialises a single penalty at multiplier one. EFS uses
  # this initial block for unscaled products. Later calls from ldetS
  # supply the actual log smoothing parameter.
  block$lambda <- if (isTRUE(block$initialised)) lsp else 0
  block$initialised <- TRUE
  block
}

.mln_pool_multiply <- function(A, block, ...) {
  # Sl.mult may supply the complete penalty list for a single derivative.
  if (is.null(block$lambda)) block <- block[[length(block)]]
  exp(block$lambda) * (A %*% block$S[[1L]])
}

.mln_pool_root <- function(block, what) {
  list(E = exp(block$lambda / 2) * block$S[[1L]],
       St = exp(block$lambda) * block$S[[1L]])
}

.mln_pool_ldet <- function(block, deriv) {
  list(ldS = block$lambda, ldS1 = 1, ldS2 = matrix(0, 1L, 1L))
}
