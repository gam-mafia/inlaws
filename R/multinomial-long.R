#' Multinomial counts with one row per category in each group
#'
#' @name multinomial_long
#' @order 1
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Supply a single formula to [mgcv::gam()] for the category logits. Each
#' group contributes one multinomial probability mass, including the counting
#' constant. This gives category-specific covariates and smooths access to
#' all the categories, including the reference.
#'
#' @param group,category Vectors in data row order identifying the sampling
#'   unit and category of each count. For prediction supply these vectors
#'   for `newdata`. Each group needs one row for every category, including
#'   zeros. Rows may be interleaved. Use a factor for the category in the
#'   formula and pass the same column to the family.
#' @param nei Optional list of neighbourhoods indexed by position in
#'   `unique(group)`, in order of first appearance. Supply the group
#'   indices to delete in `a` and their cumulative end positions in `ma`.
#'   Use `d` and `md` for the groups to score. Omit both to score group
#'   `i` in neighbourhood `i` when there is one neighbourhood per group.
#'   The default leaves out each group in turn.
#' @param jackknife Set to `TRUE` for direct whole-group jackknife covariance
#'   with NCV or QNCV. The default `NULL` uses `nei$jackknife` if supplied
#'   and otherwise uses the usual model covariance. An explicit `TRUE`
#'   or `FALSE` overrides the setting in the group-level list.
#' @param object A model fitted using `multinomial_long()`.
#' @param newdata A complete data frame to predict on, or `NULL` for the
#'   original observations.
#' @param se.fit If true, compute delta-method standard errors conditional
#'   on the fitted smoothing parameters and any supplied loadings.
#'
#' @details
#' The family drops the common intercept. With treatment
#' contrasts the first category level is the reference for the remaining
#' category coefficients. Adding the same value to every logit in a group
#' leaves its probabilities unchanged. Include predictors that vary between
#' categories or interact with category. Give every row in a group the same
#' case weight. Each group needs a positive total and each category must
#' occur in at least one group with positive weight. Filter the data before
#' constructing the family. Subsetting or omitting rows during the fit would
#' break the mapping between rows and groups.
#'
#' Fit with `method = "REML"`, `"NCV"` or `"QNCV"`. All three use BFGS
#' for smoothing selection. For offsets on new data use `offset()` in the
#' formula.
#'
#' Use `predict_multinomial_long()` for probabilities. It normalises the
#' logits after collecting all rows, even when [mgcv::predict.gam()] splits
#' the data into smaller blocks. `predict(object, type = "link")` and
#' `fitted(object)` give the unnormalised logits. Predictions condition on
#' fitted random effects. A new random effect requires separate integration.
#' Deviance residuals are square roots of group deviances in order of first
#' appearance. Response and Pearson residuals are per category row.
#'
#' For graphical checks the diagnostic factory returns signed binomial
#' deviance residuals per row and simulates each composition jointly.
#' [grouped_response_draws()] also accepts new groups and their totals.
#' See [family_diagnostics] for the distinction between joint and marginal
#' residuals.
#'
#' @section Neighbourhood cross-validation:
#' With a formula, `gam()` defaults to leaving out one complete group at
#' a time for NCV and QNCV. For custom neighbourhoods, build a list on one
#' row per group, then pass the result of `long_nei()` as the
#' `nei` argument to `gam()`. When reusing a setup with `gam(G = ...)`,
#' always supply the expanded list, even for leave-one-group-out fits.
#' This route skips the family setup that supplies the default.
#'
#' Use at least two neighbourhoods. In each, delete all rows of every
#' omitted group and score each selected count vector exactly once.
#' Every scored group must be among those deleted. A group can be scored
#' again in another neighbourhood. Each category must retain positive
#' counts in at least one positive-weight group outside each deletion.
#'
#' Both criteria use a one-step approximation to refitting without the
#' deleted groups. NCV evaluates the joint multinomial log mass. QNCV
#' uses its quadratic expansion about the full fit. Check influential
#' deletions against explicit refits at the same smoothing parameters.
#' The attribute `attr(fit$NCV, "eta.cv")` for either selection method
#' gives the held-out logits including offsets in expanded `d` order.
#' These conditional criteria do not integrate over new random effects.
#' For a new independent sample effect, predictive scoring requires
#' integrating the joint count mass over its distribution.
#'
#' @section Whole-group jackknife covariance:
#' Request `jackknife = TRUE` in `long_nei()` before fitting.
#' Each neighbourhood must score one focal group, and every group must be
#' scored exactly once. Neighbourhoods can delete additional groups and
#' may overlap. Leave the jackknife off for repeated or partial coverage
#' and folds that score several groups.
#'
#' The family uses the one-step coefficient changes for the supplied
#' deletions at the selected smoothing parameters. It applies the direct
#' jackknife correction used by mgcv, counting whole groups. The helper
#' keeps mgcv's row-level `jackknife` flag off and passes the group request
#' separately. Do not change the flag on the expanded list.
#'
#' The adjustment affects `vcov()` and standard errors from
#' `predict_multinomial_long()`. The fitted probabilities and smoothing
#' criterion stay the same. The original covariance is available as
#' `attr(fit$Ve, "Vp")` and `vcov(fit, freq = TRUE)` is unchanged.
#'
#' @return `multinomial_long()` returns a `general.family` object.
#'   `long_nei()` and its alias `multinomial_long_nei()` return a
#'   neighbourhood list for [mgcv::gam()]
#'   expanded to row indices in the original data. Within each group the
#'   indices follow the family category order.
#'   `predict_multinomial_long()` returns a probability per row in input
#'   order, or a list of vectors `fit` and `se.fit` when `se.fit = TRUE`.
#' @seealso [multinomial()] for one row per sampling unit and
#'   [dirmult_long()] for extra variation in category probabilities.
#' @examples
#' library("mgcv")
#' d <- data.frame(site = rep(1:4, each = 3),
#'                 species = factor(rep(c("a", "b", "c"), 4)),
#'                 count = c(2, 0, 3, 5, 1, 4, 1, 4, 1, 3, 2, 2))
#' m <- gam(count ~ species, data = d, method = "REML",
#'          family = multinomial_long(d$site, d$species))
#' predict_multinomial_long(m)
#' nd <- d[6:1, ]
#' predict_multinomial_long(m, nd, nd$site, nd$species, se.fit = TRUE)
#'
#' # Omit all samples within one year and score only the focal sample.
#' # The ages follow unique(d$site). The window defines the validation
#' # design and leaves the fitted model's time structure unchanged.
#' age <- c(1, 2, 6, 9)
#' omit <- lapply(age, function(t) which(abs(age - t) <= 1))
#' groups <- list(a = unlist(omit), ma = cumsum(lengths(omit)))
#' rows <- long_nei(d$site, d$species, groups, jackknife = TRUE)
#' cv <- gam(count ~ species, data = d, method = "NCV", nei = rows,
#'           family = multinomial_long(d$site, d$species))
#' as.numeric(cv$NCV)
#' vcov(cv)
#' @export
multinomial_long <- function(group, category) {
  .long_family(.ml_index(group, category), c(list(
    family = "multinomial_long", nlp = 1L, drop.intercept = TRUE,
    ll = .ml_ll, preinitialize = .ml_prepare,
    initialize = expression({
      nobs <- length(y)
      n <- rep(1, nobs)
      if (is.null(start)) start <- numeric(ncol(x))
    }),
    finish = .ml_finish
  ), stats::make.link("identity")))
}

.ml_prepare <- function(G) {
  if (!is.null(attr(G$X, "lpi")) || is.list(G$offset))
    stop("Use a single formula with multinomial_long", call. = FALSE)
  index <- G$family$index
  .long_validate(G)
  # A shared intercept or a main effect constant within each group cancels
  # completely in the softmax. Fail before starting a singular optimisation.
  ref <- index$row[index$id, 1L]
  if (!ncol(G$X) || any(colSums(G$X != G$X[ref, , drop = FALSE]) == 0))
    stop("Each design column must vary within at least one group", call. = FALSE)
  list()
}

.ml_ll <- function(y, X, coef, wt, family, offset = NULL, deriv = 0L,
                   d1b = NULL, fh = NULL, eta = NULL, ncv = FALSE,
                   sandwich = FALSE, ...) {
  if (sandwich || !is.null(eta) || !(deriv %in% 0:2 || (ncv && deriv == 3L)))
    stop("multinomial_long supports REML, NCV and QNCV with BFGS", call. = FALSE)
  index <- family$index
  if (is.null(wt)) wt <- rep(1, length(y))
  w <- wt[index$row[, 1L]]
  lp <- drop(X %*% coef)
  if (!is.null(offset)) lp <- lp + offset
  logits <- .ml_logits(lp, index)
  counts <- .ml_matrix(y, index)
  z <- .multinomial_deriv(counts, logits, w, order = 0L)
  z$l0 <- ifelse(w == 0, 0, w * z$l0)
  if (!deriv || !is.finite(z$l)) return(z)

  # After centring the full design by E_p[X], the second and third
  # categorical cumulants are simply its central moments. Contract the
  # third one directly with the inverse information and coefficient changes.
  p <- .multinomial_prob(logits)$p[index$cell]
  mu <- rowSums(counts)[index$id] * p
  centre <- rowsum(p * X, index$id, reorder = FALSE)
  Z <- X - centre[index$id, , drop = FALSE]
  score <- wt * (y - mu)
  mass <- wt * mu
  z$lb <- drop(crossprod(Z, score))
  z$lbb <- -crossprod(Z, mass * Z)
  if (ncv) {
    # All rows of a group must be used together for these contractions.
    z$Z <- Z
    z$score <- score
    z$mass <- mass
    z$p <- p
    z$lp <- lp
    if (deriv == 3L) {
      # gam.fit5 needs the full derivative of the Hessian for each
      # smoothing direction. The trace alone suffices only for REML.
      z$d1H <- lapply(seq_len(ncol(d1b)), function(j)
        -crossprod(Z, (mass * drop(Z %*% d1b[, j])) * Z))
    }
  } else if (deriv == 2L) {
    h <- rowSums((Z %*% fh) * Z)
    z$d1H <- -colSums((mass * h) * (Z %*% d1b))
  }
  z
}

.ml_finish <- function(object, offset) {
  index <- object$family$index
  y <- .ml_matrix(object$y, index)
  wt <- object$prior.weights[index$row[, 1L]]
  eta <- .ml_logits(object$linear.predictors, index)
  object$deviance <- sum(.multinomial_deviance(y, eta, wt))
  off <- .ml_logits(offset, index)
  object$null.deviance <- .multinomial_null(y, wt, as.list(as.data.frame(off)))
  object
}

#' @rdname multinomial_long
#' @export
long_nei <- function(group, category, nei = NULL, jackknife = NULL) {
  .ml_expand_nei(.ml_index(group, category), nei, jackknife)
}

#' @rdname multinomial_long
#' @export
multinomial_long_nei <- long_nei
