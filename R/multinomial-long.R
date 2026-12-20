#' Multinomial counts with one row per category in each group
#'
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
#' @param object A model fitted using `multinomial_long()`.
#' @param newdata A complete data frame to predict on, or `NULL` for the
#'   original observations.
#' @param se.fit If true, compute delta-method standard errors conditional
#'   on the fitted smoothing parameters and any supplied loadings.
#'
#' @details
#' Use `method = "REML"`. The family drops the common intercept. With treatment
#' contrasts the first category level is the reference for the remaining
#' category coefficients. Adding the same value to every logit in a group
#' leaves its probabilities unchanged. Include predictors that vary between
#' categories or interact with category. Give every row in a group the same
#' case weight. Each group needs a positive total and each category must
#' occur in at least one group with positive weight. Filter the data before
#' constructing the family. Subsetting or omitting rows during the fit would
#' break the mapping between rows and groups.
#'
#' The fitting criterion uses all categories together. The experimental
#' implementation supports BFGS for REML. NCV and QNCV would require deletion
#' and scoring of whole groups. For those criteria use the matrix response
#' in [multinomial()]. For offsets on new data use `offset()` in the formula.
#'
#' Use `predict_multinomial_long()` for probabilities. It normalises the
#' logits after collecting all rows, even when [mgcv::predict.gam()] splits
#' the data into smaller blocks. `predict(object, type = "link")` and
#' `fitted(object)` give the unnormalised logits. Predictions condition on
#' fitted random effects. A new random effect requires separate integration.
#' Deviance residuals are square roots of group deviances in order of first
#' appearance. Response and Pearson residuals are per category row.
#'
#' @return `multinomial_long()` returns a `general.family` object.
#'   `predict_multinomial_long()` returns a probability per row in input
#'   order, or a list of vectors `fit` and `se.fit` when `se.fit = TRUE`.
#' @seealso [multinomial()] for one row per sampling unit.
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
#' @export
multinomial_long <- function(group, category) {
  index <- .ml_index(group, category)
  family <- structure(c(list(
    family = "multinomial_long", index = index, nlp = 1L, drop.intercept = TRUE,
    ll = .ml_ll, available.derivs = 1L,
    presetup = expression({
      if (!is.null(cl$subset) || !is.null(attr(mf, "na.action")))
        stop("Filter complete groups before constructing multinomial_long", call. = FALSE)
      if (method %in% c("NCV", "QNCV") || !is.null(nei))
        stop("multinomial_long requires whole-group deletion. Use REML.", call. = FALSE)
    }),
    preinitialize = .ml_prepare,
    ncv = function(...) stop("multinomial_long requires whole-group deletion. Use REML.",
                             call. = FALSE),
    initialize = expression({
      nobs <- length(y)
      n <- rep(1, nobs)
      if (is.null(start)) start <- numeric(ncol(x))
    }),
    postproc = expression({
      object <- object$family$finish(object, G$offset)
    }),
    finish = .ml_finish,
    predict = function(...) stop("Use predict_multinomial_long() to keep groups intact.",
                                 call. = FALSE),
    residuals = .multinomial_long_residuals,
    gratia_diagnostics = .multinomial_long_diagnostics(index),
    d2link = 1, d3link = 1, d4link = 1, ls = 1, discrete.ok = FALSE
  ), stats::make.link("identity")),
  class = c("general.family", "extended.family", "family"))
  .inlaws_general_family(family)
}

# Keep both permutations. row takes long data to group x category matrices.
# cell reverses that operation, including for non-contiguous groups.
.ml_index <- function(group, category, categories = NULL) {
  if (!is.atomic(group) || !is.atomic(category) || !is.null(dim(group)) ||
      !is.null(dim(category)) || !length(group) || length(group) != length(category) ||
      anyNA(group) || anyNA(category))
    stop("Supply complete group and category vectors of equal length", call. = FALSE)
  if (is.null(categories))
    categories <- if (is.factor(category)) levels(category) else unique(as.character(category))
  groups <- unique(group)
  id <- match(group, groups)
  j <- match(as.character(category), categories)
  cell <- id + (j - 1L) * length(groups)
  if (length(categories) < 2L || anyNA(j) ||
      length(cell) != length(groups) * length(categories) || anyDuplicated(cell))
    stop("Each group needs exactly one row per category, including zeros", call. = FALSE)
  row <- matrix(order(cell), nrow = length(groups),
                dimnames = list(as.character(groups), categories))
  list(row = row, cell = cell, id = id)
}

.ml_matrix <- function(x, index) {
  if (length(x) != length(index$cell))
    stop("The supplied rows do not match the group and category vectors", call. = FALSE)
  matrix(x[index$row], nrow(index$row), dimnames = dimnames(index$row))
}

.ml_logits <- function(x, index) {
  eta <- .ml_matrix(x, index)
  eta[, -1L, drop = FALSE] - eta[, 1L]
}

.ml_prepare <- function(G) {
  if (identical(G$method, "NCV"))
    stop("multinomial_long requires whole-group deletion. Use REML.", call. = FALSE)
  if (!is.null(attr(G$X, "lpi")) || is.list(G$offset))
    stop("Use a single formula with multinomial_long", call. = FALSE)
  index <- G$family$index
  if (!is.numeric(G$y) || !is.null(dim(G$y)) ||
      any(!is.finite(G$y) | G$y < 0 | G$y != floor(G$y)))
    stop("Supply one finite non-negative integer count per row", call. = FALSE)
  counts <- .ml_matrix(G$y, index)
  if (any(!is.finite(rowSums(counts)) | rowSums(counts) <= 0))
    stop("Every group needs a positive finite count total", call. = FALSE)
  w <- G$w[index$row[, 1L]]
  if (any(!is.finite(G$w) | G$w < 0) || any(G$w != w[index$id]))
    stop("Use the same finite non-negative weight within each group", call. = FALSE)
  if (any(colSums(counts[w > 0, , drop = FALSE]) == 0))
    stop("Every category must occur in a positive-weight group", call. = FALSE)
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
  if (ncv || sandwich || !is.null(eta) || !deriv %in% 0:2)
    stop("multinomial_long supports REML with BFGS", call. = FALSE)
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
  z$lb <- drop(crossprod(Z, wt * (y - mu)))
  z$lbb <- -crossprod(Z, (wt * mu) * Z)
  if (deriv == 2L) {
    h <- rowSums((Z %*% fh) * Z)
    z$d1H <- -colSums((wt * mu * h) * (Z %*% d1b))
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
predict_multinomial_long <- function(object, newdata = NULL, group = NULL,
                                     category = NULL, se.fit = FALSE) {
  if (!inherits(object, "gam") || !identical(object$family$family, "multinomial_long"))
    stop("Supply a fitted multinomial_long model", call. = FALSE)
  index <- object$family$index
  if (is.null(newdata)) {
    if (!is.null(group) || !is.null(category))
      stop("Only supply group and category with newdata", call. = FALSE)
    lp <- object$linear.predictors
    if (se.fit) X <- stats::predict(object, type = "lpmatrix")
  } else {
    index <- .ml_index(group, category, colnames(index$row))
    if (!is.data.frame(newdata) || nrow(newdata) != length(group))
      stop("Supply identifiers for every newdata row", call. = FALSE)
    lp <- stats::predict(object, newdata, type = "link", na.action = stats::na.pass)
    if (se.fit) X <- stats::predict(object, newdata, type = "lpmatrix", na.action = stats::na.pass)
  }
  if (any(!is.finite(lp)))
    stop("Prediction requires complete groups and finite predictors", call. = FALSE)
  p <- .multinomial_prob(.ml_logits(lp, index))$p[index$cell]
  if (!se.fit) return(p)
  centre <- rowsum(p * X, index$id, reorder = FALSE)
  gradient <- p * (X - centre[index$id, , drop = FALSE])
  list(fit = p, se.fit = sqrt(pmax(0, rowSums((gradient %*% object$Vp) * gradient))))
}
