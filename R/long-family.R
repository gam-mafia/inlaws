# Whole compositions share a row map, prediction design and deletion unit.
.long_family <- function(index, family) {
  family <- c(family, list(
    index = index, available.derivs = 1L,
    presetup = expression({
      if (family$nlp == 2L && (!is.list(formula) || length(formula) != 2L))
        stop("Use a category formula and a log concentration formula with dirmult_long",
             call. = FALSE)
      if (!is.null(cl$subset) || !is.null(attr(mf, "na.action")))
        stop("Filter complete groups before constructing ", family$family, call. = FALSE)
      if (is.null(nei) && method %in% c("NCV", "QNCV"))
        nei <- family$expand.nei(family$index)
      else if (!is.null(nei))
        family$check.groups(nei, family$index)
    }),
    ncv = .ml_ncv, expand.nei = .ml_expand_nei, check.groups = .ml_check_groups,
    postproc = expression({
      object <- object$family$finish(object, G$offset)
      if (isTRUE(nei$group.jackknife))
        object <- object$family$group.jackknife(object, G$Sl)
    }),
    group.jackknife = .ml_jackknife,
    predict = function(...) stop("Use predict_multinomial_long() or predict_dirmult_long() ",
                                 "to keep groups intact.", call. = FALSE),
    residuals = .long_residuals,
    gratia_diagnostics = .long_diagnostics(index, family$nlp == 2L),
    gratia_grouped = .long_context,
    d2link = 1, d3link = 1, d4link = 1, ls = 1, discrete.ok = FALSE
  ))
  class(family) <- c("general.family", "extended.family", "family")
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

.long_validate <- function(G) {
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
  list(counts = counts, w = w)
}
