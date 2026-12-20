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
      object <- object$family$finish(object, G)
      if (!is.null(nei) && !is.null(object$NCV))
        object <- object$family$sum.ncv(object, nei)
      if (isTRUE(nei$group.jackknife))
        object <- object$family$group.jackknife(object, G, nei$group.scale)
    }),
    sum.ncv = .ml_sum_ncv, group.jackknife = .ml_jackknife,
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

# mgcv reparameterises X before preinitialize(). The balanced root in Sl
# uses that same basis. If a penalty is fixed at zero, rebuild the root
# without it, transforming the remaining roots from the original basis.
.long_penalty_root <- function(G) {
  E <- attr(G$Sl, "E")
  if (is.null(G$L) || !length(G$rS)) return(E)
  fixed <- rowSums(abs(G$L)) == 0
  # gam(G = ..., sp = 0) encodes zero as a log multiplier of -30.
  zero <- fixed & G$lsp0 == -30
  np <- length(G$pP$S)
  if (np && any(G$pP$sp == 0))
    zero[seq_len(np)] <- zero[seq_len(np)] |
      drop(abs(G$pP$L) %*% as.numeric(G$pP$sp == 0)) > 0
  for (sm in G$smooth) {
    if (!any(sm$sp == 0)) next
    i <- np + seq.int(sm$first.sp, sm$last.sp)
    if (length(i) == length(sm$sp)) zero[i] <- zero[i] | sm$sp == 0
  }
  if (!any(zero)) return(E)
  if (all(zero)) return(NULL)
  roots <- t(do.call(cbind, G$rS[!zero]))
  mgcv::Sl.initial.repara(G$Sl, roots, both.sides = FALSE)
}

.long_contrasts <- function(X, rows, k = seq_len(ncol(X))) {
  other <- rows[, -1L, drop = FALSE]
  X[as.vector(other), k, drop = FALSE] -
    X[rep(rows[, 1L], ncol(other)), k, drop = FALSE]
}

# Test estimability on the scale seen by the likelihood. Stacking the
# predictors in the same coefficient space also allows for shared columns.
.long_check_rank <- function(G, data) {
  X <- G$X
  p <- ncol(X)
  jj <- attr(X, "lpi")
  if (is.null(jj)) jj <- list(seq_len(p))
  rows <- G$family$index$row
  active <- data$w > 0
  n <- sum(active) * (ncol(rows) - 1L)
  phi <- if (length(jj) == 2L) rows[active & rowSums(data$counts) > 1, 1L]
  Z <- matrix(0, n + length(phi), p)
  k <- jj[[1L]]
  Z[seq_len(n), k] <- .long_contrasts(X, rows[active, , drop = FALSE], k)
  if (length(phi)) {
    k <- jj[[2L]]
    Z[n + seq_along(phi), k] <- X[phi, k, drop = FALSE]
  }
  # The default (non-LAPACK) QR compares the residual norm of each
  # column with its original norm, so changes of units are harmless.
  if (!p || qr(rbind(Z, .long_penalty_root(G)), tol = sqrt(.Machine$double.eps))$rank < p)
    stop("The model is not identifiable. Unpenalised logit effects must vary within ",
         "positive-weight groups and give independent category contrasts.",
         if (length(phi)) paste0(" Check concentration effects using only ",
                                 "positive-weight groups with totals above one."),
         call. = FALSE)
}
