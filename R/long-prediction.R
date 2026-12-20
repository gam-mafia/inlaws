# Collect the whole prediction design before normalising. predict.gam()
# may split one group over several blocks and does not know the row map.
.long_context <- function(object, data = NULL, group = NULL, category = NULL,
                          totals = NULL) {
  f <- object$family
  index <- f$index
  b <- stats::coef(object)
  if (is.null(data)) {
    if (!is.null(group) || !is.null(category))
      stop("Only supply group and category with newdata", call. = FALSE)
    base <- as.matrix(object$linear.predictors)
    X <- stats::predict(object, type = "lpmatrix")
    if (is.null(totals)) totals <- rowSums(.ml_matrix(object$y, index))
  } else {
    index <- .ml_index(group, category, colnames(index$row))
    if (!is.data.frame(data) || nrow(data) != length(group))
      stop("Supply identifiers for every newdata row", call. = FALSE)
    base <- as.matrix(stats::predict(object, data, type = "link", na.action = stats::na.pass))
    X <- stats::predict(object, data, type = "lpmatrix", na.action = stats::na.pass)
  }
  n <- length(index$id)
  if (nrow(base) != n || nrow(X) != n || any(!is.finite(base)) || any(!is.finite(X)))
    stop("Prediction requires complete groups and finite predictors", call. = FALSE)
  if (!is.null(totals) && (!is.numeric(totals) || !is.null(dim(totals)) ||
      length(totals) != nrow(index$row) ||
      any(!is.finite(totals) | totals < 0 | totals > 2^53 | totals != floor(totals))))
    stop("Supply one nonnegative integer per group in totals, at most 2^53", call. = FALSE)
  require_totals <- function() {
    if (is.null(totals))
      stop("Supply totals in order of first appearance of groups in newdata", call. = FALSE)
    totals[index$id]
  }
  jj <- attr(X, "lpi")
  if (is.null(jj)) jj <- list(seq_along(b))
  if (length(jj) != f$nlp || ncol(base) != f$nlp)
    stop("Prediction design does not match the model", call. = FALSE)
  if (f$nlp == 2L) {
    ref <- index$row[index$id, 1L]
    if (any(X[, jj[[2L]], drop = FALSE] != X[ref, jj[[2L]], drop = FALSE]) ||
        any(base[, 2L] != base[ref, 2L]))
      stop("Concentration predictors and offsets must be constant within each group",
           call. = FALSE)
  }
  # The fitted predictor contains all offsets. Update just the contribution
  # of the coefficients, including any columns shared between formulas.
  linear <- function(beta) {
    change <- beta - b
    lp <- base
    for (j in seq_along(jj)) {
      k <- jj[[j]]
      lp[, j] <- base[, j] + drop(X[, k, drop = FALSE] %*% change[k])
    }
    lp
  }
  predict <- function(beta, quantity = "parameters", Vb = NULL) {
    quantity <- match.arg(quantity, c("parameters", "expectation", "concentration"))
    lp <- linear(beta)
    if (quantity == "concentration") {
      if (f$nlp != 2L) stop("This family has no concentration parameter", call. = FALSE)
      fit <- exp(lp[, 2L])
      k <- jj[[2L]]
      parameter <- quantity
    } else {
      p <- .multinomial_prob(.ml_logits(lp[, 1L], index))$p[index$cell]
      fit <- if (quantity == "expectation") require_totals() * p else p
      k <- jj[[1L]]
      parameter <- if (quantity == "expectation") quantity else "probability"
    }
    se <- NULL
    if (!is.null(Vb)) {
      Z <- X[, k, drop = FALSE]
      if (quantity != "concentration") {
        centre <- rowsum(p * Z, index$id, reorder = FALSE)
        Z <- Z - centre[index$id, , drop = FALSE]
      }
      D <- fit * Z
      se <- sqrt(pmax(0, rowSums((D %*% Vb[k, k, drop = FALSE]) * D)))
    }
    list(fit = fit, se.fit = se, parameter = parameter)
  }
  draw <- function(beta) {
    require_totals()
    lp <- linear(beta)
    p <- .multinomial_prob(.ml_logits(lp[, 1L], index))
    probs <- p$p
    if (f$nlp == 2L) {
      phi <- exp(lp[index$row[, 1L], 2L])
      probs <- .inlaws_dirichlet_draw(probs * phi, p$logp)
    }
    .inlaws_multinomial_draw(probs, totals)[index$cell]
  }
  list(predict = predict, draw = draw, discrete = TRUE)
}

#' @rdname multinomial_long
#' @export
predict_multinomial_long <- function(object, newdata = NULL, group = NULL,
                                     category = NULL, se.fit = FALSE) {
  if (!inherits(object, "gam") || !identical(object$family$family, "multinomial_long"))
    stop("Supply a fitted multinomial_long model", call. = FALSE)
  context <- .long_context(object, newdata, group, category)
  out <- context$predict(stats::coef(object), Vb = if (se.fit) object$Vp)
  if (se.fit) out[c("fit", "se.fit")] else out$fit
}

#' @rdname dirmult_long
#' @export
predict_dirmult_long <- function(object, newdata = NULL, group = NULL,
                                 category = NULL, se.fit = FALSE) {
  if (!inherits(object, "gam") || !identical(object$family$family, "dirmult_long"))
    stop("Supply a fitted dirmult_long model", call. = FALSE)
  context <- .long_context(object, newdata, group, category)
  b <- stats::coef(object)
  V <- if (se.fit) object$Vp
  p <- context$predict(b, Vb = V)
  phi <- context$predict(b, "concentration", V)
  fit <- cbind(probability = p$fit, concentration = phi$fit)
  if (!se.fit) return(fit)
  list(fit = fit, se.fit = cbind(probability = p$se.fit, concentration = phi$se.fit))
}
