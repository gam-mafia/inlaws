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
    if (is.null(totals)) totals <- rowSums(.ml_matrix(object$y, index))
  } else {
    index <- .ml_index(group, category, colnames(index$row))
    if (!is.data.frame(data) || nrow(data) != length(group))
      stop("Supply identifiers for every newdata row", call. = FALSE)
    base <- as.matrix(stats::predict(object, data, type = "link", na.action = stats::na.pass))
  }
  n <- length(index$id)
  if (nrow(base) != n || ncol(base) != f$nlp || any(!is.finite(base)))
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
  # Fitted probabilities for diagnostic plots only need the stored logits.
  # Build the design once for new data, standard errors or other coefficients.
  design <- NULL
  get_design <- function() {
    if (!is.null(design)) return(design)
    X <- if (is.null(data)) stats::predict(object, type = "lpmatrix") else
      stats::predict(object, data, type = "lpmatrix", na.action = stats::na.pass)
    jj <- attr(X, "lpi")
    if (is.null(jj)) jj <- list(seq_along(b))
    if (nrow(X) != n || ncol(X) != length(b) || length(jj) != f$nlp || any(!is.finite(X)))
      stop("Prediction design does not match the model", call. = FALSE)
    if (f$nlp == 2L) {
      # Recover the offset from the link if mgcv omits it or a smooth adds one.
      k <- jj[[2L]]
      phi <- X[, k, drop = FALSE]
      offsets <- attr(X, "model.offset")
      off <- if (is.list(offsets) && length(offsets) >= 2L && is.null(attr(X, "offset"))) {
        offsets[[2L]]
      } else {
        base[, 2L] - drop(phi %*% b[k])
      }
      .dml_check_concentration(phi, index, off, base[, 2L])
    }
    design <<- list(X = X, jj = jj)
    design
  }
  if (!is.null(data)) get_design()
  # The fitted predictor contains all offsets. Update just the contribution
  # of the coefficients, including any columns shared between formulas.
  linear <- function(beta) {
    if (identical(beta, b)) return(base)
    mat <- get_design()
    change <- beta - b
    lp <- base
    for (j in seq_along(mat$jj)) {
      k <- mat$jj[[j]]
      lp[, j] <- base[, j] + drop(mat$X[, k, drop = FALSE] %*% change[k])
    }
    if (any(!is.finite(lp)))
      stop("Coefficient draws must give finite linear predictors", call. = FALSE)
    lp
  }
  predict <- function(beta, quantity = "parameters", Vb = NULL) {
    quantity <- match.arg(quantity, c("parameters", "expectation", "concentration"))
    lp <- linear(beta)
    if (quantity == "concentration") {
      if (f$nlp != 2L) stop("This family has no concentration parameter", call. = FALSE)
      fit <- exp(lp[, 2L])
      parameter <- quantity
    } else {
      p <- .multinomial_prob(.ml_logits(lp[, 1L], index))$p[index$cell]
      fit <- if (quantity == "expectation") require_totals() * p else p
      parameter <- if (quantity == "expectation") quantity else "probability"
    }
    se <- NULL
    if (!is.null(Vb)) {
      mat <- get_design()
      k <- mat$jj[[if (quantity == "concentration") 2L else 1L]]
      Z <- mat$X[, k, drop = FALSE]
      if (quantity != "concentration") {
        centre <- rowsum(p * Z, index$id, reorder = FALSE)
        Z <- Z - centre[index$id, , drop = FALSE]
      }
      # For concentration, apply the exp() derivative after computing
      # the log-scale SE. Squaring a large concentration can overflow
      # even when both the estimate and its SE are representable.
      D <- if (quantity == "concentration") Z else fit * Z
      se <- sqrt(pmax(0, rowSums((D %*% Vb[k, k, drop = FALSE]) * D)))
      if (quantity == "concentration") se <- exp(lp[, 2L] + log(se))
    }
    if (quantity == "concentration") {
      # Use the same category as the likelihood, retaining input row names.
      ref <- index$row[index$id, 1L]
      fit[] <- fit[ref]
      if (!is.null(se)) se[] <- se[ref]
      if (any(!is.finite(fit) | fit == 0) || any(!is.finite(se)))
        warning("Concentration or its standard error is outside the numerical range. ",
                "Use predict(..., type = 'link') for log concentration.", call. = FALSE)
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
      probs <- .inlaws_dirmult_probabilities(probs, p$logp, phi)
    }
    .inlaws_multinomial_draw(probs, totals)[index$cell]
  }
  list(predict = predict, draw = draw, discrete = TRUE)
}

.long_vcov <- function(object, unconditional) {
  if (!isTRUE(unconditional) && !isFALSE(unconditional))
    stop("unconditional must be TRUE or FALSE", call. = FALSE)
  if (unconditional && is.null(object$Vc))
    warning("Smoothness uncertainty corrected covariance not available. ",
            "Using conditional standard errors.", call. = FALSE)
  if (unconditional) stats::vcov(object, unconditional = TRUE) else object$Vp
}

#' @rdname multinomial_long
#' @export
predict_multinomial_long <- function(object, newdata = NULL, group = NULL,
                                     category = NULL, se.fit = FALSE,
                                     unconditional = FALSE) {
  if (!inherits(object, "gam") || !identical(object$family$family, "multinomial_long"))
    stop("Supply a fitted multinomial_long model", call. = FALSE)
  context <- .long_context(object, newdata, group, category)
  V <- if (se.fit) .long_vcov(object, unconditional)
  out <- context$predict(stats::coef(object), Vb = V)
  if (se.fit) out[c("fit", "se.fit")] else out$fit
}

#' @rdname dirmult_long
#' @export
predict_dirmult_long <- function(object, newdata = NULL, group = NULL,
                                 category = NULL, se.fit = FALSE,
                                 unconditional = FALSE) {
  if (!inherits(object, "gam") || !identical(object$family$family, "dirmult_long"))
    stop("Supply a fitted dirmult_long model", call. = FALSE)
  context <- .long_context(object, newdata, group, category)
  b <- stats::coef(object)
  V <- if (se.fit) .long_vcov(object, unconditional)
  p <- context$predict(b, Vb = V)
  phi <- context$predict(b, "concentration", V)
  fit <- cbind(probability = p$fit, concentration = phi$fit)
  if (!se.fit) return(fit)
  list(fit = fit, se.fit = cbind(probability = p$se.fit, concentration = phi$se.fit))
}
