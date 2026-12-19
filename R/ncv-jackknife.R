# At initialize, mgcv has filled in the neighbourhoods and selected the
# criterion, including for gam(G = ...). QNCV also uses scoreType = "NCV".
# A supplementary NCV calculation during REML has jackknife disabled.
.inlaws_jackknife_family <- function(family) {
  family$check.jackknife <- .inlaws_check_jackknife
  family$initialize <- as.expression(c(
    expression(if (exists("scoreType", inherits = FALSE) &&
                   identical(scoreType, "NCV") && !is.null(nei))
      family$check.jackknife(nei, offset, nrow(x), family)),
    family$initialize))
  family
}

.inlaws_check_jackknife <- function(nei, offset, n, family) {
  # gam(G = ...) and extended families bypass general-family presetup.
  # estimate.gam checks ranges and increasing boundaries, but permits
  # trailing indices outside every group, even with jackknife disabled.
  if (nei$ma[length(nei$ma)] != length(nei$a) ||
      nei$md[length(nei$md)] != length(nei$d))
    stop("Invalid NCV/QNCV cumulative group boundaries. The last ma and md ",
         "must equal length(a) and length(d), respectively.", call. = FALSE)

  # Mirror gam.outer's choice of covariance estimator. Negative means
  # automatic, zero disables it, and mgcv uses 10 for the internal refit
  # that returns coefficient changes rather than an NCV criterion.
  jk <- nei$jackknife
  if (is.null(jk) || jk == 0 || jk > 2) return(invisible(NULL))
  # gam.outer uses attribute-sensitive comparisons to choose a covariance
  # estimator. Names on d can disable it and names on a can turn ordinary
  # leave-one-out into grouped deletion. At this stage the outer caller's
  # indices cannot be changed locally, including when fitting a precomputed G.
  if (!is.null(names(nei$a)) || !is.null(names(nei$d)))
    stop("Named NCV/QNCV indices can change the jackknife covariance. ",
         "Use unname() on nei$a and nei$d or set nei$jackknife = FALSE.",
         call. = FALSE)
  loo <- !.inlaws_grouped_nei(nei)
  if (loo && jk < 0) return(invisible(NULL))

  # The default correction runs only for n groups predicting each row
  # once. Only logical TRUE selects the direct jackknife for such groups.
  # Avoid sorting the usual ordered predictions on every optimizer step.
  complete <- length(nei$md) == n && length(nei$d) == n
  ordered <- complete && all(nei$d == seq_len(n))
  if (complete && !ordered)
    complete <- isTRUE(all.equal(sort(nei$d), seq_len(n)))
  if (!complete) {
    if (jk < 0) return(invisible(NULL))
    stop("NCV/QNCV jackknife covariance requires one prediction per row ",
         "in separate neighbourhoods. Set nei$jackknife = FALSE.", call. = FALSE)
  }
  if (loo || isTRUE(jk)) return(invisible(NULL))

  if (isTRUE(family$no.deviance.residuals))
    stop("NCV/QNCV residual-ratio jackknife covariance requires deviance residuals, ",
         "which ", family$family, "() does not define. Set nei$jackknife = FALSE ",
         "to retain these neighbourhoods without jackknife covariance.", call. = FALSE)

  # The residual-ratio correction pairs fitted values in prediction
  # order with responses in data order. It also adds offsets to eta.cv,
  # which already includes them for general families and, since mgcv
  # 1.9-5, for extended families fitted by gam.fit4.
  if (!ordered)
    stop("NCV/QNCV residual-ratio jackknife covariance requires predictions ",
         "in data order. Reorder the neighbourhoods or set nei$jackknife = FALSE.",
         call. = FALSE)
  nonzero <- function(x) any(x != 0)
  has_offset <- if (is.list(offset)) any(vapply(offset, nonzero, logical(1))) else
    nonzero(offset)
  if (has_offset && (inherits(family, "general.family") ||
                     utils::packageVersion("mgcv") >= "1.9.5"))
    stop("NCV/QNCV residual-ratio jackknife covariance is unsafe with nonzero ",
         "offsets because mgcv can apply them twice. Set nei$jackknife = FALSE ",
         "to retain the neighbourhoods without jackknife covariance.",
         call. = FALSE)
  invisible(NULL)
}

# gam.outer substitutes inverse-linked held-out values without replacing
# linear.predictors. Match on the response scale *before* applying the links
# again, since finite logits can round to probabilities of zero or one.
# Call only on the parameter matrix, before any response postprocessing.
.inlaws_residual_eta <- function(object) {
  mu <- object$fitted.values
  links <- object$family$linfo
  matches <- function(eta) {
    if (!identical(dim(eta), dim(mu))) return(FALSE)
    for (j in seq_along(links))
      if (!isTRUE(all(links[[j]]$linkinv(eta[, j]) == mu[, j]))) return(FALSE)
    TRUE
  }
  if (matches(object$linear.predictors)) return(object$linear.predictors)
  held <- attr(object$gcv.ubre, "eta.cv", exact = TRUE)
  if (matches(held)) return(held)
  do.call(cbind, lapply(seq_along(links), function(j) links[[j]]$linkfun(mu[, j])))
}
