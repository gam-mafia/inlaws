# Clone before bam retains separate local and G$family references. Replacing
# the family again in preinitialize would leave its final AIC using old theta.
.inlaws_extended_preinitialize <- function(y, family, guard_ncv = TRUE) {
  # mgcv sets qapprox for GAM NCV/QNCV, including NCV requested via nei.
  if (guard_ncv && !is.null(family$qapprox) && utils::packageVersion("mgcv") == "1.9.4")
    stop("gam NCV/QNCV is unavailable with mgcv 1.9-4 due to upstream NCV bugs; ",
         "use REML or ML pending reassessment with the next mgcv release", call. = FALSE)
  if (!isTRUE(family$.inlaws_isolated))
    family <- unserialize(serialize(family, NULL))
  list(family = family)
}

#' @export
#' @importFrom mgcv fix.family.link
fix.family.link.inlaws_extended <- function(fam) {
  fam <- unserialize(serialize(fam, NULL))
  fam$.inlaws_isolated <- TRUE
  NextMethod()
}

.inlaws_extended_family <- function(family, positive_ml = FALSE) {
  class(family) <- c("inlaws_extended", "extended.family", "family")
  family$preinitialize <- .inlaws_extended_preinitialize
  # The gam.fit4 ML penalty calculation can fail in native code at zero
  # curvature, including on the development build after mgcv 1.9-5.
  # Check the resolved score at initialization, also for gam(G = ...).
  # Ordinary bam() fits ML on its working Gaussian model separately.
  if (positive_ml) family$initialize <- as.expression(c(
    expression(if (identical(get0("scoreType", inherits = FALSE), "ML") &&
                   any(weights == 0, na.rm = TRUE))
      stop(family$family, " gam() ML with zero weights is unsafe in mgcv. ",
           "Omit zero-weight rows before fitting or use REML.", call. = FALSE)),
    family$initialize))
  .inlaws_jackknife_family(family)
}
