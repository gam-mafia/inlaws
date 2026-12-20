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

# gam.outer() fixes links after resolving the optimizer and any fixed sp,
# including for gam(G = ...). The same methods also run during bam() setup
# and can be called directly. Only inspect the caller of fix.family.link()
# when it is gam.outer().
.inlaws_clone_extended <- function(fam) {
  fam <- unserialize(serialize(fam, NULL))
  caller <- sys.parent(2L)
  if (fam$n.theta == 0L || !identical(sys.function(caller), mgcv::gam.outer))
    return(fam)

  outer <- sys.frame(caller)
  optimizer <- outer$optimizer
  G <- outer$G
  # With one penalty and no free sp, bfgs() drops the dimensions of
  # its 1 x 0 smoothing parameter map. Recheck with the weekly nb() fit
  # before lifting this guard. The 1.9-6 development build is affected.
  if (optimizer[1L] == "outer" && optimizer[2L] == "bfgs" &&
      length(G$S) == 1L && length(G$sp) == 0L) {
    # Keep the more specific initialization errors (including gpoisson()
    # deletion checks) ahead of this one, before the first BFGS step.
    fam$initialize <- as.expression(c(fam$initialize, expression(
      stop(family$family, " cannot use BFGS with a single fixed smoothing parameter ",
           "while estimating family parameters because of a bug in mgcv. ",
           "Use REML or ML with the default Newton optimizer and omit nei. ",
           "NCV, QNCV and supplementary scores via nei require BFGS.",
           call. = FALSE))))
  }
  fam
}

#' @export
#' @importFrom mgcv fix.family.link
fix.family.link.inlaws_extended <- function(fam) {
  fam <- .inlaws_clone_extended(fam)
  fam$.inlaws_isolated <- TRUE
  NextMethod()
}

.inlaws_extended_family <- function(family, positive_ml = FALSE) {
  class(family) <- c("inlaws_extended", "extended.family", "family")
  family$preinitialize <- .inlaws_extended_preinitialize
  if (positive_ml) family <- .inlaws_positive_ml_family(family)
  .inlaws_jackknife_family(family)
}

# Zero case weights can trigger a native failure in gam.fit4's ML penalty
# calculation, particularly when some working weights are negative.
# Check the resolved criterion here so gam(G = ...) is covered while
# ordinary bam() can still fit ML on its working Gaussian model.
.inlaws_positive_ml_family <- function(family) {
  family$initialize <- as.expression(c(
    expression(if (identical(get0("scoreType", inherits = FALSE), "ML") &&
                   any(weights == 0, na.rm = TRUE))
      stop(family$family, " gam() ML with zero weights is unsafe in mgcv. ",
           "Omit zero-weight rows before fitting or use REML.", call. = FALSE)),
    family$initialize))
  family
}
