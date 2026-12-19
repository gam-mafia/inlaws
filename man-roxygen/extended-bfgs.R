#' @section BFGS with fixed smoothness:
#' If the model has exactly one penalty and you fix its smoothing
#' parameter (for example, `sp = 0.25`), use `gam()` with REML or ML, the
#' default Newton optimizer and no `nei` to estimate family parameters.
#' A dimension error in mgcv prevents BFGS from fitting this model.
#' inlaws checks for this combination and stops with an explanation.
#'
#' `gam()` selects BFGS for NCV, QNCV and any non-`NULL` `nei`, even if
#' you request Newton. The restriction does not apply when the smoothing
#' parameter is estimated, all family parameters are fixed, or the model
#' has multiple penalties. It does not affect `bam()`.
