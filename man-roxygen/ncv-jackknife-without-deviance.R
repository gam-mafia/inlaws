#' @section NCV jackknife covariance:
#' If you delete several observations together and predict each row once
#' in its own neighbourhood, the default NCV or QNCV jackknife needs
#' deviance residuals. This family does not define them, so `gam()` stops
#' before fitting. Set `nei$jackknife <- FALSE` to keep the same criterion
#' and use the usual model covariance. Logical `TRUE` requests a direct
#' jackknife based on the supplied deletions. Ordinary leave-one-out
#' already uses the direct jackknife. See the family compatibility vignette.
