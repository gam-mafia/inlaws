#' @section NCV jackknife covariance:
#' In `gam()` with NCV or QNCV, predicting each row once in a separate
#' neighbourhood can trigger a jackknife based on residual ratios. When
#' this calculation would apply offsets twice or pair predictions with
#' the wrong rows, inlaws stops. Set `nei$jackknife <- FALSE` to keep the
#' deletion and prediction sets and use the usual model covariance.
#' Ordinary leave-one-out avoids this correction. See the family
#' compatibility vignette for details.
