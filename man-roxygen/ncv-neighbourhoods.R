#' @section NCV neighbourhood preprocessing:
#' In `gam()`, use integer row numbers in `nei$a` (deletions) and `nei$d`
#' (predictions). Each group needs an end position in `ma` and `md`. These
#' positions must increase strictly and end at `length(a)` and `length(d)`,
#' respectively. With one deletion group per row of complete data, omit
#' both `d` and `md` to predict each row once in data order.
#'
#' Apply any subset and remove rows with missing responses, predictors,
#' offsets or weights before constructing `nei`. Otherwise mgcv can change
#' the groups incorrectly when omitting rows. This family checks the
#' resulting indices and boundaries even on complete data and when `nei`
#' requests an NCV score during REML. Default leave-one-out (`nei = NULL`)
#' uses the retained rows. See the family compatibility vignette for details.
