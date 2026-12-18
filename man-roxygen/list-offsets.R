#' @section Offsets with a list of formulas:
#' Put each `offset()` term in the formula for the predictor it affects.
#' Combine contributions to the same predictor in one term, such as
#' `offset(a + b)`. Supply the variables used in these terms in `newdata`
#' when predicting.
#'
#' With a list of formulas, omit the separate `offset` argument or set
#' `offset = NULL`. Other values cause an error, even for a list containing
#' one formula.
