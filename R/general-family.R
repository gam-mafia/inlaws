# gam() and scasm() run presetup after model.frame(), including for fit = FALSE.
# Install the check once for families built from another constructor, and
# independently of NCV support.
.inlaws_general_family <- function(family) {
  stopifnot(inherits(family, "general.family"))
  if (identical(family$check.offset, .inlaws_check_list_offset)) return(family)
  if (is.function(family$ncv))
    family <- .inlaws_jackknife_family(.inlaws_ncv_family(family))
  family$check.offset <- .inlaws_check_list_offset
  family$presetup <- as.expression(c(
    expression(if (is.list(formula)) family$check.offset(mf)),
    family$presetup))
  family
}

.inlaws_check_list_offset <- function(mf) {
  # model.frame() appends a non-NULL offset argument after the formula
  # variables. Inspect only these extra columns in case a predictor itself
  # is named "(offset)". The variables call is list(...), so its length
  # includes the function name and gives the first extra column index.
  first_extra <- length(attr(stats::terms(mf), "variables"))
  if (any(which(names(mf) == "(offset)") >= first_extra))
    stop("The 'offset' argument is not supported with a list of formulas. ",
         "Specify offsets using offset() in the appropriate formula.", call. = FALSE)
}
