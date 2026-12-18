# gam() calls nanei() after model.frame() and before general-family presetup.
# In mgcv 1.9-4 partial removals leave cumulative boundaries unchanged; an
# empty removal index also makes x[-integer(0)] discard the entire index set.
# Whole-group removal can be correct, so do not reject omission itself.
# Check the resulting structure rather than presuming a later version fixes it.
.inlaws_check_ncv_nei <- function(nei, omitted, n) {
  if (is.null(nei)) return(invisible(NULL))

  # On complete data estimate.gam defaults to leave-one-out if either
  # deletion field is absent. With n deletion groups it can also supply
  # d = md = 1:n. After nanei() both adjusted sets must be intact.
  if (!length(omitted) && (is.null(nei$a) || is.null(nei$ma)))
    return(invisible(NULL))
  valid <- function(index, end) {
    is.numeric(index) && is.numeric(end) && length(end) > 0L &&
      all(is.finite(index)) && all(index >= 1 & index <= n & index == round(index)) &&
      all(is.finite(end)) && all(end == round(end)) &&
      all(diff(c(0, end)) > 0) && end[length(end)] == length(index)
  }
  predictions <- if (!length(omitted) && is.null(nei$d)) {
    length(nei$ma) == n
  } else {
    length(nei$ma) == length(nei$md) && valid(nei$d, nei$md)
  }
  if (!valid(nei$a, nei$ma) || !predictions) {
    if (!length(omitted))
      stop("Invalid NCV/QNCV neighbourhoods. Use integer row indices from 1 to ",
           n, " and matching cumulative group boundaries in ma and md that ",
           "increase strictly and end at length(a) and length(d), respectively. ",
           "Omit d and md only with one deletion group per row.", call. = FALSE)
    version <- utils::packageDescription("mgcv", fields = "Version")
    stop("NCV/QNCV explicit nei neighbourhoods are unsafe after missing-row ",
      "omission with installed mgcv ", version, ": upstream neighbourhood ",
      "preprocessing left inconsistent indices or cumulative group boundaries. ",
      "Remove incomplete observations using all relevant response, predictor, ",
      "offset and weight variables (and apply subset selection), then construct ",
      "nei using the resulting data's row indices; or use REML without nei.",
      call. = FALSE)
  }
  invisible(NULL)
}

# Match gam.outer's leave-one-out test both before and after estimate.gam
# fills in omitted fields. A singleton deletion can predict a different row.
.inlaws_grouped_nei <- function(nei) {
  if (is.null(nei$a) || is.null(nei$ma)) return(FALSE)
  if (length(nei$a) != length(nei$ma)) return(TRUE)
  d <- if (is.null(nei$d)) seq_along(nei$ma) else nei$d
  !identical(d, nei$a) && !isTRUE(all.equal(d, nei$a))
}

# Only gam() supplies both nei and optimizer to this general-family hook.
# scasm has no nei. bam() has already converted NCV indices to zero-based
# positions and will reject general families itself.
.inlaws_ncv_family <- function(family) {
  stopifnot(inherits(family, "general.family"), is.function(family$ncv))
  if (identical(family$check.nei, .inlaws_check_ncv_nei)) return(family)
  family$check.nei <- .inlaws_check_ncv_nei
  family$presetup <- as.expression(c(
    expression(if (exists("nei", inherits = FALSE) &&
                   exists("optimizer", inherits = FALSE))
      family$check.nei(nei, attr(mf, "na.action"), nrow(mf))),
    family$presetup))
  family
}
