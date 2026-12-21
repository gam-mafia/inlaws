# Compare corresponding components with the older stage as the reference.
differences <- function(ref, new) {
  stopifnot(identical(names(ref), names(new)))
  compare <- function(a, b) {
    stopifnot(is.numeric(a), is.numeric(b), length(a) > 0L,
              length(a) == length(b), identical(dim(a), dim(b)))
    delta <- abs(a - b)
    c(max_abs = max(delta), max_scaled = max(delta / (1 + abs(a))))
  }
  errors <- t(mapply(compare, ref, new))
  stopifnot(all(is.finite(errors)))
  data.frame(component = names(ref), errors, row.names = NULL)
}
