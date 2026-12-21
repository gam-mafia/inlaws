# Retain the R implementation for sandwich estimates, resampling, and
# derivative layouts other than the dense, fully packed multinomial case.
.mln_gh <- function(X, z, family, d1b = 0, deriv = 0L, fh = NULL, D = NULL,
                    sandwich = FALSE) {
  jj <- attr(X, "lpi")
  if (!is.null(z$contracted))
    return(.Call(C_mln_gh_trace, X, jj, z$l1, z$l2, z$contracted, d1b))
  if (sandwich || !deriv %in% 0:2 || !is.matrix(X) || !is.double(X) ||
      !is.null(attr(z$l1, "remap")) || !is.null(attr(z$l2, "remap")) ||
      !is.null(attr(z$l3, "remap"))) {
    tri <- family$tri
    return(.inlaws_gamlss_gh(X, jj, z$l1, z$l2, tri$i2, l3 = z$l3,
      i3 = tri$i3, d1b = d1b, deriv = deriv, fh = fh, D = D,
      sandwich = sandwich))
  }
  .Call(C_mln_gh, X, jj, z$l1, z$l2, z$l3, d1b, as.integer(deriv), fh)
}

# Each block returns its own score and Hessian. d1H holds a single-use
# accumulator until the last block returns the ordinary list of matrices.
.mln_gh_accumulate <- function(X, z, d1b, state, last) {
  .Call(C_mln_gh_accumulate, X, attr(X, "lpi"), z$l1, z$l2, z$l3,
        d1b, state, last)
}
