# gam() and scasm() run presetup after model.frame(), including for fit = FALSE.
# Install the checks once for families built from another constructor, and
# independently of NCV support.
.inlaws_general_family <- function(family) {
  stopifnot(inherits(family, "general.family"))
  # A derived family can replace its preparation function after inheriting
  # the setup checks (e.g. cgen_gammalss). Preserve the new function once.
  if (!identical(family$preinitialize, .inlaws_general_preinitialize)) {
    family$prepare.fit <- family$preinitialize
    family$preinitialize <- .inlaws_general_preinitialize
  }
  if (identical(family$check.offset, .inlaws_check_list_offset)) return(family)
  if (is.function(family$ncv))
    family <- .inlaws_jackknife_family(.inlaws_ncv_family(family))
  family$scale <- 1
  family$check.scale <- .inlaws_check_general_scale
  family$check.offset <- .inlaws_check_list_offset
  family$presetup <- as.expression(c(
    expression(if (is.list(formula)) family$check.offset(mf)),
    expression(if (exists("scale", inherits = FALSE))
      family$check.scale(scale, family)),
    family$presetup))
  family
}

# Dispersion is part of the response distribution. Nonpositive scale
# arguments tell mgcv to use the family's fixed external scale.
.inlaws_check_general_scale <- function(scale, family) {
  if (!isTRUE(family$scale == 1) || !is.numeric(scale) || length(scale) != 1L ||
      !is.finite(scale) || (scale > 0 && scale != 1))
    stop(family$family, " likelihood scale is fixed at one. ",
         "Omit scale or use scale = 1.", call. = FALSE)
}

.inlaws_general_preinitialize <- function(G) {
  # Reusing G skips presetup. estimate.gam records the requested scale in
  # sig2, while scasm sets a positive override on the family itself.
  family <- G$family
  family$check.scale(if (is.null(G$sig2)) 0 else G$sig2, family)

  # Use the resolved optimizer. NCV can switch an EFS request to BFGS,
  # and scasm.fit has its own update that handles linked penalties.
  optimizer <- get0("optimizer", envir = parent.frame(), inherits = FALSE)
  n <- length(G$sp)
  if (length(optimizer) && optimizer[1L] == "efs" && n > 0L) {
    # gam() maps free log smoothing parameters to penalties by L %*% rho
    # + lsp0. efsud needs the identity map. A fixed sp of 1 leaves lsp0
    # zero but still removes a column from L.
    L <- G$L
    if (any(G$lsp0 != 0) || (!is.null(L) &&
        (!identical(dim(L), c(n, n)) || any(L != diag(n)))))
      stop(family$family, " EFS requires all smoothing parameters free and unlinked, ",
           "or all fixed.", call. = FALSE)
  }

  # mgcv's estimate.gam() resolves these controls before preinitialization.
  # Only fields returned by prepare.fit are copied back to the setup.
  prepared <- list()
  if (!is.null(family$prepare.fit)) {
    G$method <- get0("method", envir = parent.frame(), inherits = FALSE)
    G$optimizer <- optimizer
    G$control <- get0("control", envir = parent.frame(), inherits = FALSE)
    prepared <- family$prepare.fit(G)
  }

  # The general-family EFS caller in mgcv 1.9-3 and 1.9-4 reads G$offxset.
  # Alias the final offsets, including any reshaping by the family. Remove
  # this field once the minimum mgcv version reaches 1.9-5.
  prepared$offxset <- if ("offset" %in% names(prepared)) prepared$offset else G$offset
  prepared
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
