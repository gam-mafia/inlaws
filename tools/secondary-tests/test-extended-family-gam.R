directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-extended-models.R"), local = TRUE)

# Treat convergence warnings as failures even if the fit reports success.
options(warn = 2)

# Fit GAMs by ML and REML with fixed and estimated dispersion --------------

# Both methods must fit the weighted smooth and preserve the offset. The
# primary suite already checks estimated-dispersion REML for three families.
# For CMP, estimating nu requires a fresh mean inversion at each update.
for (name in names(extended_families)) {
  dat <- extended_data(name)
  spec <- extended_families[[name]]
  for (theta in list(NULL, spec$theta)) {
    dispersion <- if (is.null(theta)) "estimated" else "fixed"
    methods <- if (name == "cmp" || !is.null(theta)) c("ML", "REML") else "ML"

    for (method in methods) {
      label <- paste(name, "GAM", method, dispersion, "dispersion")
      fit <- gam(
        y ~ s(x, k = 5) + offset(mean_offset),
        data = dat,
        weights = case_weight,
        family = spec$family(theta),
        method = method
      )
      check_extended_fit(fit, dat, method, theta, label)
    }
  }
}
