directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-extended-models.R"), local = TRUE)

# Treat convergence warnings as failures even if the fit reports success.
options(warn = 2)

# Discrete BAM with neighbourhood cross-validation ------------------------

# Discrete BAM selects the smoothness of its working model by NCV.
# Check convergence and the reported likelihood for each dispersion setting.
# The primary suite and the family reuse tests cover discrete fREML.
for (name in names(extended_families)) {
  dat <- extended_data(name)
  spec <- extended_families[[name]]
  for (theta in list(NULL, spec$theta)) {
    dispersion <- if (is.null(theta)) "estimated" else "fixed"
    label <- paste(name, "discrete BAM NCV", dispersion, "dispersion")
    fit <- bam(
      y ~ s(x, k = 5) + offset(mean_offset),
      data = dat,
      weights = case_weight,
      family = spec$family(theta),
      method = "NCV",
      discrete = TRUE,
      scale = 1,
      nthreads = 1
    )
    check_extended_fit(fit, dat, "NCV", theta, label)
  }
}
