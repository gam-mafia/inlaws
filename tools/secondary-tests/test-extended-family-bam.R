directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-extended-models.R"), local = TRUE)

# Treat convergence warnings as failures even if the fit reports success.
options(warn = 2)

# Ordinary BAM with several blocks of observations ------------------------

# A block size of 31 splits 96 rows across four blocks. Each fit must use
# the correct weights and offsets throughout, including in the last short
# block. Test ML and both REML implementations with theta fixed and free.
for (name in names(extended_families)) {
  dat <- extended_data(name)
  spec <- extended_families[[name]]
  for (theta in list(NULL, spec$theta)) {
    dispersion <- if (is.null(theta)) "estimated" else "fixed"
    for (method in c("REML", "ML", "fREML")) {
      label <- paste(name, "BAM", method, dispersion, "dispersion")
      fit <- bam(
        y ~ s(x, k = 5) + offset(mean_offset),
        data = dat,
        weights = case_weight,
        family = spec$family(theta),
        method = method,
        scale = 1,
        chunk.size = 31,
        nthreads = 1
      )
      check_extended_fit(fit, dat, method, theta, label)
    }
  }
}
