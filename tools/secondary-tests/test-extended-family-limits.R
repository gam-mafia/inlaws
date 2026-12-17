directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-extended-limits.R"), local = TRUE)

# Treat convergence warnings as failures even if the fit reports success.
options(warn = 2)

# Compare weighted count models under ML and leave-one-out NCV.
# Omit offsets because the native Poisson NCV calculation omits them.
counts <- extended_poisson_data()
for (method in c("ML", "NCV")) {
  fit_gam <- function(family) {
    gam(
      y ~ s(x, k = 5),
      data = counts,
      weights = case_weight,
      family = family,
      method = method
    )
  }
  check_poisson_limit(fit_gam, paste("gam", method))
}

# Blocks of 31 force bam() to combine contributions from several blocks.
for (method in c("REML", "ML", "fREML")) {
  check_bam_limit(counts, method, discrete = FALSE)
}

# The primary suite checks the same binned model with fREML. Here the
# smoothness is selected by NCV on the working model.
check_bam_limit(counts, "NCV", discrete = 30)

# Repeat the uncensored Gamma and log-normal comparisons with ML selecting
# the smoothness of the mean. The primary suite uses REML.
check_uncensored_limits("ML")
