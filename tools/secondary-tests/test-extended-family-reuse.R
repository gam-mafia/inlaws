directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-extended-models.R"), local = TRUE)

# Treat convergence warnings as failures even if the fit reports success.
options(warn = 2)

# Reuse one family object across two different BAM fits -------------------

# Each fitted family stores its estimated dispersion in an environment.
# Changing the basis dimension and dropping the offset in the second fit
# must leave both the original family and the first model's estimate intact.
for (name in names(extended_families)) {
  dat <- extended_data(name)
  spec <- extended_families[[name]]
  for (discrete in c(FALSE, TRUE)) {
    engine <- if (discrete) "discrete BAM" else "ordinary BAM"
    label <- paste(name, engine, "fREML")
    template <- spec$family()
    initial <- template$getTheta(TRUE)

    fit_bam <- function(model) {
      bam(
        model,
        data = dat,
        weights = case_weight,
        family = template,
        method = "fREML",
        discrete = discrete,
        scale = 1,
        nthreads = 1
      )
    }

    first <- fit_bam(y ~ s(x, k = 5) + offset(mean_offset))
    saved <- first$family$getTheta(TRUE)
    second <- fit_bam(y ~ s(x, k = 4))
    expect_numeric_equal(
      template$getTheta(TRUE), initial,
      tolerance = 1e-6,
      info = paste(label, "original family")
    )
    expect_numeric_equal(
      first$family$getTheta(TRUE), saved,
      tolerance = 1e-6,
      info = paste(label, "first fitted family")
    )

    # Recompute the first model's likelihood after fitting the second.
    # This also checks discrete fREML with estimated dispersion.
    check_extended_fit(first, dat, "fREML", NULL, paste(label, "first fit"))
    check_extended_fit(second, dat, "fREML", NULL, paste(label, "second fit"))
  }
}
