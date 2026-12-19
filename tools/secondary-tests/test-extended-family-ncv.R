directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-extended-models.R"), local = TRUE)

# Treat convergence warnings as failures even if the fit reports success.
options(warn = 2)

# Default and explicit leave-one-out neighbourhoods -----------------------

# Each neighbourhood removes one observation and predicts the same row.
# Compare the two ways of specifying this criterion, including the weights,
# offset and both columns of the response for censored observations.
for (name in names(extended_families)) {
  dat <- extended_data(name)
  spec <- extended_families[[name]]
  rows <- seq_len(nrow(dat))
  singletons <- list(a = rows, ma = rows, d = rows, md = rows)

  # Before mgcv 1.9-6 only the exact Poisson case is safe for GP-1.
  dispersions <- if (name == "gpoisson" && packageVersion("mgcv") < "1.9.6") {
    list(1)
  } else {
    list(NULL, spec$theta)
  }
  for (theta in dispersions) {
    dispersion <- if (is.null(theta)) "estimated" else "fixed"
    label <- paste(name, "GAM NCV", dispersion, "dispersion")

    # Give each fit a fresh family so neither can inherit the other's theta.
    fit_ncv <- function(neighbours) {
      gam(
        y ~ s(x, k = 5) + offset(mean_offset),
        data = dat,
        weights = case_weight,
        family = spec$family(theta),
        method = "NCV",
        nei = neighbours
      )
    }
    implicit <- fit_ncv(NULL)
    explicit <- fit_ncv(singletons)
    check_extended_fit(implicit, dat, "NCV", theta, paste(label, "default"))
    check_extended_fit(explicit, dat, "NCV", theta, paste(label, "explicit"))
    expect_true(!implicit$family$qapprox, info = label)

    # The gpoisson fitting-methods test has a dedicated, stable QNCV sample.
    if (name != "gpoisson") {
      quadratic <- gam(
        y ~ s(x, k = 5) + offset(mean_offset),
        data = dat, weights = case_weight,
        family = spec$family(theta), method = "QNCV"
      )
      qlabel <- paste(name, "GAM QNCV", dispersion, "dispersion")
      check_extended_fit(quadratic, dat, "QNCV", theta, qlabel)
      expect_true(quadratic$family$qapprox, info = qlabel)
    }

    # Both fits should select the same penalised smooth and dispersion.
    expect_numeric_equal(
      coef(explicit), coef(implicit),
      tolerance = 1e-6,
      info = paste(label, "coefficients")
    )
    expect_numeric_equal(
      explicit$sp, implicit$sp,
      tolerance = 1e-6,
      info = paste(label, "smoothing parameter")
    )
    expect_numeric_equal(
      explicit$family$getTheta(TRUE), implicit$family$getTheta(TRUE),
      tolerance = 1e-6,
      info = paste(label, "theta")
    )
  }
}
