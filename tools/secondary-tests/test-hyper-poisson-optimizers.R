source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

dat <- hp_data(260L)
model <- list(
  y ~ s(x, k = 5) + offset(mean_offset),
  ~ s(z, k = 4) + offset(dispersion_offset)
)

# Compare smoothness selection on a common REML objective -----------------

# Newton uses the second derivatives of the REML criterion. BFGS and EFS
# follow different update rules, so compare the criterion and fitted values
# at convergence rather than requiring identical iteration histories.
fit_reml <- function(optimizer) {
  gam(
    model,
    data = dat,
    family = hyper_poissonls(),
    method = "REML",
    optimizer = optimizer,
    control = gam.control(efs.tol = 1e-7)
  )
}

newton_fit <- fit_reml(c("outer", "newton"))
bfgs_fit <- fit_reml(c("outer", "bfgs"))
efs_fit <- fit_reml("efs")

fits <- list(Newton = newton_fit, BFGS = bfgs_fit, EFS = efs_fit)
for (optimizer in names(fits)) {
  fit <- fits[[optimizer]]
  expect_identical(fit$outer.info$conv, "full convergence", info = optimizer)
  expect_true(all(is.finite(fit$Vp)), info = optimizer)
  expect_true(all(fit$sp > 0), info = optimizer)
}
for (optimizer in c("BFGS", "EFS")) {
  fit <- fits[[optimizer]]
  expect_numeric_equal(
    fit$gcv.ubre, newton_fit$gcv.ubre,
    tolerance = 1e-5,
    info = paste(optimizer, "and Newton minimise the same REML criterion")
  )
  expect_numeric_equal(
    fitted(fit), fitted(newton_fit),
    tolerance = 0.02,
    info = paste(optimizer, "and Newton give similar means and dispersions")
  )
}

# With both penalties fixed at the Newton solution, EFS should reproduce
# the fitted values without selecting either smoothing parameter again.
setup <- gam(
  model,
  data = dat,
  family = hyper_poissonls(),
  method = "REML",
  fit = FALSE
)
fixed_fit <- gam(
  G = setup,
  sp = newton_fit$sp,
  optimizer = "efs",
  method = "REML"
)
expect_numeric_equal(fitted(fixed_fit), fitted(newton_fit), tolerance = 1e-4)

# Exercise gratia's distribution callbacks on the same fit ----------------

# Older releases of gratia lack the native family diagnostics interface.
# Keep the optimiser checks above independent of this optional integration.
if (requireNamespace("gratia", quietly = TRUE)) {
  namespace <- asNamespace("gratia")
  uses_factory <- function(name) {
    object <- get(name, envir = namespace)
    is.function(object) &&
      any(grepl("gratia_diagnostics", deparse(body(object)), fixed = TRUE))
  }
  objects <- ls(namespace, all.names = TRUE)
  if (any(vapply(objects, uses_factory, logical(1)))) {
    pit <- gratia::quantile_residuals(newton_fit, type = "pit", seed = 11)
    quantiles <- gratia::quantile_residuals(
      newton_fit, type = "quantile", seed = 11
    )
    expect_length(pit, nrow(dat))
    expect_true(all(pit >= 0 & pit <= 1))
    expect_true(all(is.finite(quantiles)))

    # Three replicates exercise the simulation path without relying on the
    # appearance of a particular simulated envelope.
    qq <- gratia::qq_plot(
      newton_fit,
      method = "simulate",
      type = "deviance",
      n_simulate = 3,
      seed = 11
    )
    worm <- gratia::worm_plot(
      newton_fit,
      method = "simulate",
      type = "pearson",
      n_simulate = 3,
      seed = 11
    )
    appraisal <- gratia::appraise(
      newton_fit,
      method = "simulate",
      n_simulate = 3,
      seed = 11
    )
    expect_inherits(qq, "ggplot")
    expect_inherits(worm, "ggplot")
    expect_inherits(appraisal, "patchwork")
  }
}
