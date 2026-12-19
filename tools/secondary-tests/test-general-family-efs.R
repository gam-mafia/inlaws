directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-nbls.R"), local = TRUE)
source(file.path(directory, "helpers-zinb.R"), local = TRUE)

# An id used in two separate formulas still gives two free smoothing
# parameters in mgcv. Sharing it within the mean formula links the penalties.
separate <- list(y ~ s(x, k = 5, id = 1), ~ s(z, k = 5, id = 1))
linked <- list(y ~ s(x, k = 5, id = 1) + s(z, k = 5, id = 1), ~ 1)
for (family in list(nbls(), zinb(), zanb())) {
  label <- family$family
  dat <- if (family$nlp == 2L) d else zinb_data(family)
  extra <- if (family$nlp == 3L) list(~ 1)
  G <- gam(c(separate, extra), data = dat, family = family, fit = FALSE)
  tied <- gam(c(linked, extra), data = dat, family = family, fit = FALSE)
  free <- gam(G = G, method = "REML", optimizer = "efs")
  expect_length(free$sp, 2L, info = label)
  expect_true(all(is.finite(free$sp) & free$sp > 0), info = label)
  expect_identical(free$outer.info$conv, "full convergence", info = label)

  # Apply sp to the setup to avoid the mgcv 1.9-3 list-formula setup bug.
  # With no smoothing parameter left to estimate, even a linked model
  # should give the same fitted coefficients under both optimizer requests.
  for (setup in list(G, tied)) {
    fixed <- rep(2, length(setup$sp))
    efs <- gam(G = setup, method = "REML", optimizer = "efs", sp = fixed)
    newton <- gam(G = setup, method = "REML", sp = fixed)
    expect_length(efs$sp, 0L, info = label)
    expect_numeric_equal(efs$full.sp, c(2, 2), 1e-10, info = label)
    expect_scaled_equal(coef(efs), coef(newton), 1e-7, info = label)
    expect_scaled_equal(efs$gcv.ubre, newton$gcv.ubre, 1e-7, info = label)
  }

  # The restrictions on EFS must leave outer Newton available.
  mixed <- gam(G = G, method = "REML", sp = c(-1, 1))
  shared <- gam(G = tied, method = "REML")
  expect_length(mixed$sp, 1L, info = label)
  expect_numeric_equal(mixed$full.sp[2L], 1, 1e-10, info = label)
  expect_length(shared$sp, 1L, info = label)
  expect_numeric_equal(shared$full.sp, rep(shared$sp, 2L), 1e-10, info = label)
}

# With neighbourhoods mgcv switches to BFGS before preinitialization.
# The optimizer label can retain the original request, so compare fits.
# In mgcv 1.9-3 and 1.9-4, BFGS indexes the NCV covariance by the number
# of penalties even when there are fewer free smoothing parameters.
tied <- gam(linked, data = d, family = nbls(), fit = FALSE)
methods <- if (packageVersion("mgcv") >= "1.9.5") c("REML", "NCV", "QNCV") else "REML"
for (method in methods) {
  fit <- function(opt) {
    gam(G = tied, method = method, optimizer = opt, nei = list(jackknife = FALSE))
  }
  redirected <- fit("efs")
  bfgs <- fit(c("outer", "bfgs"))
  expect_identical(redirected$method, method)
  expect_true(is.finite(redirected$NCV))
  expect_scaled_equal(redirected$gcv.ubre, bfgs$gcv.ubre, 1e-8, info = method)
  expect_scaled_equal(coef(redirected), coef(bfgs), 1e-8, info = method)
}

# scasm() uses a separate smoothing update that handles linked penalties.
if ("scasm" %in% getNamespaceExports("mgcv")) {
  constrained <- mgcv::scasm(linked, data = d, family = nbls())
  expect_length(constrained$sp, 1L)
  expect_true(is.finite(constrained$sp) && constrained$sp > 0)
  expect_numeric_equal(constrained$full.sp, rep(constrained$sp, 2L), 1e-10)
  expect_equal(constrained$scale, 1)
  expect_false(constrained$scale.estimated)
}
