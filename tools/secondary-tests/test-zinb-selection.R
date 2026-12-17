directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-zinb.R"), local = TRUE)

for (name in names(zinb_families)) {
  family <- zinb_families[[name]]()
  dat <- zinb_data(family)

  # Fit the primary mean smooth with three REML optimisers. Compare the
  # criterion and fitted parameters with the Newton solution.
  optimizers <- list(
    newton = c("outer", "newton"), bfgs = c("outer", "bfgs"), efs = "efs"
  )
  for (optimizer in names(optimizers)) {
    label <- paste(name, "REML", optimizer)
    fit <- gam(
      zinb_model, data = dat, family = family, method = "REML",
      optimizer = optimizers[[optimizer]], control = gam.control(efs.tol = 1e-6)
    )
    expect_identical(fit$outer.info$conv, "full convergence", info = label)
    expect_true(all(is.finite(fit$Vp)), info = label)
    if (optimizer == "newton") {
      newton <- fit
    } else {
      expect_scaled_equal(fit$gcv.ubre, newton$gcv.ubre, 1e-4, info = label)
      expect_scaled_equal(fitted(fit), fitted(newton), 0.02, info = label)
    }
  }

  # Fixing the penalty at the REML estimate should recover the same fit
  # without a second smoothing parameter search.
  fixed <- gam(
    zinb_model, data = dat, family = family,
    start = coef(newton), sp = newton$sp
  )
  expect_scaled_equal(fitted(fixed), fitted(newton), 1e-4, info = name)

  # Let leave-one-out cross-validation choose smoothness under the exact
  # and quadratic scoring rules. The two optima may legitimately differ.
  for (method in c("NCV", "QNCV")) {
    label <- paste(name, method)
    fit <- gam(zinb_model, data = dat, family = family, method = method)
    expect_identical(fit$method, method, info = label)
    expect_identical(fit$outer.info$conv, "full convergence", info = label)
    expect_true(is.finite(fit$gcv.ubre), info = label)
  }

  # Linear terms keep the design fixed under row replication. Each integer
  # weight represents that many copies, including zero copies for exclusions.
  linear <- list(
    y ~ x + offset(mean_offset),
    ~ x + offset(probability_offset),
    ~ z + offset(size_offset)
  )
  dat$w <- sample(0:3, nrow(dat), replace = TRUE)
  weighted <- gam(linear, data = dat, weights = w, family = family)
  repeated <- dat[rep(seq_len(nrow(dat)), dat$w), ]
  replicated <- gam(linear, data = repeated, family = family)
  expect_scaled_equal(coef(weighted), coef(replicated), 1e-4, info = name)

  # Duplicating the count covariate makes its coefficients non-identifiable
  # but leaves all three fitted parameters unchanged.
  dat$x_copy <- dat$x
  redundant <- linear
  redundant[[1]] <- y ~ x + x_copy + offset(mean_offset)
  rank_deficient <- gam(redundant, data = dat, weights = w, family = family)
  expect_scaled_equal(
    fitted(weighted), fitted(rank_deficient), 1e-4, info = name
  )
}
