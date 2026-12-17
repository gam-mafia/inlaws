directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-gen-gammalss.R"), local = TRUE)
source("helpers-gamma-selection.R", local = TRUE)

# Select separate penalties for log mean and log scale. Log transformed
# shape is linear in x. Check both optimisers and NCV and QNCV selection
# with single observations and groups of three.
dat <- gen_gamma_data()
family <- gen_gammalss()
check_gamma_optimisers(gen_gamma_formula, dat, family)
check_gamma_selection(gen_gamma_formula, dat, family, group_size = 3L)
check_gamma_missing(gen_gamma_formula, dat, family)

# A third smooth lets r vary nonlinearly and adds a third penalty.
smooth <- gam(
  list(y ~ s(x, k = 5), ~ s(z, k = 4), ~ s(x, k = 4)),
  data = dat, family = family, method = "REML"
)
expect_identical(smooth$method, "REML")
expect_true(all(is.finite(coef(smooth))))
expect_length(smooth$sp, 3L)

# With both sigma and r constant, Prentice's shape Q is constant too.
# Verify that both optimisers recover the same coefficients when only
# the mean is smooth and one observation is omitted.
dat$x[1] <- NA
constant <- list(y ~ s(x, k = 5), ~ 1, ~ 1)
newton <- gam(constant, data = dat, family = family, method = "REML")
bfgs <- gam(
  constant, data = dat, family = family, method = "REML",
  optimizer = c("outer", "bfgs")
)
expect_length(newton$sp, 1L)
expect_numeric_equal(coef(newton), coef(bfgs), tolerance = 0.001)
