directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-gen-gammalss.R"), local = TRUE)
source("helpers-gamma-selection.R", local = TRUE)

# Let mean, scale and transformed shape vary smoothly with the same x.
# Three distinct coefficient blocks and penalties must survive censoring.
dat <- cgen_gamma_data()
family <- cgen_gammalss(observe = censoring_process(1, 2))
smooth <- gam(
  list(y ~ s(x, k = 5), ~ s(x, k = 4), ~ s(x, k = 4)),
  data = dat, family = family, method = "REML"
)
expect_true(all(is.finite(coef(smooth))))
expect_length(smooth$sp, 3L)

# Check row alignment after na.exclude and explicit subsetting. The
# censoring bounds in the fitted family must follow the retained rows.
check_gamma_missing(cgen_gamma_formula, dat, family)
dat$x[1] <- NA
subset_fit <- gam(
  list(y ~ x, ~ 1, ~ 1), data = dat, subset = 2:150,
  family = family, method = "REML"
)
expect_equal(nobs(subset_fit), 149L)
expect_numeric_equal(attr(subset_fit$y, "censor"), dat$y[2:150, 2], 1e-10)
