source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

dat <- hp_data(260L)

# Integer weights count copies of each observation ------------------------

# A zero weight removes that row's likelihood contribution. Use linear
# terms in both predictors so replication cannot change a smooth basis.
dat$copies <- rep(c(0, 1, 2), length.out = nrow(dat))
model <- list(y ~ x + offset(mean_offset), ~ z + offset(dispersion_offset))
weighted_fit <- gam(
  model,
  data = dat,
  weights = copies,
  family = hyper_poissonls(),
  method = "REML"
)

# Fitting the expanded data gives an independent check of frequency weights.
rows <- rep(seq_len(nrow(dat)), dat$copies)
replicated_fit <- gam(
  model,
  data = dat[rows, ],
  family = hyper_poissonls(),
  method = "REML"
)
expect_numeric_equal(
  coef(weighted_fit), coef(replicated_fit),
  tolerance = 2e-5,
  info = "Frequency weights reproduce explicit row replication"
)

# Subsetting and missing values must preserve both offsets ----------------

# Two missing values fall outside the subset and one inside it. Compare
# gam's model frame with explicitly filtering the original observations.
dat$x[c(2, 5, 15)] <- NA
dat$index <- seq_len(nrow(dat))
subset_fit <- gam(
  model,
  data = dat,
  subset = index > 10,
  family = hyper_poissonls(),
  method = "REML"
)
keep <- dat$index > 10 & complete.cases(dat)
complete_case_fit <- gam(
  model,
  data = dat[keep, ],
  family = hyper_poissonls(),
  method = "REML"
)
expect_numeric_equal(
  coef(subset_fit), coef(complete_case_fit),
  tolerance = 1e-5,
  info = "Subsetting followed by omission matches explicit filtering"
)
