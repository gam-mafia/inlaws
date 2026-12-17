source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)
source(
  system.file(
    "tinytest",
    "helpers-cgammals.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Select two smoothing parameters using singletons, then blocks of four.
# Reversing the prediction order checks alignment of censoring bounds.
loo <- gam(forms, data = dat, family = cgammals(), method = "NCV")
check_fit(loo, "NCV")
grouped <- gam(
  forms,
  data = dat,
  family = cgammals(),
  method = "NCV",
  nei = nei
)
check_fit(grouped, "NCV")

# Frequency weights are likelihood weights, including zero-weight rows.
dat$w <- rep(c(0, 1, 2), length.out = n)
weighted <- gam(
  list(y ~ x, ~z),
  data = dat,
  weights = w,
  family = cgammals(),
  method = "REML"
)
repdat <- dat[rep(seq_len(n), dat$w), ]
replicated <- gam(
  list(y ~ x, ~z),
  data = repdat,
  family = cgammals(),
  method = "REML"
)
expect_numeric_equal(coef(weighted), coef(replicated), tolerance = 1e-5)
expect_numeric_equal(
  as.numeric(logLik(weighted)),
  as.numeric(logLik(replicated)),
  tolerance = 1e-5
)

# Independently maximize the censored likelihood with both parameters varying.
objective <- function(b) {
  -sum(loglik(yc, cbind(b[1] + b[2] * dat$x, b[3] + b[4] * dat$z), dat$w))
}
opt <- optim(
  as.numeric(coef(weighted)) + 0.01,
  objective,
  method = "BFGS",
  control = list(reltol = 1e-12)
)
expect_numeric_equal(coef(weighted), opt$par, tolerance = 1e-4)
expect_numeric_equal(as.numeric(logLik(weighted)), -opt$value, tolerance = 1e-6)
