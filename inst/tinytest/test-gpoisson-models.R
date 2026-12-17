source("helpers-gpoisson.R", local = TRUE)

source("helpers-gpoisson-models.R", local = TRUE)

check_gp_fit("REML")

# Low-count unpenalized REML also exercises negative observed curvature.
low <- gam(
  y ~ x + offset(log(exposure)),
  data = dat,
  family = gpoisson(),
  method = "REML"
)
expect_true(low$converged)

# An independent unpenalized likelihood optimizer tests dispersion estimation.
# Higher counts avoid mgcv's zero-column ML SVD bug (see gpoisson documentation).
simulation <- high_counts()
dat <- simulation$data
X <- simulation$X
off <- simulation$offset
objective <- function(par) {
  -sum(ll(dat$y, exp(drop(X %*% par[1:2]) + off), par[3]))
}
fit <- gam(
  y ~ x + offset(log(exposure)),
  data = dat,
  family = gpoisson(),
  method = "ML"
)
opt <- optim(
  c(coef(fit), fit$family$getTheta()),
  objective,
  method = "BFGS",
  control = list(reltol = 1e-12)
)
expect_gp_equal(c(coef(fit), fit$family$getTheta()), opt$par, 1e-4)
expect_gp_equal(-as.numeric(logLik(fit)), opt$value, 1e-8)
# At fixed dispersion two, only the two mean coefficients are estimated.
fixed <- gam(
  y ~ x + offset(log(exposure)),
  data = dat,
  family = gpoisson(2),
  method = "ML"
)
optf <- optim(coef(fixed), function(b) objective(c(b, 0)), method = "BFGS")
expect_gp_equal(coef(fixed), optf$par, 1e-5)

# Invalid counts and a non-unit scale must fail before fitting.
for (bad in list(c(-1, 2), c(0.5, 1), c(Inf, 1))) {
  expect_error(
    gam(
      y ~ 1,
      data = data.frame(y = bad),
      family = gpoisson(),
      method = "REML"
    ),
    "integer responses",
    fixed = TRUE,
    info = paste("bad", paste(bad, collapse = ","))
  )
}
expect_error(
  gam(
    y ~ 1,
    data = data.frame(y = c(0, 0)),
    family = gpoisson(),
    method = "REML"
  ),
  "positive count",
  fixed = TRUE
)
expect_error(
  gam(y ~ x, data = dat, family = gpoisson(), method = "REML", scale = 2),
  "scale is fixed",
  fixed = TRUE
)

# Estimated dispersion can approach the Poisson boundary without switching.
set.seed(44)
pd <- data.frame(y = rpois(500, 4))
edge <- gam(y ~ 1, data = pd, family = gpoisson(), method = "REML")
expect_true(edge$converged)
expect_true(is.finite(edge$family$getTheta()))
expect_true(edge$family$getTheta(TRUE) >= 1)
