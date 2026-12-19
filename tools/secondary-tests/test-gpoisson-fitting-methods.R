source(
  system.file(
    "tinytest",
    "helpers-gpoisson.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

source(
  system.file(
    "tinytest",
    "helpers-gpoisson-models.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Repeat the Poisson boundary and free dispersion fits with ML.
check_gp_fit("ML")

simulation <- high_counts()
dat <- simulation$data
X <- simulation$X
# With integer weights, expanding the sample should reproduce the
# likelihood fit. Check fractional weights by direct optimisation.
dat$w <- rep(0:3, length.out = nrow(dat))
# Keep zero-weight rows in both references. The ML fitter must receive
# only positive-weight rows because of the native mgcv penalty calculation.
weighted <- gam(
  y ~ x,
  data = dat[dat$w > 0, ],
  weights = w,
  family = gpoisson(),
  method = "ML"
)
replicated <- gam(
  y ~ x,
  data = dat[rep(seq_len(nrow(dat)), dat$w), ],
  family = gpoisson(),
  method = "ML"
)
expect_gp_equal(coef(weighted), coef(replicated), 1e-5)
expect_gp_equal(
  weighted$family$getTheta(TRUE),
  replicated$family$getTheta(TRUE),
  1e-5
)
dat$w <- dat$w / 2
fractional <- gam(
  y ~ x,
  data = dat[dat$w > 0, ],
  weights = w,
  family = gpoisson(),
  method = "ML"
)
fw <- function(par) -sum(dat$w * ll(dat$y, exp(drop(X %*% par[1:2])), par[3]))
optw <- optim(
  c(coef(fractional), fractional$family$getTheta()),
  fw,
  method = "BFGS"
)
expect_gp_equal(
  c(coef(fractional), fractional$family$getTheta()),
  optw$par,
  1e-4
)

# Fit a linear term and then only an intercept using one template.
# The first fit and the template must retain their dispersions.
template <- gpoisson(-3)
linear <- gam(y ~ x, data = dat, family = template, method = "REML")
saved <- linear$family$getTheta()
intercept <- gam(y ~ 1, data = dat, family = template, method = "REML")
expect_gp_equal(template$getTheta(TRUE), 3)
expect_gp_equal(linear$family$getTheta(), saved)
expect_gp_equal(linear$family$getTheta(TRUE), 1 + exp(saved))
expect_true(all(is.finite(linear$family$rd(fitted(linear)))))
expect_true(all(is.finite(linear$family$qf(0.5, fitted(linear)))))

# Without an intercept the null prediction is the exposure.
nointercept <- gam(
  y ~ x - 1 + offset(log(exposure)),
  data = dat,
  family = gpoisson(2),
  method = "REML"
)
expect_gp_equal(
  nointercept$null.deviance,
  sum(nointercept$family$dev.resids(dat$y, dat$exposure, rep(1, nrow(dat))))
)

# The ordinary bam IRLS step needs positive information at zero counts.
# The discrete fitter must report likelihood and deviance at its final phi.
set.seed(88)
dat <- data.frame(x = runif(100))
dat$y <- gpoisson(4)$rd(exp(1 + sin(6 * dat$x)))
expect_true(sum(dat$y == 0) > 20)
count_control <- gam.control(maxit = 80)
template <- gpoisson()
for (fam in list(gpoisson(4), template)) {
  initial <- fam$getTheta(TRUE)
  for (discrete in c(FALSE, TRUE)) {
    case <- paste("initial dispersion", initial, "discrete", discrete)
    b <- bam(
      y ~ s(x, k = 5),
      data = dat,
      family = fam,
      discrete = discrete,
      method = "fREML",
      scale = 1,
      control = count_control
    )
    th <- b$family$getTheta()
    intercept_score <- sum(
      b$family$Dd(dat$y, fitted(b), th, 1)$Dmu * fitted(b)
    ) /
      2
    expect_true(b$converged, info = case)
    expect_true(b$iter < count_control$maxit, info = case)
    expect_true(abs(intercept_score) < 0.002, info = case)
    expect_identical(fam$getTheta(TRUE), initial, info = case)
    expect_gp_equal(
      as.numeric(logLik(b)),
      sum(ll(dat$y, fitted(b), th)),
      info = case
    )
    expect_gp_equal(deviance(b), sum(residuals(b)^2), info = case)
  }
}

# Cloning must preserve mgcv's selector flags for both NCV objectives.
# Exercise free dispersion once mgcv handles negative curvature in LOO.
if (packageVersion("mgcv") < "1.9.6") template <- gpoisson(1)
initial <- template$getTheta(TRUE)
set.seed(1)
dat <- data.frame(x = runif(125))
dat$y <- gpoisson(1.5)$rd(exp(1.6 + sin(6 * dat$x)))
for (method in c("NCV", "QNCV")) {
  b <- gam(y ~ s(x, k = 5), data = dat, family = template, method = method)
  expect_identical(b$method, method, info = method)
  expect_true(b$outer.info$conv == "full convergence", info = method)
  expect_true(b$family$qapprox == (method == "QNCV"), info = method)
  expect_identical(template$getTheta(TRUE), initial, info = method)
}
