source("helpers.R", local = TRUE)
source("helpers-pig-models.R", local = TRUE)

# Estimate the common dispersion alongside the smooth. The weekly suite
# varies the fitting method and compares ordinary and discrete BAM.
reml <- gam(form, data = d, family = pig(), method = "REML")
check(reml, "REML")

# Reusing a template does not change previously fitted dispersions.
template <- pig(-0.4)
smooth_fit <- gam(form, data = d, family = template, method = "REML")
theta <- smooth_fit$family$getTheta()
predictions <- fitted(smooth_fit)
intercept_fit <- gam(y ~ 1, data = d, family = template, method = "ML")
expect_max_error(smooth_fit$family$getTheta(), theta, tolerance = 1e-5)
expect_max_error(fitted(smooth_fit), predictions, tolerance = 1e-5)
expect_max_error(template$getTheta(TRUE), 0.4, tolerance = 1e-5)

# Intercept-only fit agrees with independent direct likelihood optimization.
mle <- optim(
  c(coef(intercept_fit), intercept_fit$family$getTheta()) + 0.05,
  function(z) {
    -sum(pmf(d$y, exp(z[1]), z[2]))
  },
  method = "BFGS",
  control = list(reltol = 1e-11)
)
expect_max_error(
  c(coef(intercept_fit), intercept_fit$family$getTheta()),
  mle$par,
  tolerance = 2e-4
)

# Likelihood weighting equals replication, including offsets and zero weights.
d$w <- rep(0:3, length.out = n)
weighted <- gam(
  y ~ x + offset(o),
  data = d,
  weights = w,
  family = pig(),
  method = "REML"
)
replicated <- gam(
  y ~ x + offset(o),
  data = d[rep(seq_len(n), d$w), ],
  family = pig(),
  method = "REML"
)
positive_weights <- gam(
  y ~ x + offset(o),
  data = d[d$w > 0, ],
  weights = w,
  family = pig(),
  method = "REML"
)
expect_max_error(coef(weighted), coef(replicated), tolerance = 1e-5)
expect_max_error(coef(weighted), coef(positive_weights), tolerance = 1e-5)
expect_max_error(
  weighted$family$getTheta(),
  replicated$family$getTheta(),
  tolerance = 1e-5
)
expect_max_error(
  weighted$family$getTheta(),
  positive_weights$family$getTheta(),
  tolerance = 1e-5
)
expect_max_error(
  residuals(weighted, "response"),
  d$y - fitted(weighted),
  tolerance = 1e-5
)
expect_max_error(
  residuals(weighted, "pearson"),
  sqrt(d$w) *
    (d$y - fitted(weighted)) /
    sqrt(weighted$family$variance(fitted(weighted))),
  tolerance = 1e-5
)

# Null deviance retains offset and the fitted global dispersion.
opt <- optimize(
  function(z) sum(reml$family$dev.resids(d$y, exp(z + d$o), rep(1, n))),
  c(-10, 10),
  tol = 1e-9
)
expect_max_error(reml$null.deviance, opt$objective, tolerance = 1e-5)
response <- predict(reml, newdata = d[1:12, ], type = "response", se.fit = TRUE)
link <- predict(reml, newdata = d[1:12, ], type = "link", se.fit = TRUE)
expect_max_error(response$se.fit, response$fit * link$se.fit, tolerance = 1e-5)
for (x in list(NA_real_, Inf, c(1, 2), "a")) {
  expect_error(pig(x), "theta")
}
expect_error(pig(link = "identity"), "log link")
for (yy in list(c(-1, 1), c(0.5, 1), c(Inf, 1), c(0, 0))) {
  expect_error(
    gam(y ~ 1, data = data.frame(y = yy), family = pig()),
    "responses|positive count"
  )
}
for (w in list(c(-1, 1), c(Inf, 1), c(0, 0))) {
  expect_error(
    gam(y ~ 1, data = data.frame(y = c(1, 2)), weights = w, family = pig()),
    "weights|positive count"
  )
}
expect_error(
  gam(form, data = d, family = pig(), method = "REML", scale = 2),
  "scale is fixed"
)
