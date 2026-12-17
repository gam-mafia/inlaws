source("helpers.R", local = TRUE)
source("helpers-pigls-models.R", local = TRUE)
sat <- getFromNamespace(".pig_saturated", "inlaws")

# Recover the variation in both parameters with one REML fit.
reml <- gam(form, data = d, family = pigls(), method = "REML")
check(reml, "REML")
expect_true(cor(log(fitted(reml)[, 1]), log(mu)) > 0.9)
expect_true(cor(log(fitted(reml)[, 2]), log(theta)) > 0.75)

# Covariance-based prediction checks on new data, with both offsets.
nd <- d[1:12, c("x", "z", "a", "b")]
X <- predict(reml, nd, type = "lpmatrix")
response <- predict(reml, nd, type = "response", se.fit = TRUE)
link <- predict(reml, nd, type = "link", se.fit = TRUE)
for (j in 1:2) {
  jj <- attr(X, "lpi")[[j]]
  xx <- X[, jj, drop = FALSE]
  se <- sqrt(rowSums((xx %*% reml$Vp[jj, jj, drop = FALSE]) * xx))
  expect_scaled_equal(
    link$se.fit[, j],
    se,
    tolerance = 1e-5,
    info = paste("index", j)
  )
  expect_scaled_equal(
    response$se.fit[, j],
    se * response$fit[, j],
    tolerance = 1e-5,
    info = paste("index", j)
  )
}
expect_scaled_equal(
  residuals(reml, "response"),
  d$y - fitted(reml)[, 1],
  tolerance = 1e-5
)
expect_scaled_equal(
  residuals(reml, "pearson"),
  (d$y - fitted(reml)[, 1]) /
    sqrt(fitted(reml)[, 1] + fitted(reml)[, 2] * fitted(reml)[, 1]^2),
  tolerance = 1e-5
)

# Null deviance retains each fitted theta and mean offset.
t <- log(fitted(reml)[, 2])
satll <- sum(sat(d$y, t, derivatives = FALSE)[, 1])
opt <- optimize(
  function(a) -sum(pmf(d$y, exp(a + d$a), t)),
  c(-5, 5),
  tol = 1e-9
)
expect_scaled_equal(
  reml$null.deviance,
  2 * (satll + opt$objective),
  tolerance = 1e-5
)

# Supplied starts and model serialization retain parameters and predictions.
restarted <- gam(
  form,
  data = d,
  family = pigls(),
  method = "REML",
  start = coef(reml),
  sp = reml$sp
)
expect_scaled_equal(fitted(restarted), fitted(reml), tolerance = 1e-4)
restored <- unserialize(serialize(reml, NULL))
expect_scaled_equal(
  predict(restored, nd, type = "response"),
  response$fit,
  tolerance = 1e-5
)

# Constant dispersion remains an estimated coefficient, not a fixed argument.
constant <- gam(list(y ~ x, ~1), data = d, family = pigls(), method = "REML")
expect_true(diff(range(fitted(constant)[, 2])) == 0)

# Without a mean intercept, null deviance retains only the mean offset.
no_intercept <- gam(
  list(y ~ 0 + x + offset(a), ~ z + offset(b)),
  data = d,
  family = pigls(),
  method = "REML"
)
expect_scaled_equal(
  no_intercept$null.deviance,
  sum(no_intercept$family$dev.resids(
    d$y,
    cbind(exp(d$a), fitted(no_intercept)[, 2]),
    rep(1, n)
  )),
  tolerance = 1e-5
)

# Repeated covariates with distinct coefficient blocks are supported.
same_covariate <- gam(
  list(y ~ x, ~x),
  data = d,
  family = pigls(),
  method = "REML"
)
expect_true(all(is.finite(coef(same_covariate))))
Xs <- predict(same_covariate, type = "lpmatrix")
expect_scaled_equal(
  same_covariate$family$ll(
    d$y,
    Xs,
    coef(same_covariate),
    rep(1, n),
    same_covariate$family,
    deriv = 1
  )$lb,
  rep(0, 4),
  tolerance = 1e-4
)

# Missing observations and subsetting use the ordinary gam mechanisms.
pform <- list(y ~ x + offset(a), ~ z + offset(b))
d$x[1] <- NA
missing <- gam(
  pform,
  data = d,
  family = pigls(),
  method = "REML",
  na.action = na.exclude
)
expect_true(nobs(missing) == n - 1L)
expect_length(residuals(missing), n)
expect_true(is.na(residuals(missing)[1]))
subset <- gam(
  pform,
  data = d,
  family = pigls(),
  method = "REML",
  subset = seq_len(n) > 3
)
expect_true(nobs(subset) == n - 3L)

# Reject inconsistent links, invalid counts and unsupported fitting routes.
for (link in list("log", list("log", "identity"), list(NA_character_, "log"))) {
  expect_error(pigls(link), "two.*log")
}
for (y in list(c(-1, 1), c(0.5, 1), c(Inf, 1), c(0, 0))) {
  expect_error(
    gam(list(y ~ 1, ~1), data = data.frame(y = y), family = pigls()),
    "integer|all-zero"
  )
}
for (w in list(c(-1, 1), c(Inf, 1), c(0, 0))) {
  expect_error(
    gam(
      list(y ~ 1, ~1),
      data = data.frame(y = c(1, 2)),
      weights = w,
      family = pigls()
    ),
    "weights"
  )
}
expect_error(gam(y ~ z, data = d, family = pigls()), "two formulae")
expect_error(
  gam(list(y ~ 1, ~1, 1 + 2 ~ z - 1), data = d, family = pigls()),
  "shared"
)
expect_error(
  bam(form, data = d, family = pigls()),
  "general families|requires gam"
)
