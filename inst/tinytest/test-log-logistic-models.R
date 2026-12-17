source("helpers.R", local = TRUE)
source("helpers-log-logistic-models.R", local = TRUE)

# Integer replication, zero-row omission and non-integer likelihood weights.
d$w <- rep(c(0, 1, 2, 3), length.out = n)
weighted <- gam(
  y ~ x + offset(o),
  data = d,
  weights = w,
  family = log_logistic(),
  method = "REML"
)
replicated <- gam(
  y ~ x + offset(o),
  data = d[rep(seq_len(n), d$w), ],
  family = log_logistic(),
  method = "REML"
)
positive_weights <- gam(
  y ~ x + offset(o),
  data = d[d$w > 0, ],
  weights = w,
  family = log_logistic(),
  method = "REML"
)
expect_numeric_equal(coef(weighted), coef(replicated), tolerance = 1e-4)
expect_numeric_equal(coef(weighted), coef(positive_weights), tolerance = 1e-4)
d$w <- rep(c(0, 0.5, 1, 1.5), length.out = n)

# Fractional weights scale log densities directly in the smooth model.
fractional <- gam(
  form,
  data = d,
  weights = w,
  family = log_logistic(),
  method = "REML"
)
check(fractional, "REML")

# Unpenalized ML with fixed scale has the same coefficients as direct MLE.
fixed_scale <- gam(
  y ~ x + offset(o),
  data = d,
  family = log_logistic(0.25),
  method = "ML"
)
opt <- optim(
  coef(fixed_scale),
  function(b) -sum(loglik(d$y, exp(b[1] + b[2] * d$x + d$o), 0.25)),
  method = "BFGS"
)
expect_numeric_equal(coef(fixed_scale), opt$par, tolerance = 1e-5)

# Infinite response variance still supports likelihood fitting.
infinite_variance <- gam(
  form,
  data = d,
  family = log_logistic(0.7),
  method = "REML"
)
expect_true(all(is.na(residuals(infinite_variance, type = "pearson"))))
expect_true(all(is.finite(residuals(infinite_variance))))
for (x in list(NA_real_, Inf, c(0.1, 0.2), "a", -1, 1)) {
  expect_error(log_logistic(x))
}
expect_error(log_logistic(link = "identity"))
expect_error(log_logisticls(list("log", "log")))
for (y in list(c(0, 1), c(-1, 1), c(Inf, 1), matrix(1, 2, 2))) {
  expect_error(gam(y ~ 1, family = log_logistic()))
}
expect_error(gam(
  form,
  data = d,
  family = log_logistic(),
  method = "REML",
  scale = 2
))
