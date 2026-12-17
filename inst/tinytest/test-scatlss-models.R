source("helpers.R", local = TRUE)
source("helpers-scatlss-models.R", local = TRUE)

# Compare the default REML fit with a model that smooths all three predictors.
reml <- gam(form, data = d, family = f, method = "REML")
check(reml, "REML")
smooth <- gam(
  list(y ~ s(x, k = 5), ~ s(z, k = 4), ~ s(x, k = 4)),
  data = d,
  family = f,
  method = "REML"
)
check(smooth, "REML")

# With unpenalised predictors, replicate rows to check likelihood weights.
d$w <- rep(c(0, 1, 2), length.out = n)
forms <- list(y ~ x + offset(a), ~ z + offset(b), ~ 1 + offset(c))
weighted <- gam(forms, data = d, weights = w, family = f, method = "REML")
replicated <- gam(
  forms,
  data = d[rep(seq_len(n), d$w), ],
  family = f,
  method = "REML"
)
expect_numeric_equal(coef(weighted), coef(replicated), tolerance = 1e-5)
expect_numeric_equal(logLik(weighted), logLik(replicated), tolerance = 1e-5)
objective <- function(beta) {
  mu <- beta[1] + beta[2] * d$x + d$a
  sig <- exp(beta[3] + beta[4] * d$z + d$b)
  df <- 3 + exp(beta[5] + d$c)
  -sum(d$w * (dt((d$y - mu) / sig, df, log = TRUE) - log(sig)))
}
opt <- optim(
  coef(weighted) + 0.01,
  objective,
  method = "BFGS",
  control = list(reltol = 1e-12)
)
expect_numeric_equal(coef(weighted), opt$par, tolerance = 5e-4)
expect_numeric_equal(logLik(weighted), -opt$value, tolerance = 1e-8)

# Entirely constant model and custom lower bound, independent likelihood.
intercepts <- gam(
  list(y ~ 1, ~1, ~1),
  data = d,
  family = scatlss(2.2),
  method = "REML"
)
expect_true(all(fitted(intercepts)[, 3] > 2.2))
expect_numeric_equal(
  logLik(intercepts),
  sum(
    dt(
      (d$y - fitted(intercepts)[, 1]) / fitted(intercepts)[, 2],
      fitted(intercepts)[, 3],
      log = TRUE
    ) -
      log(fitted(intercepts)[, 2])
  ),
  tolerance = 1e-10
)

# Missing rows in responses, predictors, offsets and weights remain aligned
# after subset selection. Compare with the explicitly cleaned model frame.
d$x[4] <- NA
d$y[7] <- NA
d$c[8] <- NA
d$w[9] <- NA
subset <- seq_len(n) %% 3 != 0
excluded <- gam(
  forms,
  data = d,
  weights = w,
  subset = subset,
  na.action = na.exclude,
  family = f,
  method = "REML"
)
keep <- subset & complete.cases(d)
clean <- gam(forms, data = d[keep, ], weights = w, family = f, method = "REML")
expect_numeric_equal(coef(excluded), coef(clean), tolerance = 1e-5)
expect_numeric_equal(logLik(excluded), logLik(clean), tolerance = 1e-5)
expect_length(excluded$y, sum(keep))
expect_true(nobs(excluded) == sum(keep & d$w > 0))
expect_length(residuals(excluded), sum(subset))
expect_true(sum(is.na(residuals(excluded))) == sum(subset & !complete.cases(d)))
copy <- unserialize(serialize(reml, NULL))
nd <- d[20:25, ]
expect_numeric_equal(
  predict(copy, nd, type = "response"),
  predict(reml, nd, type = "response"),
  tolerance = 1e-5
)
for (bad_weights in list(rep(-1, n), rep(0, n), rep(Inf, n))) {
  expect_error(gam(forms, data = d, weights = bad_weights, family = f))
}
for (y in list(rep(Inf, n), matrix(1, n, 2))) {
  bad <- d
  bad$y <- y
  expect_error(gam(forms, data = bad, family = f))
}
expect_error(gam(list(y ~ 1, ~1), data = d, family = f))
expect_error(gam(list(y ~ 1, ~1, ~1, 1 + 3 ~ z - 1), data = d, family = f))
for (discrete in c(FALSE, TRUE)) {
  expect_error(suppressWarnings(bam(
    form,
    data = d,
    family = f,
    method = "fREML",
    discrete = discrete
  )))
}

# Score an unpenalised model with the jackknife disabled.
nd <- d[keep, ]
nr <- seq_len(nrow(nd))
plain_nei <- list(a = nr, ma = nr, d = nr, md = nr, jackknife = FALSE)
for (method in c("NCV", "QNCV")) {
  plain <- gam(
    forms,
    data = nd,
    weights = w,
    family = f,
    method = method,
    nei = plain_nei
  )
  expect_true(plain$method == method, info = paste("method", method))
  expect_true(is.finite(plain$gcv.ubre), info = paste("method", method))
}
