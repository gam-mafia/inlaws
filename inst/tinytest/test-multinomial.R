source("helpers.R", local = TRUE)

source("helpers-multinomial.R", local = TRUE)
expect_true(any(dat$y == 0))
expect_true(length(unique(total)) > 1L)

# The weighted intercept-only fit has a closed-form multinomial MLE.
intercepts <- gam(
  list(y ~ 1, ~1),
  family = multinomial(2),
  data = dat,
  weights = w,
  method = "REML"
)
pooled <- colSums(dat$w * dat$y)
expect_numeric_equal(
  coef(intercepts),
  log(pooled[-1L] / pooled[1L]),
  tolerance = 1e-7
)
expect_numeric_equal(
  intercepts$null.deviance,
  deviance(intercepts),
  tolerance = 1e-7
)

# Free smoothing parameters and formula offsets in both predictors.
reml <- gam(
  form,
  family = multinomial(2),
  data = dat,
  weights = w,
  method = "REML"
)
expect_true(reml$method == "REML")
expect_true(reml$outer.info$conv == "full convergence")
expect_length(reml$sp, 2L)
expect_true(all(is.finite(reml$sp) & reml$sp > 0))
expect_true(all(is.finite(vcov(reml))))

eta <- predict(reml, type = "link")
X <- predict(reml, type = "lpmatrix")
lpi <- attr(X, "lpi")
fitted_offset <- cbind(dat$o, -dat$o / 2)
linear <- vapply(
  lpi,
  function(j) drop(X[, j, drop = FALSE] %*% coef(reml)[j]),
  numeric(n)
)
expect_numeric_equal(eta, linear + fitted_offset, tolerance = 1e-7)
expect_numeric_equal(fitted(reml), eta, tolerance = 1e-7)
pr <- predict(reml, type = "response", se.fit = TRUE)
expect_identical(dim(pr$fit), c(n, 3L))
expect_true(all(is.finite(pr$se.fit)))
expect_numeric_equal(pr$fit, probabilities(eta), tolerance = 1e-7)
expect_numeric_equal(rowSums(pr$fit), rep(1, n), tolerance = 1e-7)
expect_numeric_equal(
  logLik(reml),
  sum(dat$w * log_mass(dat$y, pr$fit)),
  tolerance = 1e-7
)

# The null model retains both offsets even after dropping the smooths.
null_fit <- gam(
  list(y ~ 1 + offset(o), ~ 1 + offset(-o / 2)),
  family = multinomial(2),
  data = dat,
  weights = w,
  method = "REML"
)
expect_numeric_equal(reml$null.deviance, deviance(null_fit), tolerance = 1e-7)
expected <- total * pr$fit
expect_numeric_equal(
  residuals(reml, type = "response"),
  dat$y - expected,
  tolerance = 1e-7
)
expect_numeric_equal(
  residuals(reml, type = "pearson"),
  sqrt(dat$w) * (dat$y - expected) / sqrt(expected * (1 - pr$fit)),
  tolerance = 1e-7
)
expect_numeric_equal(
  residuals(reml)^2,
  2 * dat$w * (log_mass(dat$y, dat$y / total) - log_mass(dat$y, pr$fit)),
  tolerance = 1e-7
)
expect_numeric_equal(sum(residuals(reml)^2), deviance(reml), tolerance = 1e-7)

# Compare response standard errors with a finite-difference delta method.
nd <- dat[1:7, c("x", "z", "o")]
pred <- predict(
  reml,
  newdata = nd,
  type = "response",
  se.fit = TRUE,
  block.size = 3
)
expect_numeric_equal(pred$fit, pr$fit[1:7, ], tolerance = 1e-7)
expect_numeric_equal(pred$se.fit, pr$se.fit[1:7, ], tolerance = 1e-7)
step <- 1e-5
jacobian <- vapply(
  seq_along(coef(reml)),
  function(j) {
    plus <- minus <- reml
    plus$coefficients[j] <- plus$coefficients[j] + step
    minus$coefficients[j] <- minus$coefficients[j] - step
    pp <- predict(plus, newdata = nd, type = "response")
    pm <- predict(minus, newdata = nd, type = "response")
    as.numeric((pp - pm) / (2 * step))
  },
  numeric(length(pred$fit))
)
expect_numeric_equal(
  pred$se.fit,
  sqrt(rowSums((jacobian %*% vcov(reml)) * jacobian)),
  tolerance = 1e-7
)

# Fix the two penalties at their REML estimates so we can test the
# NCV and QNCV scores without repeating smoothing parameter selection.
for (method in c("NCV", "QNCV")) {
  fit <- gam(
    form,
    family = multinomial(2),
    data = dat,
    weights = w,
    method = method,
    sp = reml$sp,
    nei = nei,
    gamma = gamma
  )
  expect_cv_score(fit, method)
}

# Shared smooth terms contribute to both logits through the same coefficients.
shared <- gam(
  list(y ~ 1 + offset(o), ~ 1 + offset(-o / 2), 1 + 2 ~ s(x, k = 6) - 1),
  family = multinomial(2),
  data = dat,
  weights = w,
  method = "REML"
)
shared_lpi <- attr(predict(shared, type = "lpmatrix"), "lpi")
expect_true(length(intersect(shared_lpi[[1L]], shared_lpi[[2L]])) > 0L)
expect_true(shared$outer.info$conv == "full convergence")
shared_eta <- predict(shared, type = "link")
expect_numeric_equal(
  shared_eta[, 1L] - shared_eta[, 2L] - 1.5 * dat$o,
  rep(coef(shared)[1L] - coef(shared)[2L], n),
  tolerance = 1e-7
)
shared_pred <- predict(shared, type = "response", se.fit = TRUE)
expect_numeric_equal(
  shared_pred$fit,
  probabilities(shared_eta),
  tolerance = 1e-7
)
expect_true(all(is.finite(shared_pred$se.fit)))

# Omit the entire response row when a count or a covariate is missing.
missing <- dat
missing$y[4L, 2L] <- NA
missing$z[8L] <- NA
fit <- gam(
  list(y ~ x, ~z),
  family = multinomial(2),
  data = missing,
  weights = w,
  method = "REML",
  na.action = na.exclude
)
keep <- setdiff(seq_len(n), c(4L, 8L))
predict_excluded <- predict(fit, type = "response")
expect_identical(dim(predict_excluded), c(n, 3L))
expect_true(all(is.na(predict_excluded[-keep, ])))
expect_numeric_equal(fit$y, dat$y[keep, ], tolerance = 1e-7)
expect_numeric_equal(
  logLik(fit),
  sum(dat$w[keep] * log_mass(dat$y[keep, ], predict_excluded[keep, ])),
  tolerance = 1e-7
)

# A matrix of unit totals represents one categorical outcome per row.
categorical <- dat
observed <- rep(seq_len(3L), length.out = n)
observed_indices <- cbind(seq_len(n), observed)
categorical$y <- matrix(0L, n, 3L)
categorical$y[observed_indices] <- 1L
fit <- gam(
  list(y ~ x, ~z),
  family = multinomial(2),
  data = categorical,
  weights = w,
  method = "REML"
)
expect_numeric_equal(
  logLik(fit),
  sum(dat$w * log(predict(fit, type = "response")[observed_indices])),
  tolerance = 1e-7
)

# A two-category count model reduces to ordinary grouped-binomial regression.
reference <- glm(
  cbind(success, failure) ~ x + offset(o),
  family = binomial(),
  data = transform(dat, success = success, failure = total - success)
)
for (form2 in list(y2 ~ x + offset(o), list(y2 ~ x + offset(o)))) {
  input <- if (is.list(form2)) "formula list" else "single formula"
  fit2 <- gam(form2, family = multinomial(), data = dat, method = "REML")
  expect_numeric_equal(
    coef(fit2),
    coef(reference),
    tolerance = 1e-6,
    info = input
  )
  expect_numeric_equal(
    logLik(fit2),
    logLik(reference),
    tolerance = 1e-7,
    info = input
  )
  expect_numeric_equal(
    deviance(fit2),
    deviance(reference),
    tolerance = 1e-7,
    info = input
  )
  expect_numeric_equal(
    predict(fit2, type = "link"),
    predict(reference, type = "link"),
    tolerance = 1e-7,
    info = input
  )
  pred2 <- predict(
    fit2,
    newdata = nd,
    type = "response",
    se.fit = TRUE,
    block.size = 3
  )
  p_success <- predict(reference, newdata = nd, type = "response")
  expect_identical(dim(pred2$fit), c(nrow(nd), 2L), info = input)
  expect_true(all(is.finite(pred2$se.fit)), info = input)
  expect_numeric_equal(
    pred2$fit,
    cbind(1 - p_success, p_success),
    tolerance = 1e-7,
    info = input
  )
}

# Validate grouped inputs at the normal fitting entry point.
expect_error(multinomial(1.5), "positive integer", fixed = TRUE)
expect_error(
  gam(y ~ x, family = multinomial(2), data = dat),
  "one formula",
  fixed = TRUE
)
expect_error(
  gam(list(y2 ~ x, ~z), family = multinomial(2), data = dat),
  "count matrix",
  fixed = TRUE
)
expect_error(
  gam(form, family = multinomial(2), data = dat, weights = 0 * w),
  "not all zero",
  fixed = TRUE
)

bad <- dat
bad$y[1L, 1L] <- 0.5
expect_error(
  gam(form, family = multinomial(2), data = bad),
  "non-negative integers",
  fixed = TRUE
)
bad$y[1L, ] <- 0
expect_error(
  gam(form, family = multinomial(2), data = bad),
  "row totals",
  fixed = TRUE
)
bad <- dat
bad$y[, 1L] <- bad$y[, 1L] + bad$y[, 3L]
bad$y[, 3L] <- 0
expect_error(
  gam(form, family = multinomial(2), data = bad),
  "positive-weight observations",
  fixed = TRUE
)
