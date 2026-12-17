source("helpers.R", local = TRUE)
source("helpers-gen-gammalss.R", local = TRUE)

# Fit separate smooths for log mean and log scale. Log transformed shape
# varies linearly with x. All three predictors have different offsets.
dat <- gen_gamma_data()
family <- gen_gammalss()
fit <- gam(gen_gamma_formula, data = dat, family = family, method = "REML")
expect_length(fit$sp, 2L)
check_gamma_fit(fit, dat, "REML", "Mean and scale smooths")
check_gamma_scores(gen_gamma_formula, dat, family, fit$sp)

# At r <= 0.5 the mean exists but the variance is infinite. Pearson
# residuals become undefined while deviance residuals remain available.
heavy_tail <- fit
heavy_tail$fitted.values[, 3] <- 0.4
expect_true(all(is.na(residuals(heavy_tail, "pearson"))))
expect_true(all(is.finite(residuals(heavy_tail, "deviance"))))

# Reload the model and predict from just the covariates and offsets.
restored <- unserialize(serialize(fit, NULL))
new_data <- dat[2:8, setdiff(names(dat), "y")]
expect_numeric_equal(
  predict(restored, new_data, type = "response"),
  predict(fit, new_data, type = "response"),
  tolerance = 1e-5
)

# A linear mean and scale with constant r give a five-coefficient
# likelihood. Check case replication and maximise it directly with optim().
linear <- list(y ~ x, ~ z, ~ 1)
dat$count <- rep(c(0, 1, 2), length.out = nrow(dat))
predictors <- function(beta) {
  cbind(
    beta[1] + beta[2] * dat$x,
    beta[3] + beta[4] * dat$z,
    beta[5]
  )
}
check_gamma_weights(linear, dat, family, predictors)

# Require finite positive responses and three separate predictor blocks.
check_gamma_errors(gen_gamma_formula, linear, dat, family)
for (value in c(0, -1, Inf)) {
  invalid <- dat
  invalid$y <- value
  expect_error(
    gam(linear, data = invalid, family = family),
    "finite positive numeric response",
    info = paste("All responses equal", value)
  )
}
expect_error(
  gam(list(y ~ 1, ~ 1), data = dat, family = family),
  "linear predictors|three formulae"
)
expect_error(
  gam(list(y ~ 1, ~ 1, ~ 1, 1 + 3 ~ z - 1), data = dat, family = family),
  "shared predictor coefficients"
)
