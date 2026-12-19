source("helpers.R", local = TRUE)

# The finite thresholds are -1 and 1. At their midpoint the middle
# category has positive deviance even when the location is exactly zero.
f <- cumulative_link(theta = 2)
y <- c(1L, 2L, 2L, 2L, 3L, 2L)
eta <- c(0, -0.5, 0, 0.5, 0, 0)
w <- c(1, 0.5, 2, 1, 0.75, 0)
cuts <- c(-Inf, -1, 1, Inf)
prob <- plogis(cuts[y + 1L] - eta) - plogis(cuts[y] - eta)
expected <- c(-1, 1, 1, -1, 1, 1) * sqrt(-2 * w * log(prob))
obj <- list(family = f, y = y, fitted.values = eta, prior.weights = w)
expect_numeric_equal(f$residuals(obj), expected, 1e-12)
diagnostics <- f$gratia_diagnostics(eta, w, 1, y, eta)
expect_numeric_equal(diagnostics$diagnostic_residuals(y, "deviance"),
                     expected, 1e-12)

balanced <- gam(rep(1:3, 10) ~ 1, family = f, method = "REML")
expect_numeric_equal(sum(residuals(balanced)^2), deviance(balanced), 1e-10)

# Validate all weights on the fitting rows. Missing rows may be omitted
# and zero and fractional weights remain valid alongside positive weights.
dat <- data.frame(y = rep(1:3, 20), x = seq_len(60) / 60,
                  w = rep(c(0, 0.5, 1, 2), 15))
dat$w[2] <- NA_real_
for (route in c("gam", "bam", "discrete")) {
  fit <- function(data) {
    if (route == "gam") {
      gam(y ~ s(x, k = 4), family = cumulative_link(theta = 2),
          data = data, weights = w, method = "REML", na.action = na.omit)
    } else {
      bam(y ~ s(x, k = 4), family = cumulative_link(theta = 2),
          data = data, weights = w, method = "fREML", na.action = na.omit,
          discrete = route == "discrete", scale = 1)
    }
  }
  model <- fit(dat)
  expect_length(model$y, 59L, info = route)
  res <- residuals(model)
  expect_true(all(res[model$prior.weights == 0] == 0), info = route)
  expect_numeric_equal(sum(res^2), deviance(model), 1e-8, info = route)
  for (bad in list(replace(dat$w, 1, -2), replace(dat$w, 1, Inf), rep(0, 60))) {
    expect_error(fit(transform(dat, w = bad)), "weight", info = route)
  }
}
