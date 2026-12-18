source("helpers.R", local = TRUE)

# Both missing-value policies fit the same rows. Only na.exclude should
# restore the missing positions in the public residual vector.
set.seed(42)
n <- 120L
dat <- data.frame(x = runif(n), w = rep(c(0, 0.5, 1, 2), length.out = n))
mu <- exp(0.7 + dat$x)
positive <- rlnorm(n, log(mu) - 0.125, 0.5)
censored <- cbind(pmax(positive, 1.5), ifelse(positive < 1.5, -Inf, positive))
counts <- rnbinom(n, mu = mu, size = 2)
mixture <- rbinom(n, 1, 0.7) * counts
excess <- rexp(n, rate = 1 / mu)
dat$x[c(2L, 15L)] <- NA

check_deviance <- function(family, y) {
  label <- family$family
  dat$y <- y
  form <- list(y ~ x, ~ 1)
  if (family$nlp == 3L) form[[3L]] <- ~ 1
  fit <- function(action) {
    gam(form, data = dat, weights = w, family = family, method = "REML",
        na.action = action)
  }
  omitted <- fit(na.omit)
  excluded <- fit(na.exclude)
  r <- residuals(omitted, type = "deviance")
  restored <- residuals(excluded, type = "deviance")
  missing <- is.na(dat$x)
  expect_identical(unname(is.na(restored)), missing, info = label)
  expect_scaled_equal(restored[!missing], r, 1e-10, info = label)
  expect_numeric_equal(deviance(omitted), sum(r^2), 1e-10, info = label)
  expect_numeric_equal(deviance(excluded), sum(r^2), 1e-10, info = label)

  if (label == "gpd") {
    expect_true(is.na(excluded$null.deviance), info = label)
    expect_true(is.na(summary(excluded)$dev.expl), info = label)
  } else {
    expect_numeric_equal(excluded$null.deviance, omitted$null.deviance,
                         1e-10, info = label)
    expect_numeric_equal(summary(excluded)$dev.expl,
                         1 - sum(r^2) / omitted$null.deviance, 1e-10, info = label)
  }
}

check_deviance(cgammals(), censored)
check_deviance(clognormalls(), censored)
check_deviance(gpdlss(), excess)
check_deviance(log_logisticls(), positive)
check_deviance(nbls(), counts)
check_deviance(zinb(), mixture)
check_deviance(zanb(), mixture)

# Missing values on fitted rows must still propagate. The shape offset
# makes the first fitted shape less than -1, so that row has no saturated
# deviance. Only the second row is excluded from fitting.
d <- data.frame(y = qexp(ppoints(40)), shift = 0)
d$shift[1:2] <- c(-2, NA)
expect_warning(
  undefined <- gam(
    list(y ~ 1, ~ 1 + offset(shift)), data = d,
    family = gpdlss(c("log", "identity")), method = "REML",
    na.action = na.exclude
  ),
  "shape <= -1", fixed = TRUE
)
expect_true(undefined$fitted.values[1, 2] < -1)
expect_true(is.na(deviance(undefined)))

# A zero excess gives an unbounded saturated likelihood on a retained row.
d$shift[1] <- 0
d$y[1] <- 0
unbounded <- gam(
  list(y ~ 1, ~ 1 + offset(shift)), data = d, family = gpdlss(),
  method = "REML", na.action = na.exclude
)
expect_true(deviance(unbounded) == Inf)
