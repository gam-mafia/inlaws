source("helpers.R", local = TRUE)
source("helpers-gen-gammalss.R", local = TRUE)

# With no mean or location intercept, remove the slope from the first
# predictor and keep its offset. The conditional null still uses the fitted
# nuisance parameters, including their offsets, for each observation.
set.seed(100)
n <- 100L
dat <- data.frame(
  x = runif(n),
  off = runif(n, -0.1, 0.1),
  z = runif(n, -0.1, 0.1),
  w = rep(c(0, 0.5, 1, 2), length.out = n)
)
eta <- 0.45 + 0.6 * dat$x + dat$off

check_null <- function(family, parameters) {
  set.seed(42)
  dat$y <- family$rd(parameters)
  if (family$family == "cgen_gammalss") dat$y <- censor_gamma(dat$y)

  # With just intercepts and offsets the fitted model is its own null.
  form <- list(y ~ 1 + offset(off), ~ 1 + offset(z))
  if (family$nlp == 3L) form[[3L]] <- ~ 1
  constant <- gam(form, data = dat, weights = w, family = family, method = "REML")
  expect_numeric_equal(
    constant$null.deviance, deviance(constant), 1e-7, info = family$family
  )

  # Both ways of removing the intercept give the same model matrix here.
  # Only the first changes the formula's intercept attribute.
  for (drop in c(FALSE, TRUE)) {
    label <- paste(family$family, "drop.intercept", drop)
    form[[1L]] <- if (drop) y ~ x + offset(off) else y ~ 0 + x + offset(off)
    fit <- gam(
      form, data = dat, weights = w, family = family, method = "REML",
      drop.intercept = c(drop, rep(FALSE, family$nlp - 1L))
    )
    null <- fitted(fit)
    null[, 1L] <- family$linfo[[1L]]$linkinv(dat$off)
    expected <- sum(family$dev.resids(dat$y, null, dat$w))
    expect_numeric_equal(fit$null.deviance, expected, 1e-7, info = label)
    expect_numeric_equal(
      summary(fit)$dev.expl, 1 - fit$deviance / expected, 1e-7, info = label
    )
  }
}

check_null(gen_gammalss(), cbind(exp(eta), 0.6, 1.3))
check_null(cgen_gammalss(), cbind(exp(eta), 0.6, 1.3))
check_null(hyper_poissonls(), cbind(exp(eta), 0.5))
check_null(scatlss(), cbind(eta, 1, 5))
check_null(von_mises(list("identity", "log")), cbind(eta, 5))
check_null(cmpls(), cbind(exp(eta), 1.6))
check_null(pigls(), cbind(exp(eta), 0.5))
check_null(weibulls(), cbind(exp(eta), 1.6))
