directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-gamlss-ncv.R"), local = TRUE)

dat <- gamlss_data()
n <- nrow(dat)
mu <- exp(0.6 + sin(6 * dat$x) + dat$a)

# The censored models store exact observations twice. A right-censored
# observation has a lower limit of 3 and an infinite upper limit.
censor <- function(y) {
  cbind(pmin(y, 3), ifelse(y > 3, Inf, y))
}

cases <- list(
  # Censored gamma and log-normal fits must carry both response columns
  # through each deletion. The log-normal location gives arithmetic mean mu.
  cgammals = list(
    family = cgammals,
    y = censor(rgamma(n, shape = 3, scale = mu / 3))
  ),
  clognormalls = list(
    family = clognormalls,
    y = censor(rlnorm(n, log(mu) - 0.125, 0.5))
  ),
  # The log-logistic response exercises a positive, uncensored likelihood.
  log_logisticls = list(family = log_logisticls, y = log_logistic(0.25)$rd(mu)),
  # These overdispersed count responses have the same means but different
  # likelihoods. Fit dispersion via the second predictor in each model.
  nbls = list(family = nbls, y = rnbinom(n, mu = mu, size = 2)),
  pigls = list(family = pigls, y = pig(0.4)$rd(mu)),
  cmpls = list(family = cmpls, y = cmp(0.8)$rd(mu))
)

for (name in names(cases)) {
  case <- cases[[name]]
  dat$y <- case$y
  fit <- gam(gamlss_model, family = case$family(), data = dat, method = "REML")
  if (name == "log_logisticls") {
    # The default and BFGS optimisers should reach the same REML criterion.
    bfgs <- gam(
      gamlss_model, family = case$family(), data = dat, method = "REML",
      optimizer = c("outer", "bfgs")
    )
    expect_numeric_equal(
      bfgs$gcv.ubre, fit$gcv.ubre, tolerance = 1e-5,
      info = paste(name, "BFGS versus default REML")
    )
  }

  # Evaluate both gradients at the same REML coefficients before letting
  # each cross-validation criterion select its own smoothing parameter.
  check_gamlss_gradient(fit, dat, name)
  check_gamlss_selection(case$family, dat, name)
}
