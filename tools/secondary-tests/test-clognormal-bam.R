directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-clognormal.R"), local = TRUE)

# Compare both BAM implementations against a GAM with the same offset,
# smooth and estimated sigma. Processing blocks of 55 rows must preserve
# the censoring limits attached to each response.
dat <- clognormal_data()
model <- y ~ s(x, k = 7) + offset(off)
reference <- gam(model, data = dat, family = clognormal(), method = "REML")
for (discrete in c(FALSE, TRUE)) {
  label <- if (discrete) "discrete BAM" else "BAM"
  fit <- bam(
    model, data = dat, family = clognormal(), method = "fREML",
    discrete = discrete, chunk.size = 55
  )
  expect_true(all(is.finite(coef(fit))), info = label)
  expect_true(is.finite(fit$family$getTheta(TRUE)), info = label)
  expect_numeric_equal(
    predict(fit, type = "response"), fitted(fit), tolerance = 1e-6, info = label
  )
  expect_numeric_equal(
    predict(fit), predict(reference), tolerance = 0.04, info = label
  )
}

# Fit a simpler smooth twice with the same family object. Squaring the
# uncensored response doubles the SD of log(Y), so a shared theta would
# visibly alter the first fit. Its CDF must still use the original sigma.
for (engine in c("gam", "bam", "discrete")) {
  template <- clognormal()
  fit_family <- function(data) {
    if (engine == "gam") {
      return(gam(
        y ~ s(x, k = 6), data = data, family = template, method = "REML"
      ))
    }
    bam(
      y ~ s(x, k = 6), data = data, family = template,
      discrete = engine == "discrete"
    )
  }

  dat$y <- dat$raw
  first <- fit_family(dat)
  sigma <- first$family$getTheta(TRUE)
  first_cdf <- first$family$cdf(1, fitted(first))
  dat$y <- dat$raw^2
  second <- fit_family(dat)
  expect_true(abs(second$family$getTheta(TRUE) - sigma) > 0.1, info = engine)
  expect_numeric_equal(
    first$family$getTheta(TRUE), sigma, tolerance = 1e-6, info = engine
  )
  expect_numeric_equal(
    first$family$cdf(1, fitted(first)), first_cdf,
    tolerance = 1e-6, info = engine
  )
  expect_numeric_equal(
    template$getTheta(TRUE), 1, tolerance = 1e-6, info = engine
  )
}
