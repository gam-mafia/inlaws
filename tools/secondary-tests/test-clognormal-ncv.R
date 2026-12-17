directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-clognormal.R"), local = TRUE)

# Use the same threshold for left and right censoring, alongside exact
# observations and finite intervals centred on each simulated value.
set.seed(43)
n <- 160L
dat <- data.frame(x = runif(n))
dat$y <- censor_lognormal(rlnorm(n, sin(6 * dat$x), 0.5), upper = 1)
model <- y ~ s(x, k = 7)
rows <- seq_len(n)
ends <- seq.int(4L, n, by = 4L)
grouped <- list(a = rows, ma = ends, d = rows, md = ends)
singletons <- list(a = rows, ma = rows, d = rows, md = rows)

check_ncv <- function(fit, fixed, label) {
  expect_identical(fit$method, "NCV", info = label)
  expect_true(fit$converged, info = label)
  expect_true(nobs(fit) == n, info = label)
  expect_true(all(is.finite(coef(fit))), info = label)
  expect_length(fit$sp, 1L, info = label)
  expect_true(all(is.finite(fit$sp) & fit$sp > 0), info = label)
  expect_true(all(is.finite(fit$gcv.ubre)), info = label)

  # The response prediction must be the arithmetic mean implied by the
  # log link, even when some responses were observed only as intervals.
  prediction <- predict(fit, type = "response")
  expect_length(prediction, n, info = label)
  expect_true(all(is.finite(prediction) & prediction > 0), info = label)
  expect_numeric_equal(prediction, fitted(fit), tolerance = 1e-6, info = label)
  expect_numeric_equal(
    prediction, exp(predict(fit, type = "link")), tolerance = 1e-6, info = label
  )

  sigma <- fit$family$getTheta(TRUE)
  expect_true(is.finite(sigma) && sigma > 0, info = label)
  expect_true(fit$family$n.theta == as.integer(!fixed), info = label)
  if (fixed) {
    expect_numeric_equal(sigma, 0.5, tolerance = 1e-6, info = label)
  }
}

for (fixed in c(FALSE, TRUE)) {
  theta <- if (fixed) 0.5 else NULL
  label <- if (fixed) "fixed sigma" else "estimated sigma"

  # Compare omission of one observation with deletion in blocks of four.
  # Each block contains a different combination of censoring patterns.
  loo <- gam(model, data = dat, family = clognormal(theta), method = "NCV")
  check_ncv(loo, fixed, paste(label, "leave-one-out"))
  blocked <- gam(
    model, data = dat, family = clognormal(theta), method = "NCV", nei = grouped
  )
  check_ncv(blocked, fixed, paste(label, "grouped GAM"))

  # Discrete BAM selects the smoothness of its own working model.
  discrete <- bam(
    model, data = dat, family = clognormal(theta), method = "NCV",
    discrete = TRUE, nei = grouped, nthreads = 1
  )
  check_ncv(discrete, fixed, paste(label, "grouped discrete BAM"))

  if (!fixed) {
    # Explicit singleton neighbourhoods must reproduce the default NCV
    # criterion and both the fitted smooth and estimated log SD.
    explicit <- gam(
      model, data = dat, family = clognormal(), method = "NCV", nei = singletons
    )
    check_ncv(explicit, fixed, paste(label, "explicit singletons"))
    expect_numeric_equal(
      coef(loo), coef(explicit), tolerance = 1e-6, info = label
    )
    expect_numeric_equal(loo$sp, explicit$sp, tolerance = 1e-6, info = label)
    expect_numeric_equal(
      loo$family$getTheta(), explicit$family$getTheta(),
      tolerance = 1e-6, info = label
    )
    expect_numeric_equal(
      loo$gcv.ubre, explicit$gcv.ubre, tolerance = 1e-6, info = label
    )
  }
}
