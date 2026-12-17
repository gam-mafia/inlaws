# Give the log mean and log dispersion separate smooths and offsets so a
# misplaced offset or a swap between the predictors changes the NCV score.
count_ncv_model <- list(
  y ~ s(x, k = 5) + offset(mean_offset),
  ~ s(z, k = 4) + offset(dispersion_offset)
)

count_ncv_data <- function(family, n, intercept, slope) {
  set.seed(762)
  dat <- data.frame(
    x = runif(n),
    z = runif(n),
    mean_offset = runif(n, -0.2, 0.2),
    dispersion_offset = runif(n, -0.2, 0.2)
  )
  mu <- exp(0.7 + 0.6 * sin(6 * dat$x) + dat$mean_offset)
  dispersion <- exp(intercept + slope * (dat$z - 0.5) + dat$dispersion_offset)
  dat$y <- family$rd(cbind(mu, dispersion))
  dat
}

# The cumulative endpoints ma and md mark groups of deleted and predicted
# rows respectively. Predict row 5 twice and rows 11 and 12 together.
count_neighbours <- list(
  a = c(4, 5, 6, 10, 11, 12, 4, 5, 6, 19, 20, 21),
  ma = c(3, 6, 9, 12),
  d = c(5, 11, 12, 5, 20),
  md = c(1, 3, 4, 5),
  jackknife = FALSE
)

check_count_ncv <- function(dat, family, log_mass) {
  # Fix both smoothing parameters at 2. This isolates scoring and permits
  # all deletion refits to use exactly the same spline bases and penalties.
  setup <- gam(
    count_ncv_model, data = dat, family = family, method = "REML", fit = FALSE
  )
  fit <- gam(
    G = setup, sp = c(2, 2), method = "NCV", nei = count_neighbours, gamma = 1.2
  )
  expect_identical(fit$method, "NCV")
  expect_true(all(is.finite(coef(fit))))

  # gamma inflates the change in negative log likelihood on deletion.
  # Each occurrence in the prediction index contributes to both sums.
  rows <- count_neighbours$d
  held_out <- attr(fit$gcv.ubre, "eta.cv")
  training <- fit$linear.predictors[rows, , drop = FALSE]
  expect_identical(dim(held_out), c(5L, 2L))
  baseline <- sum(log_mass(dat$y[rows], training))
  deleted <- sum(log_mass(dat$y[rows], held_out))
  expected <- -baseline - 1.2 * (deleted - baseline)
  expect_scaled_equal(
    as.numeric(fit$gcv.ubre), expected, tolerance = 2e-5, info = "NCV score"
  )

  # Zero weights remove a neighbourhood without changing the basis. Compare
  # the approximate deletion updates with exact refits of both predictors.
  # Rows 4:6 are deleted twice, so use one refit for both occurrences.
  refit <- function(drop, predict_rows) {
    reduced <- setup
    reduced$w[drop] <- 0
    exact <- gam(
      G = reduced, sp = c(2, 2), method = "REML", start = coef(fit),
      control = gam.control(epsilon = 1e-10)
    )
    exact$linear.predictors[predict_rows, , drop = FALSE]
  }
  first <- refit(4:6, 5)
  target <- rbind(first, refit(10:12, 11:12), first, refit(19:21, 20))
  expect_scaled_equal(
    held_out, target, tolerance = 0.015, info = "Exact refits"
  )
  expect_identical(held_out[1, ], held_out[4, ])
}
