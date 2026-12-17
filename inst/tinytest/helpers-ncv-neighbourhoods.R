# Group three consecutive rows for deletion. General families are also
# tested with the held-out rows in reverse order within each group. Extended
# families predict each group in deletion order.
grouped_neighbours <- function(n, reverse = TRUE) {
  rows <- seq_len(n)
  ends <- seq.int(3L, n, by = 3L)
  predictions <- if (reverse) {
    as.vector(apply(matrix(rows, nrow = 3L), 2L, rev))
  } else {
    rows
  }
  list(a = rows, ma = ends, d = predictions, md = ends, jackknife = FALSE)
}

singleton_neighbours <- function(n) {
  rows <- seq_len(n)
  list(a = rows, ma = rows, d = rows, md = rows)
}

# Each fit must use the requested method and return finite diagnostics.
# GAM also reports NCV separately when neighbourhoods are supplied to REML.
# Discrete BAM reports its working-model criterion only in gcv.ubre.
check_neighbourhood_fit <- function(fit, method, label, ncv = TRUE) {
  expect_identical(fit$method, method, info = label)
  expect_true(all(is.finite(coef(fit))), info = label)
  expect_true(all(is.finite(fit$Vp)), info = label)
  expect_true(all(is.finite(fit$sp) & fit$sp > 0), info = label)
  expect_length(fit$gcv.ubre, 1L, info = label)
  expect_true(is.finite(fit$gcv.ubre), info = label)
  if (!is.null(fit$converged)) {
    expect_true(fit$converged, info = label)
  }
  if (!is.null(fit$outer.info$conv)) {
    expect_identical(fit$outer.info$conv, "full convergence", info = label)
  }
  if (ncv) {
    expect_length(fit$NCV, 1L, info = label)
    expect_true(is.finite(fit$NCV), info = label)
  }
}

# The beta mean has one smooth. The second predictor is linear, with its
# own offset. Missing values in either predictor or the weights can change
# the indices of every subsequent neighbourhood.
beta_neighbourhood_data <- function() {
  set.seed(441)
  n <- 90L
  dat <- data.frame(
    x = runif(n),
    z = runif(n),
    a = runif(n, -0.1, 0.1),
    b = runif(n, -0.1, 0.1),
    w = 1
  )
  mu <- plogis(0.3 + sin(6 * dat$x))
  dat$y <- rbeta(n, mu * 15, (1 - mu) * 15)
  dat
}

beta_model <- list(y ~ s(x, k = 4) + offset(a), ~ z + offset(b))

# Compare automatic row omission with explicit complete-case fits. Exercise
# NCV in the primary suite and REML with and without NCV diagnostics weekly.
check_beta_omissions <- function(dat, method) {
  fit_beta <- function(data, neighbours = NULL) {
    gam(
      beta_model, data = data, weights = w, family = betals(),
      method = method, nei = neighbours
    )
  }
  label <- paste("betals", method)
  groups <- grouped_neighbours(nrow(dat))
  complete <- fit_beta(dat, groups)
  check_neighbourhood_fit(complete, method, paste(label, "complete data"))

  # Removing an entire group must give the same model and NCV score as
  # first deleting its rows and then building groups on the remaining data.
  missing_group <- dat
  missing_group$x[1:3] <- NA
  omitted <- fit_beta(missing_group, groups)
  check_neighbourhood_fit(omitted, method, paste(label, "omit one group"))
  clean <- missing_group[complete.cases(missing_group), ]
  rebuilt <- fit_beta(clean, grouped_neighbours(nrow(clean)))
  check_neighbourhood_fit(rebuilt, method, paste(label, "rebuild groups"))
  expect_numeric_equal(
    coef(omitted), coef(rebuilt), tolerance = 1e-7, info = label
  )
  expect_numeric_equal(omitted$NCV, rebuilt$NCV, tolerance = 1e-7, info = label)

  # Three different groups lose a row. Drop incomplete cases across all
  # relevant columns before defining new neighbourhoods of size three.
  partial <- dat
  partial$x[2] <- NA
  partial$z[5] <- NA
  partial$w[8] <- NA
  clean <- partial[complete.cases(partial), ]
  filtered <- fit_beta(clean, grouped_neighbours(nrow(clean)))
  check_neighbourhood_fit(filtered, method, paste(label, "partial groups"))

  # Default NCV builds a singleton per retained row. Without nei, REML
  # should just fit the same model as ordinary complete-case REML.
  one_missing <- dat
  one_missing$x[2] <- NA
  implicit <- fit_beta(one_missing)
  clean <- one_missing[complete.cases(one_missing), ]
  use_ncv <- method == "NCV"
  neighbours <- if (use_ncv) singleton_neighbours(nrow(clean)) else NULL
  explicit <- fit_beta(clean, neighbours)
  check_neighbourhood_fit(
    implicit, method, paste(label, "automatic omission"), ncv = use_ncv
  )
  check_neighbourhood_fit(
    explicit, method, paste(label, "complete cases"), ncv = use_ncv
  )
  expect_numeric_equal(
    coef(implicit), coef(explicit), tolerance = 1e-7, info = label
  )
  expect_numeric_equal(
    implicit$gcv.ubre, explicit$gcv.ubre, tolerance = 1e-7, info = label
  )
}
