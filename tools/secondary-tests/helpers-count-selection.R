directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-count-ncv.R"), local = TRUE)

# Both smooths must be estimated, with finite uncertainty for their
# coefficients. Use a fresh family for each independent optimisation.
check_count_selection <- function(dat, new_family) {
  check_fit <- function(fit, label) {
    expect_identical(fit$method, "NCV", info = label)
    expect_identical(fit$outer.info$conv, "full convergence", info = label)
    expect_true(all(is.finite(coef(fit))), info = label)
    expect_true(all(is.finite(fit$Vp)), info = label)
    expect_length(fit$sp, 2L, info = label)
    expect_true(all(is.finite(fit$sp) & fit$sp > 0), info = label)
    expect_true(is.finite(fit$gcv.ubre), info = label)
  }

  # Omitting nei must give the same optimum as explicitly withholding and
  # scoring one row at a time. Compare estimates, penalties and criterion.
  rows <- seq_len(nrow(dat))
  singletons <- list(a = rows, ma = rows, d = rows, md = rows)
  implicit <- gam(
    count_ncv_model, data = dat, family = new_family(), method = "NCV"
  )
  check_fit(implicit, "Implicit leave-one-out")
  explicit <- gam(
    count_ncv_model, data = dat, family = new_family(), method = "NCV",
    nei = singletons
  )
  check_fit(explicit, "Explicit leave-one-out")
  expect_scaled_equal(
    coef(implicit), coef(explicit), tolerance = 2e-5, info = "LOO coefficients"
  )
  expect_scaled_equal(
    implicit$sp, explicit$sp, tolerance = 2e-5, info = "LOO smoothing parameters"
  )
  expect_scaled_equal(
    as.numeric(implicit$gcv.ubre), as.numeric(explicit$gcv.ubre),
    tolerance = 2e-5, info = "LOO score"
  )

  # Delete consecutive triples, scoring the same rows in reverse order.
  # The inflated criterion must also support smoothing parameter selection.
  ends <- seq.int(3L, length(rows), by = 3L)
  reversed <- as.vector(apply(matrix(rows, nrow = 3), 2, rev))
  triples <- list(a = rows, ma = ends, d = reversed, md = ends)
  grouped <- gam(
    count_ncv_model, data = dat, family = new_family(), method = "NCV",
    nei = triples, gamma = 1.2
  )
  check_fit(grouped, "Reversed triples with gamma = 1.2")
}

# Access the derivatives at specified log smoothing parameters via gam.fit5.
# The matrix must be in the same parameterisation as the penalties.
check_count_derivatives <- function(dat, family) {
  setup_penalty <- getFromNamespace("Sl.setup", "mgcv")
  reparameterize <- getFromNamespace("Sl.initial.repara", "mgcv")
  fit_gam <- getFromNamespace("gam.fit5", "mgcv")
  family$qapprox <- FALSE
  setup <- gam(count_ncv_model, data = dat, family = family, fit = FALSE)
  penalty <- setup_penalty(setup)
  design <- reparameterize(penalty, setup$X, both.sides = FALSE)
  rho <- rep(log(2), length(setup$sp))
  start <- NULL
  fit_at <- function(rho, method = "REML", deriv = 1) {
    fit_gam(
      design, setup$y, rho, penalty, weights = setup$w, offset = setup$offset,
      family = family, deriv = deriv, scoreType = method, Mp = -1,
      nei = count_neighbours, gamma = 1.2, start = start,
      control = gam.control(epsilon = 1e-10)
    )
  }

  # Difference the REML criterion and its gradient with the same four
  # perturbed fits. Each column includes a mixed second derivative.
  baseline <- fit_at(rho, deriv = 2)
  start <- baseline$coefficients
  h <- 0.005
  for (j in seq_along(rho)) {
    step <- numeric(length(rho))
    step[j] <- h
    minus_two <- fit_at(rho - 2 * step)
    minus <- fit_at(rho - step)
    plus <- fit_at(rho + step)
    plus_two <- fit_at(rho + 2 * step)
    derivative <- function(field) {
      (minus_two[[field]] - 8 * minus[[field]] +
        8 * plus[[field]] - plus_two[[field]]) / (12 * h)
    }
    expect_scaled_equal(
      baseline$REML1[j], derivative("REML"), tolerance = 1e-4,
      info = paste("REML gradient", j)
    )
    expect_scaled_equal(
      baseline$REML2[, j], derivative("REML1"), tolerance = 3e-4,
      info = paste("REML Hessian column", j)
    )
  }

  # Use central differences for both components of the NCV gradient. The
  # repeated predictions must contribute twice, just as in the NCV score.
  ncv <- fit_at(rho, method = "NCV")
  h <- 1e-4
  for (j in seq_along(rho)) {
    step <- numeric(length(rho))
    step[j] <- h
    plus <- fit_at(rho + step, method = "NCV")
    minus <- fit_at(rho - step, method = "NCV")
    expected <- as.numeric(plus$NCV - minus$NCV) / (2 * h)
    expect_scaled_equal(
      ncv$NCV1[j], expected, tolerance = 3e-4,
      info = paste("NCV gradient", j)
    )
  }
}
