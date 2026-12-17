directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-zinb.R"), local = TRUE)
source(file.path(directory, "helpers-count-ncv.R"), local = TRUE)

setup_penalty <- getFromNamespace("Sl.setup", "mgcv")
reparameterize <- getFromNamespace("Sl.initial.repara", "mgcv")
fit_gam <- getFromNamespace("gam.fit5", "mgcv")

set.seed(908)
n <- 450L
dat <- data.frame(
  x = runif(n),
  z = runif(n),
  mean_offset = runif(n, -0.2, 0.2),
  probability_offset = runif(n, -0.2, 0.2),
  size_offset = runif(n, -0.2, 0.2)
)
parameters <- cbind(
  exp(1 + 0.5 * sin(6 * dat$x)),
  plogis(0.3 + 0.4 * dat$x),
  exp(0.5 + 0.2 * dat$z)
)

# Three separate smooths give a full matrix of mixed REML derivatives.
# In the second design the same coefficients enter log mean and log size.
# Perturbing its one smoothing parameter must affect both predictors.
models <- list(
  separate = list(
    y ~ s(x, k = 5) + offset(mean_offset),
    ~ s(x, k = 4) + offset(probability_offset),
    ~ s(z, k = 4) + offset(size_offset)
  ),
  shared = list(
    y ~ 1 + offset(mean_offset),
    ~ x + offset(probability_offset),
    ~ z + offset(size_offset),
    1 + 3 ~ s(x, k = 5) - 1
  )
)

for (name in names(zinb_families)) {
  for (model in names(models)) {
    label <- paste(name, model)
    family <- zinb_families[[name]]()
    dat$y <- family$rd(parameters)
    setup <- gam(models[[model]], data = dat, family = family, fit = FALSE)
    penalty <- setup_penalty(setup)
    design <- reparameterize(penalty, setup$X, both.sides = FALSE)
    rho <- rep(log(2), length(setup$sp))
    expect_length(rho, if (model == "shared") 1L else 3L, info = label)

    # Work in mgcv's reparameterised basis at fixed log penalties. The
    # neighbourhoods repeat a prediction and delete more rows than they score.
    start <- NULL
    fit_at <- function(rho, method = "REML", deriv = 1, weights = setup$w) {
      current <- family
      current$qapprox <- method == "QNCV"
      fit_gam(
        design, setup$y, rho, penalty, weights = weights, offset = setup$offset,
        family = current, deriv = deriv, Mp = -1,
        scoreType = if (current$qapprox) "NCV" else method,
        nei = count_neighbours, gamma = 1.2, start = start,
        control = gam.control(epsilon = 1e-9)
      )
    }

    # Use four perturbed fits for each gradient entry and Hessian column.
    # A five-point stencil reduces sensitivity to inner convergence error
    # when differentiating the Laplace determinant of a mixture fit.
    baseline <- fit_at(rho, deriv = 2)
    start <- baseline$coefficients
    h <- 0.01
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
        baseline$REML1[j], derivative("REML"), 5e-5,
        info = paste(label, "REML gradient", j)
      )
      expect_scaled_equal(
        baseline$REML2[, j], derivative("REML1"), 2e-4,
        info = paste(label, "REML Hessian column", j)
      )
    }

    # Compare both cross-validation gradients with central differences.
    # QNCV uses the quadratic expansion at the full-data predictors.
    h <- 1e-4
    for (method in c("NCV", "QNCV")) {
      fit <- fit_at(rho, method)
      for (j in seq_along(rho)) {
        step <- numeric(length(rho))
        step[j] <- h
        plus <- fit_at(rho + step, method)
        minus <- fit_at(rho - step, method)
        expected <- as.numeric(plus$NCV - minus$NCV) / (2 * h)
        expect_scaled_equal(
          fit$NCV1[j], expected, 2e-4,
          info = paste(label, method, "gradient", j)
        )
      }

      if (method == "NCV") {
        # Zero the weights of each distinct deletion, retaining the spline
        # basis and penalties. The first and third groups both predict row 5
        # after deleting 4:6, so one exact fit supplies both reference rows.
        refit <- function(drop, predict_rows) {
          weights <- setup$w
          weights[drop] <- 0
          exact <- fit_at(rho, deriv = 0, weights = weights)
          exact$linear.predictors[predict_rows, , drop = FALSE]
        }
        first <- refit(4:6, 5)
        target <- rbind(first, refit(10:12, 11:12), first, refit(19:21, 20))
        expect_scaled_equal(
          attr(fit$NCV, "eta.cv"), target, 0.015,
          info = paste(label, "predictors after deletion")
        )
      }
    }
  }
}
