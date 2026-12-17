source("helpers.R", local = TRUE)

family <- hyper_poissonls()
log_likelihood_jet <- getFromNamespace(".hp_lljet", "inlaws")
moments <- getFromNamespace(".hp_moments", "inlaws")
orders <- do.call(rbind, lapply(0:4, function(d) cbind(d:0, 0:d)))

evaluate_jet <- function(y, eta, control) {
  mu <- exp(eta[, 1])
  sigma <- exp(eta[, 2])
  log_likelihood_jet(y, mu, sigma, moments(mu, sigma, control))
}

# Each column contains a partial derivative divided by its factorials.
# Differentiate the preceding column along each applicable predictor, so
# every mixed derivative is checked from both directions through order four.
ordinary <- expand.grid(
  mu = c(0.05, 0.5, 2, 20),
  sigma = c(0.03, 0.5, 1, 3, 30),
  y = c(0, 1, 7)
)

# Large gaps between the count and the mode exercise the log-gamma and
# polygamma formulas. Tighter root and summation tolerances keep numerical
# error small when differencing tiny derivatives of unlikely observations.
large <- expand.grid(
  mu = c(1001, 2000),
  sigma = c(0.1, 1, 30, 1e4),
  y = c(0, 7, 3000)
)
tight_control <- hyper_poissonls(
  control = list(mean_tol = 1e-13, sum_tol = 1e-13)
)$control

cases <- list(
  ordinary = list(grid = ordinary, step = 1e-5, control = family$control),
  large = list(grid = large, step = 1e-4, control = tight_control)
)
for (case in names(cases)) {
  grid <- cases[[case]]$grid
  step <- cases[[case]]$step
  control <- cases[[case]]$control
  eta <- cbind(log_mu = log(grid$mu), log_sigma = log(grid$sigma))
  jet <- evaluate_jet(grid$y, eta, control)

  if (case == "large") {
    poisson <- grid$sigma == 1
    expect_numeric_equal(
      jet[poisson, 1],
      dpois(grid$y[poisson], grid$mu[poisson], log = TRUE),
      tolerance = 1e-10,
      info = "Large counts reduce to the Poisson log mass when sigma is one"
    )
  }

  for (j in 1:2) {
    plus <- eta
    minus <- eta
    plus[, j] <- plus[, j] + step
    minus[, j] <- minus[, j] - step
    upper <- evaluate_jet(grid$y, plus, control)
    lower <- evaluate_jet(grid$y, minus, control)

    for (k in which(orders[, j] > 0)) {
      previous <- orders[k, ]
      previous[j] <- previous[j] - 1L
      column <- which(orders[, 1] == previous[1] & orders[, 2] == previous[2])
      expected <- (upper[, column] - lower[, column]) / (2 * step)
      actual <- jet[, k] * orders[k, j]
      label <- sprintf(
        "%s grid, partial (%d, %d) via %s",
        case, orders[k, 1], orders[k, 2], colnames(eta)[j]
      )

      if (case == "large") {
        # Enforce the error bound separately for each extreme observation.
        scaled_error <- abs(actual - expected) / pmax(1, abs(expected))
        expect_true(max(scaled_error) < 4e-4, info = label)
      } else {
        expect_numeric_equal(actual, expected, tolerance = 2e-4, info = label)
      }
    }
  }
}

# Check the same derivatives against a likelihood computed by independent
# summation and root finding. A nine-point stencil differentiates polynomials
# through degree eight. Order zero just selects the centre of the stencil.
nodes <- -4:4
stencil <- function(order) {
  if (order == 0L) {
    return(list(index = which(nodes == 0), weights = 1))
  }
  target <- numeric(length(nodes))
  target[order + 1L] <- factorial(order)
  powers <- outer(0:8, nodes, function(degree, x) x^degree)
  list(index = seq_along(nodes), weights = solve(powers, target))
}

step <- 0.08
for (sigma in c(0.2, 1, 5)) {
  eta <- log(c(2, sigma))
  jet <- evaluate_jet(3, matrix(eta, nrow = 1), family$control)

  # All partials at this dispersion share the same 9 by 9 grid of log masses.
  # Rows vary log(mu), columns vary log(sigma). Count 3 is the fourth entry.
  log_mass <- matrix(0, length(nodes), length(nodes))
  for (i in seq_along(nodes)) {
    for (j in seq_along(nodes)) {
      parameters <- exp(eta + step * c(nodes[i], nodes[j]))
      reference <- hp_reference(parameters[1], parameters[2], tolerance = 1e-14)
      log_mass[i, j] <- log(reference$probability[4])
    }
  }

  for (k in 2:nrow(orders)) {
    partial <- orders[k, ]
    mu_stencil <- stencil(partial[1])
    sigma_stencil <- stencil(partial[2])
    weights <- outer(mu_stencil$weights, sigma_stencil$weights)
    values <- log_mass[mu_stencil$index, sigma_stencil$index, drop = FALSE]
    expected <- sum(weights * values / step^sum(partial))
    expect_numeric_equal(
      jet[, k] * prod(factorial(partial)),
      expected,
      tolerance = 2e-3,
      info = sprintf(
        "Independent log mass, sigma = %g, partial (%d, %d)",
        sigma, partial[1], partial[2]
      )
    )
  }
}

# The fifth coefficient contributes to both predictors. Add both weighted
# score contributions before forming the sandwich cross-product.
set.seed(53)
n <- 15L
design <- cbind(1, runif(n), 1, runif(n), runif(n))
columns <- list(c(1, 2, 5), c(3, 4, 5))
attr(design, "lpi") <- columns
beta <- c(1, 0.2, 0.3, 0.2, 0.1)
y <- sample(0:8, n, replace = TRUE)
weights <- rep(c(0, 0.5, 2), 5)
offsets <- list(seq(-0.1, 0.1, length.out = n), rep(0.2, n))

likelihood <- family$ll(
  y, design, beta, weights, family, offsets, deriv = 1, ncv = TRUE
)
score <- matrix(0, n, ncol(design))
for (j in 1:2) {
  cols <- columns[[j]]
  score[, cols] <- score[, cols, drop = FALSE] +
    design[, cols, drop = FALSE] * likelihood$l1[, j]
}
expect_numeric_equal(likelihood$lb, colSums(score), tolerance = 1e-6)
expect_numeric_equal(
  family$sandwich(y, design, beta, weights, family, offsets),
  crossprod(score),
  tolerance = 1e-6
)

# Perturb each coefficient separately to check its score and Hessian column.
step <- 1e-5
for (k in seq_along(beta)) {
  plus <- beta
  minus <- beta
  plus[k] <- plus[k] + step
  minus[k] <- minus[k] - step
  upper <- family$ll(y, design, plus, weights, family, offsets, deriv = 1)
  lower <- family$ll(y, design, minus, weights, family, offsets, deriv = 1)
  expect_numeric_equal(
    likelihood$lb[k],
    (upper$l - lower$l) / (2 * step),
    tolerance = 1e-6,
    info = sprintf("Score for coefficient %d", k)
  )
  expect_numeric_equal(
    likelihood$lbb[, k],
    (upper$lb - lower$lb) / (2 * step),
    tolerance = 1e-6,
    info = sprintf("Hessian column %d", k)
  )
}

# A zero-weight row must contribute nothing, even when its predictors would
# overflow on the response scale.
eta <- matrix(0, n, 2)
eta[1, ] <- 1000
y[1] <- 1e300
ignored <- family$ll(
  y, design, beta, weights, family, eta = eta, deriv = 4, ncv = TRUE
)
expect_true(ignored$l0[1] == 0)
expect_true(all(ignored$l1[1, ] == 0))
expect_true(all(ignored$l4[1, ] == 0))
