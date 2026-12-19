directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-gen-gammalss.R"), local = TRUE)

# Delete triples, scoring one or two observations per deletion. Repeating
# the first group checks that row 5 contributes to the criterion twice.
neighbours <- list(
  a = c(4, 5, 6, 10, 11, 12, 4, 5, 6, 19, 20, 21),
  ma = c(3, 6, 9, 12),
  d = c(5, 11, 12, 5, 20),
  md = c(1, 3, 4, 5),
  jackknife = FALSE
)
blocks <- function(ends) {
  Map(seq.int, c(1L, head(ends, -1L) + 1L), ends)
}
deleted <- lapply(blocks(neighbours$ma), function(i) neighbours$a[i])
predictions <- blocks(neighbours$md)

# For each deleted observation construct one design row per predictor.
# Use the full signed likelihood Hessian, including mixed partials. A direct
# solve gives the coefficient changes and thus the held-out predictors.
gamma_deletions <- function(design, likelihood, hessian, eta, family) {
  columns <- attr(design, "lpi")
  changes <- matrix(0, length(deleted), ncol(design))
  held_out <- matrix(0, length(neighbours$d), 3L)
  for (i in seq_along(deleted)) {
    reduced <- hessian
    score <- numeric(ncol(design))
    for (row in deleted[[i]]) {
      block <- matrix(0, 3L, ncol(design))
      for (k in 1:3) {
        block[k, columns[[k]]] <- design[row, columns[[k]]]
      }
      curvature <- matrix(likelihood$l2[row, family$tri$i2], 3, 3)
      score <- score + drop(crossprod(block, likelihood$l1[row, ]))
      reduced <- reduced + crossprod(block, curvature %*% block)
    }
    changes[i, ] <- solve(reduced, score)
    index <- predictions[[i]]
    rows <- neighbours$d[index]
    for (k in 1:3) {
      cols <- columns[[k]]
      shift <- design[rows, cols, drop = FALSE] %*% changes[i, cols]
      held_out[index, k] <- eta[rows, k] - drop(shift)
    }
  }
  list(eta = held_out, changes = changes)
}

# Difference the criterion and its gradient using the same four perturbed
# fits for each smooth. The Hessian columns include the mixed derivative.
check_gamma_reml <- function(fit_at, rho, baseline) {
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
    expect_numeric_equal(
      baseline$REML1[j], derivative("REML"), tolerance = 5e-5,
      info = paste("REML gradient", j)
    )
    expect_numeric_equal(
      baseline$REML2[, j], derivative("REML1"), tolerance = 2e-4,
      info = paste("REML Hessian column", j)
    )
  }
}

check_gamma_ncv <- function(dat, family) {
  # gam.fit5 exposes derivatives with respect to the log smoothing parameters.
  # Work in mgcv's penalty parameterisation and hold both penalties at 2.
  setup_penalty <- getFromNamespace("Sl.setup", "mgcv")
  reparameterize <- getFromNamespace("Sl.initial.repara", "mgcv")
  fit_gam <- getFromNamespace("gam.fit5", "mgcv")
  setup <- gam(gen_gamma_formula, data = dat, family = family, fit = FALSE)
  if (is.matrix(dat$y)) {
    setup$y <- family$prepare.response(setup$y)
  }
  penalty <- setup_penalty(setup)
  design <- reparameterize(penalty, setup$X, both.sides = FALSE)
  rho <- rep(log(2), length(setup$sp))
  start <- NULL
  fit_at <- function(rho, method = "REML", deriv = 1, weights = setup$w) {
    current <- family
    current$qapprox <- method == "QNCV"
    score_type <- if (current$qapprox) "NCV" else method
    fit_gam(
      design, setup$y, rho, penalty, weights = weights, offset = setup$offset,
      family = current, deriv = deriv, scoreType = score_type, Mp = -1,
      nei = neighbours, gamma = 1.2, start = start,
      control = gam.control(epsilon = 1e-12)
    )
  }

  # Start each perturbation and each deleted-data fit at the same full-data
  # solution. Both scoring rules share the deletion calculations.
  baseline <- fit_at(rho, deriv = 2)
  start <- baseline$coefficients
  check_gamma_reml(fit_at, rho, baseline)
  likelihood <- family$ll(
    setup$y, design, start, setup$w, family, setup$offset, deriv = 1, ncv = TRUE
  )
  hessian <- baseline$St - baseline$lbb
  reference <- gamma_deletions(
    design, likelihood, hessian, baseline$linear.predictors, family
  )

  # NCV uses the likelihood at the predicted values, including both bounds
  # for censored observations. The factor 1.2 scales its change from training.
  index <- neighbours$d
  y <- if (is.matrix(dat$y)) dat$y[index, ] else dat$y[index]
  held_out <- family$evaluate(y, reference$eta)$ell[, 1]
  expected <- -1.2 * sum(held_out) + 0.2 * sum(likelihood$l0[index])

  for (method in c("NCV", "QNCV")) {
    fit <- fit_at(rho, method)
    expect_numeric_equal(
      attr(fit$NCV, "eta.cv"), reference$eta, tolerance = 1e-8,
      info = paste(method, "held-out predictors")
    )
    if (method == "NCV") {
      expect_numeric_equal(fit$NCV, expected, tolerance = 1e-8, info = method)
    }

    # Central differences test the derivative of each scoring rule as the
    # mean and scale penalties vary independently.
    h <- 1e-4
    for (j in seq_along(rho)) {
      step <- numeric(length(rho))
      step[j] <- h
      plus <- fit_at(rho + step, method)
      minus <- fit_at(rho - step, method)
      expect_numeric_equal(
        fit$NCV1[j], (plus$NCV - minus$NCV) / (2 * h), tolerance = 1e-5,
        info = paste(method, "gradient", j)
      )
    }
  }

  # Zero the weights of each distinct deletion group. Keeping the original
  # basis and penalties isolates the approximation error of one Newton step.
  for (i in which(!duplicated(deleted))) {
    weights <- setup$w
    weights[deleted[[i]]] <- 0
    refit <- fit_at(rho, deriv = 0, weights = weights)
    index <- predictions[[i]]
    rows <- neighbours$d[index]
    expect_numeric_equal(
      reference$eta[index, , drop = FALSE],
      refit$linear.predictors[rows, , drop = FALSE],
      tolerance = 0.02,
      info = paste("Delete rows", paste(deleted[[i]], collapse = ", "))
    )
  }

  # A negative derivative request returns the coefficient changes for
  # jackknife uncertainty. Check them against the same direct solves.
  likelihood$gamma <- 1
  family$qapprox <- FALSE
  # The full-data derivatives are already in likelihood. Exact NCV only
  # evaluates the held-out rows and QNCV needs no new likelihood calls.
  original <- family$ll
  calls <- integer()
  family$ll <- function(y, ...) {
    calls <<- c(calls, NROW(y))
    original(y, ...)
  }
  jackknife <- family$ncv(
    design, setup$y, setup$w, neighbours, start, family, likelihood,
    R = chol(hessian), offset = setup$offset, deriv = -1
  )
  expect_numeric_equal(
    attr(jackknife$NCV, "eta.cv"), reference$eta, tolerance = 1e-8
  )
  changes <- attr(jackknife$NCV, "deta.cv")
  expect_identical(dim(changes), dim(reference$changes))
  expect_numeric_equal(changes, reference$changes, tolerance = 1e-8)
  expect_identical(calls, length(neighbours$d))
  family$qapprox <- TRUE
  quadratic <- family$ncv(
    design, setup$y, setup$w, neighbours, start, family, likelihood,
    R = chol(hessian), offset = setup$offset, deriv = -1
  )
  expect_identical(calls, length(neighbours$d))
  expect_numeric_equal(attr(quadratic$NCV, "deta.cv"), changes, tolerance = 1e-8)
}
