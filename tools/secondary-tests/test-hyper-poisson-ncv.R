source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

dat <- hp_data(200L, 0.8, 0.3)
family <- hyper_poissonls()

# Separate smooths give two smoothing parameters and a mixed REML derivative.
# In the second model the same smooth enters both predictors. Deleting a row
# must account for both contributions to the shared coefficients.
designs <- list(
  separate = list(
    y ~ s(x, k = 5) + offset(mean_offset),
    ~ s(z, k = 4) + offset(dispersion_offset)
  ),
  shared = list(
    y ~ 1 + offset(mean_offset),
    ~ z + offset(dispersion_offset),
    1 + 2 ~ s(x, k = 5) - 1
  )
)

# Each neighbourhood removes rows from a and predicts rows from d. The
# cumulative endpoints ma and md mark where each group ends. Deleting 4:6
# twice and predicting both 11 and 12 after one deletion checks that scores
# and gradients preserve prediction order and duplicates.
nei <- list(
  a = c(4, 5, 6, 10, 11, 12, 4, 5, 6, 19, 20, 21),
  ma = c(3, 6, 9, 12),
  d = c(5, 11, 12, 5, 20),
  md = c(1, 3, 4, 5),
  jackknife = FALSE
)
blocks <- function(ends) {
  Map(seq.int, c(1L, head(ends, -1L) + 1L), ends)
}
deleted <- lapply(blocks(nei$ma), function(i) nei$a[i])
predictions <- blocks(nei$md)

hp_eta <- getFromNamespace(".hp_eta", "inlaws")
setup_penalty <- getFromNamespace("Sl.setup", "mgcv")
reparameterize <- getFromNamespace("Sl.initial.repara", "mgcv")
fit_gam <- getFromNamespace("gam.fit5", "mgcv")

# Build a two-row design matrix per deleted observation. This accounts for
# coefficients shared by both predictors without using the family's block
# updates. Both scoring rules use the same fitted model and deletion solves.
deletion_reference <- function(fit, setup, X) {
  columns <- attr(X, "lpi")
  beta <- fit$coefficients
  eta <- hp_eta(X, beta, setup$offset)
  ll <- family$ll(
    setup$y, X, beta, setup$w, family, setup$offset, deriv = 1, ncv = TRUE
  )
  curvature <- function(i) matrix(ll$l2[i, family$tri$i2], 2, 2)
  hessian <- fit$St - fit$lbb
  changes <- matrix(0, length(deleted), ncol(X))
  cv <- matrix(0, length(nei$d), 2)
  for (i in seq_along(deleted)) {
    reduced <- hessian
    score <- numeric(ncol(X))
    for (row in deleted[[i]]) {
      Z <- matrix(0, 2, ncol(X))
      for (k in 1:2) {
        Z[k, columns[[k]]] <- X[row, columns[[k]]]
      }
      score <- score + drop(crossprod(Z, ll$l1[row, ]))
      reduced <- reduced + crossprod(Z, curvature(row) %*% Z)
    }
    changes[i, ] <- solve(reduced, score)
    id <- predictions[[i]]
    rows <- nei$d[id]
    for (k in 1:2) {
      cols <- columns[[k]]
      shift <- X[rows, cols, drop = FALSE] %*% changes[i, cols]
      cv[id, k] <- eta[rows, k] - drop(shift)
    }
  }

  # NCV evaluates the held-out log mass. QNCV uses its quadratic expansion
  # about the full-data predictors. Both criteria use gamma = 1.2.
  ix <- nei$d
  original <- eta[ix, , drop = FALSE]
  base <- setup$w[ix] * hp_log_mass(setup$y[ix], original)
  exact <- -1.2 * setup$w[ix] * hp_log_mass(setup$y[ix], cv) + 0.2 * base
  delta <- cv - original
  quadratic <- -base
  for (i in seq_along(ix)) {
    linear <- sum(ll$l1[ix[i], ] * delta[i, ])
    second <- drop(crossprod(delta[i, ], curvature(ix[i]) %*% delta[i, ]))
    quadratic[i] <- quadratic[i] - 1.2 * (linear + 0.5 * second)
  }
  list(rows = list(NCV = exact, QNCV = quadratic), eta = cv, changes = changes)
}

# Difference the criterion and its gradient with the same four perturbed
# fits to check each entry of the REML gradient and Hessian.
check_reml <- function(fit_model, rho, baseline, design) {
  h <- 0.01
  for (j in seq_along(rho)) {
    step <- numeric(length(rho))
    step[j] <- h
    minus_two <- fit_model(rho - 2 * step)
    minus <- fit_model(rho - step)
    plus <- fit_model(rho + step)
    plus_two <- fit_model(rho + 2 * step)
    derivative <- function(field) {
      (minus_two[[field]] - 8 * minus[[field]] +
        8 * plus[[field]] - plus_two[[field]]) / (12 * h)
    }
    label <- paste(design, "REML smoothing parameter", j)
    expect_numeric_equal(
      baseline$REML1[j], derivative("REML"), tolerance = 1e-4,
      info = paste(label, "gradient")
    )
    expect_numeric_equal(
      baseline$REML2[, j], derivative("REML1"), tolerance = 3e-4,
      info = paste(label, "Hessian column")
    )
  }
}

# Check the coefficient perturbations as well as predictions. A full refit
# with the deleted weights set to zero also bounds the approximation error.
check_jackknife <- function(setup, X, penalty, rho, baseline, ref, design) {
  beta <- baseline$coefficients
  ll <- family$ll(
    setup$y, X, beta, setup$w, family, setup$offset, deriv = 1, ncv = TRUE
  )
  ll$gamma <- 1
  # Reject redundant full-sample evaluations in the two-predictor case.
  original <- family$ll
  family$ll <- function(y, ...) {
    stopifnot(NROW(y) == length(nei$d))
    original(y, ...)
  }
  jackknife <- family$ncv(
    X, setup$y, setup$w, nei, beta, family, ll,
    R = chol(baseline$St - baseline$lbb), offset = setup$offset, deriv = -1
  )
  family$ll <- original
  expect_numeric_equal(
    attr(jackknife$NCV, "eta.cv"), ref$eta, tolerance = 1e-8,
    info = paste(design, "jackknife predictors")
  )
  expect_numeric_equal(
    attr(jackknife$NCV, "deta.cv"), ref$changes, tolerance = 1e-8,
    info = paste(design, "jackknife coefficient changes")
  )
  for (i in seq_along(deleted)) {
    weights <- setup$w
    weights[deleted[[i]]] <- 0
    exact <- fit_gam(
      X, setup$y, rho, penalty, weights = weights, offset = setup$offset,
      family = family, deriv = 0, Mp = -1, start = beta,
      control = gam.control(epsilon = 1e-12)
    )
    id <- predictions[[i]]
    target <- exact$linear.predictors[nei$d[id], , drop = FALSE]
    expect_true(
      max(abs(ref$eta[id, , drop = FALSE] - target)) < 0.08,
      info = paste(design, "jackknife vs full refit for deletion", i)
    )
  }
}

for (design in names(designs)) {
  setup <- gam(
    designs[[design]], data = dat, family = family, method = "REML", fit = FALSE
  )

  # gam.fit5 works with a reparameterised design and log smoothing
  # parameters (rho). Start each penalty at 2 so both scoring rules and
  # their finite differences refer to the same point.
  penalty <- setup_penalty(setup)
  X <- reparameterize(penalty, setup$X, both.sides = FALSE)
  rho <- rep(log(2), length(setup$sp))
  start <- NULL
  fit_model <- function(rho, deriv = 1, method = "REML") {
    f <- family
    f$qapprox <- method == "QNCV"
    score_type <- if (f$qapprox) "NCV" else method
    fit_gam(
      X, setup$y, rho, penalty, weights = setup$w, offset = setup$offset,
      family = f, deriv = deriv, scoreType = score_type,
      Mp = -1, nei = nei, gamma = 1.2, start = start,
      control = gam.control(epsilon = 1e-12)
    )
  }
  reference <- function(rho) deletion_reference(fit_model(rho), setup, X)

  # Repeat both criteria with fractional and zero weights. Each set of
  # finite differences starts at the coefficients for its own weights.
  for (weights in c("unit", "mixed")) {
    if (weights == "mixed") {
      setup$w <- rep(c(0, 0.5, 2, 1), length.out = nrow(dat))
    }
    baseline <- fit_model(rho, deriv = 2)
    start <- baseline$coefficients
    ref <- reference(rho)
    if (weights == "unit") {
      check_reml(fit_model, rho, baseline, design)
      check_jackknife(setup, X, penalty, rho, baseline, ref, design)
    }

    # The reference fits depend on rho and the weights, so difference them
    # once per smoothing parameter and retain both sets of row contributions.
    h <- 1e-4
    differences <- lapply(seq_along(rho), function(j) {
      step <- numeric(length(rho))
      step[j] <- h
      list(
        plus = reference(rho + step)$rows,
        minus = reference(rho - step)$rows
      )
    })
    for (method in c("NCV", "QNCV")) {
      fit <- fit_model(rho, method = method)
      label <- paste(design, weights, "weights", method)
      expect_numeric_equal(
        fit$NCV, sum(ref$rows[[method]]), tolerance = 1e-8,
        info = paste(label, "score")
      )
      tol <- if (weights == "unit") 2e-5 else 3e-5
      row_gradient <- matrix(0, length(nei$d), length(rho))
      for (j in seq_along(rho)) {
        plus <- differences[[j]]$plus[[method]]
        minus <- differences[[j]]$minus[[method]]
        expect_numeric_equal(
          fit$NCV1[j], (sum(plus) - sum(minus)) / (2 * h), tolerance = tol,
          info = paste(label, "gradient for smoothing parameter", j)
        )
        row_gradient[, j] <- (plus - minus) / (2 * h)
      }
      if (weights == "unit") {
        expect_numeric_equal(
          attr(fit$NCV, "eta.cv"), ref$eta, tolerance = 1e-8,
          info = paste(label, "held-out predictors")
        )
        expect_numeric_equal(
          fit$Vg, crossprod(row_gradient), tolerance = 2e-5,
          info = paste(label, "row gradient cross-product")
        )
      }
    }
  }
}
