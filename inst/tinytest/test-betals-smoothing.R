source("helpers.R", local = TRUE)
source("helpers-betals.R", local = TRUE)

# Put the intercept-only block in each predictor in turn. Two separate
# smooths exercise the ordinary multi-column contractions and two gradients.
models <- list(
  mean = list(y ~ s(x, k = 5) + offset(off1), ~ offset(off2)),
  precision = list(y ~ offset(off1), ~ s(z, k = 5) + offset(off2)),
  both = forms
)
dat$w <- rep(c(0.5, 1.5, 1, 1), length.out = n)
dat$w[4] <- 0
# A larger contribution separates the exact and quadratic scores visibly.
dat$w[5] <- 6

# Predict row 5 after two different deletions. Include a zero-weight row
# and reverse prediction order within the first two neighbourhoods.
deleted <- list(4:6, 10:12, 5:7, 19:21)
predicted <- list(c(5L, 4L), c(12L, 10L), 5L, 20L)
groups <- list(
  a = unlist(deleted), ma = cumsum(lengths(deleted)),
  d = unlist(predicted), md = cumsum(lengths(predicted)), jackknife = FALSE
)

# Solve each one-step deletion directly. Removing rows adds their log
# likelihood Hessian to the penalised negative Hessian. Starting from the
# full predictors keeps both offsets in the held-out log densities.
deletion_reference <- function(fit, G, X, gamma) {
  held <- Map(function(drop_rows, rows) {
    w <- numeric(nrow(X))
    w[drop_rows] <- G$w[drop_rows]
    part <- fam$ll(G$y, X, fit$coefficients, w, fam, G$offset, deriv = 1L)
    delta <- solve(fit$St - fit$lbb + part$lbb, part$lb)
    shift <- sapply(attr(X, "lpi"), function(k) X[rows, k, drop = FALSE] %*% delta[k])
    fit$linear.predictors[rows, , drop = FALSE] - shift
  }, deleted, predicted)
  eta <- do.call(rbind, held)
  i <- groups$d
  original <- loglik(G$y[i], fit$linear.predictors[i, ], G$w[i])
  cv <- loglik(G$y[i], eta, G$w[i])
  # Approximate the directional derivatives of the independent dbeta
  # density along the actual deletion step. This avoids reusing the
  # packed predictor derivatives or the QNCV callback in the reference.
  base <- fit$linear.predictors[i, ]
  along <- function(t) loglik(G$y[i], base + t * (eta - base), G$w[i])
  h <- 0.02
  a <- along(-2 * h)
  b <- along(-h)
  c1 <- along(h)
  d <- along(2 * h)
  first <- (a - 8 * b + 8 * c1 - d) / (12 * h)
  second <- (-a + 16 * b - 30 * original + 16 * c1 - d) / (12 * h^2)
  list(eta = eta, score = -sum(original + gamma * (cv - original)),
       quadratic = -sum(original + gamma * (first + second / 2)))
}

setup_penalty <- getFromNamespace("Sl.setup", "mgcv")
reparameterise <- getFromNamespace("Sl.initial.repara", "mgcv")
fit_gam <- getFromNamespace("gam.fit5", "mgcv")
fam$qapprox <- FALSE
gamma <- 1.3
for (model in names(models)) {
  G <- gam(models[[model]], data = dat, weights = w, family = fam, fit = FALSE)
  Sl <- setup_penalty(G)
  X <- reparameterise(Sl, G$X, both.sides = FALSE)
  fit_at <- function(rho, deriv = 0L, method = "REML") {
    family <- fam
    family$qapprox <- method == "QNCV"
    cv <- method %in% c("NCV", "QNCV")
    fit_gam(
      X, G$y, rho, Sl, weights = G$w, offset = G$offset, family = family,
      scoreType = if (cv) "NCV" else "REML", deriv = deriv,
      control = gam.control(epsilon = 1e-12),
      gamma = if (cv) gamma else 1, nei = if (cv) groups
    )
  }

  # Away from the optimum, compare BFGS's first-order calculation with
  # Newton's second-order calculation at the same log smoothing parameters.
  rho <- rep(log(2), length(G$sp))
  bfgs <- fit_at(rho, 1L)
  newton <- fit_at(rho, 2L)
  expect_scaled_equal(bfgs$REML, newton$REML, 1e-10, info = model)
  expect_scaled_equal(bfgs$REML1, newton$REML1, 1e-8, info = model)

  cv <- fit_at(rho, 1L, "NCV")
  ref <- deletion_reference(newton, G, X, gamma)
  expect_scaled_equal(attr(cv$NCV, "eta.cv"), ref$eta, 1e-8, info = model)
  expect_scaled_equal(cv$NCV, ref$score, 1e-8, info = model)
  qcv <- fit_at(rho, 1L, "QNCV")
  expect_scaled_equal(attr(qcv$NCV, "eta.cv"), ref$eta, 1e-8, info = model)
  expect_scaled_equal(qcv$NCV, ref$quadratic, 1e-8, info = model)
  expect_true(abs(ref$score - ref$quadratic) > 1e-6, info = model)

  # Difference the direct solves independently of the NCV callback.
  h <- 0.005
  for (j in seq_along(rho)) {
    step <- numeric(length(rho))
    step[j] <- h
    lo <- fit_at(rho - step)
    hi <- fit_at(rho + step)
    label <- paste(model, "log smoothing parameter", j)
    expect_scaled_equal(bfgs$REML1[j], (hi$REML - lo$REML) / (2 * h),
                        5e-5, info = label)
    lower <- deletion_reference(lo, G, X, gamma)
    upper <- deletion_reference(hi, G, X, gamma)
    expect_scaled_equal(cv$NCV1[j], (upper$score - lower$score) / (2 * h),
                        1e-5, info = label)
    expect_scaled_equal(qcv$NCV1[j], (upper$quadratic - lower$quadratic) / (2 * h),
                        1e-5, info = label)
  }
}
