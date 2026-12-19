source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

# A large count near the minimum of the fitted mean gives a negative
# contribution to the observed information when phi = 1.7.
set.seed(8)
dat <- data.frame(x = runif(120))
signal <- sin(6 * dat$x)
dat$y <- rpois(nrow(dat), exp(0.65 + signal))
dat$y[which.min(signal)] <- 8L

check_deletions <- function(method, phi, paired) {
  label <- paste(method, "phi", phi, if (paired) "pairs" else "leave-one-out")
  rows <- seq_len(nrow(dat))
  groups <- matrix(rows, nrow = if (paired) 2L else 1L)
  nei <- NULL
  if (paired) {
    ends <- groups[2L, ]
    nei <- list(a = rows, ma = ends, d = rows, md = ends, jackknife = FALSE)
  }
  fit <- function(neighbours, sp = NULL) {
    gam(y ~ s(x, k = 5), data = dat, family = gpoisson(phi),
        method = method, nei = neighbours, sp = sp)
  }
  b <- fit(nei)
  expect_identical(b$method, method, info = label)
  expect_identical(b$outer.info$conv, "full convergence", info = label)

  # Differentiate log(a) + (y - 1) log(z) - z with respect to log(mu).
  # The signed curvature matters when deleting an observation from H.
  a <- fitted(b) / sqrt(phi)
  z <- a + (1 - 1 / sqrt(phi)) * dat$y
  score <- 1 + (dat$y - 1) * a / z - a
  curvature <- a - (dat$y - 1) * a * (z - a) / z^2
  expect_identical(any(curvature < 0), phi > 1, info = label)

  # Solve the one-step system directly for each fold, bypassing mgcv's
  # Cholesky updates. Keep the smoothing penalty in every reduced fit.
  X <- model.matrix(b)
  sm <- b$smooth[[1L]]
  idx <- sm$first.para:sm$last.para
  H <- crossprod(X, curvature * X)
  H[idx, idx] <- H[idx, idx] + b$sp * sm$S[[1L]]
  held <- b$linear.predictors
  for (j in seq_len(ncol(groups))) {
    i <- groups[, j]
    Xi <- X[i, , drop = FALSE]
    reduced <- H - crossprod(Xi, curvature[i] * Xi)
    delta <- solve(reduced, crossprod(Xi, score[i]))
    held[i] <- held[i] - drop(Xi %*% delta)
  }
  expect_scaled_equal(attr(b$gcv.ubre, "eta.cv"), held, 1e-7, info = label)

  # Perturb log(sp), refitting the coefficients at each fixed penalty.
  objective <- function(h) as.numeric(fit(nei, unname(b$sp) * exp(h))$gcv.ubre)
  h <- 1e-4
  gradient <- (objective(h) - objective(-h)) / (2 * h)
  expect_scaled_equal(b$outer.info$grad, gradient, 1e-6, info = label)

  if (paired) {
    # Swap the order of deletions within each pair, keeping predictions fixed.
    nei$a <- as.vector(groups[2:1, ])
    swapped <- fit(nei)
    expect_scaled_equal(swapped$sp, b$sp, 1e-6, info = label)
    expect_scaled_equal(swapped$gcv.ubre, b$gcv.ubre, 1e-8, info = label)
    expect_scaled_equal(
      attr(swapped$gcv.ubre, "eta.cv"), held, 1e-6, info = label
    )
  }
}

version <- packageVersion("mgcv")
for (method in c("NCV", "QNCV")) {
  if (version == "1.9.4") {
    # This build has an independent restriction even at the Poisson boundary.
    expect_error(check_deletions(method, 1, paired = TRUE), "mgcv 1.9-4")
  } else {
    check_deletions(method, 1, paired = TRUE)
  }
  if (version >= "1.9.6") {
    check_deletions(method, 1.7, paired = FALSE)
    # Add the paired case at phi = 1.7 once Rncv handles the signed
    # curvature of every deletion in a neighbourhood.
  }
}
