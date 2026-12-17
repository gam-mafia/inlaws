# Non-unit weights and variable trial totals exercise both count
# likelihoods and grouped proportions. Logits are relative to category a.
probabilities <- function(eta) {
  numerators <- exp(cbind(0, eta))
  numerators / rowSums(numerators)
}

log_mass <- function(y, p) {
  vapply(
    seq_len(nrow(y)),
    function(i) {
      stats::dmultinom(y[i, ], prob = p[i, ], log = TRUE)
    },
    numeric(1)
  )
}

set.seed(814)
n <- 180L
dat <- data.frame(
  x = runif(n),
  z = runif(n),
  o = runif(n, -0.4, 0.4),
  w = rep(c(0.5, 2, 1, 1.5), length.out = n)
)
dat$w[7L] <- 0
total <- c(1L, sample(3:30, n - 1L, replace = TRUE))
truth <- cbind(
  1.5 * sin(2 * pi * dat$x) + dat$o,
  1.4 * cos(2 * pi * dat$z) - dat$o / 2
)
p <- probabilities(truth)
dat$y <- t(vapply(
  seq_len(n),
  function(i) {
    drop(stats::rmultinom(1L, total[i], p[i, ]))
  },
  integer(3)
))
colnames(dat$y) <- c("a", "b", "c")

# Free smoothing parameters and formula offsets in both predictors.
form <- list(y ~ s(x, k = 6) + offset(o), ~ s(z, k = 6) + offset(-o / 2))

# The two-category reduction uses the same totals and first offset.
success <- stats::rbinom(n, total, stats::plogis(1.4 * dat$x + dat$o))
dat$y2 <- cbind(failure = total - success, success = success)

# NCV and QNCV score complete count rows. Use reordered neighbourhoods
# and joint deletions, then independently compute both held-out criteria.
rows <- rev(seq_len(n))
dropped <- lapply(rows, function(i) if (i %% 7L == 0L) c(i - 1L, i) else i)
nei <- list(
  a = unlist(dropped),
  ma = cumsum(lengths(dropped)),
  d = rows,
  md = seq_len(n),
  jackknife = FALSE
)
gamma <- 1.15

# NCV evaluates the log mass directly. QNCV uses its quadratic
# expansion around the full-data logits for each held-out row.
expect_cv_score <- function(fit, method) {
  held_out <- attr(fit$NCV, "eta.cv")
  full <- predict(fit, type = "link")[rows, , drop = FALSE]
  counts <- dat$y[rows, , drop = FALSE]
  p0 <- probabilities(full)
  full_log_mass <- log_mass(counts, p0)
  expect_identical(dim(held_out), dim(full), info = method)
  expect_true(max(abs(held_out - full)) > 0.001, info = method)
  if (method == "NCV") {
    cv_log_mass <- log_mass(counts, probabilities(held_out))
    score <- gamma * cv_log_mass + (1 - gamma) * full_log_mass
  } else {
    change <- cbind(0, held_out - full)
    mean_change <- rowSums(p0 * change)
    linear_change <- rowSums(counts * change) - total[rows] * mean_change
    quadratic_change <- -total[rows] * rowSums(p0 * (change - mean_change)^2)
    score <- full_log_mass + gamma * (linear_change + quadratic_change / 2)
  }
  expect_numeric_equal(
    fit$NCV,
    -sum(dat$w[rows] * score),
    tolerance = 1e-7,
    info = method
  )
}
