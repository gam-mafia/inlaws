source("helpers.R", local = TRUE)
source("helpers-extended-beta.R", local = TRUE)
jet <- getFromNamespace(".xb_derivatives", "inlaws")
y <- c(0, 0.02, 0.44, 0.99, 1, 0, 1, 0.3, 0.7)
wt <- c(0.8, 1, 1.7, 0.9, 2, 1, 1, 0.6, 0)
eta <- cbind(
  c(-1, -0.3, 0.5, 0.2, 0.8, 0.2, 0.2, 0.4, 1000),
  log(c(4, 2, 7, 6, 5, 170, 170, 9, 1)),
  log(c(0.34, 0.25, 0.08, 0.5, 0.4, 1e-10, 1e-10, 1e-20, 1))
)
live <- wt > 0
reference <- numeric(length(y))
reference[live] <- reference_ll(
  y[live],
  parameters(eta[live, , drop = FALSE])
) *
  wt[live]
full <- jet(y, eta, wt, order = 4L)
expect_reference_equal(full$l0, reference, tolerance = 1e-8)
expect_reference_equal(full$l, sum(reference), tolerance = 1e-8)
expect_reference_equal(
  full$l0[8L],
  0.6 * dbeta(y[8L], plogis(0.4) * 9, plogis(-0.4) * 9, log = TRUE),
  tolerance = 1e-8
)
expect_true(all(full$l0[6:7] < log(.Machine$double.xmin)))
expect_true(full$l0[9L] == 0)

# Compare the score to the independent likelihood and each higher tensor to
# finite differences of the preceding order. Cover every mixed derivative,

# both atoms, fractional and zero case weights, and the ordinary beta limit.
indices <- lapply(seq_len(4L), function(degree) {
  grid <- as.matrix(expand.grid(rep(list(1:3), degree)))
  keep <- if (degree == 1L) {
    rep(TRUE, nrow(grid))
  } else {
    rowSums(grid[, -1L, drop = FALSE] < grid[, -degree, drop = FALSE]) == 0L
  }
  grid <- grid[keep, , drop = FALSE]
  grid[do.call(order, as.data.frame(grid)), , drop = FALSE]
})
derivative_at <- function(eta, degree) {
  if (degree) {
    return(jet(y, eta, wt, order = degree)[[paste0("l", degree)]])
  }
  out <- numeric(length(y))
  out[live] <- wt[live] *
    reference_ll(y[live], parameters(eta[live, , drop = FALSE]))
  matrix(out, ncol = 1L)
}
key <- function(ind) apply(ind, 1L, paste, collapse = "")
for (degree in 0:3) {
  ind <- if (degree == 0L) matrix(integer(), nrow = 1L) else indices[[degree]]
  for (j in 1:3) {
    step <- matrix(0, nrow(eta), ncol(eta))
    h <- 1e-4
    step[, j] <- h
    d <- (derivative_at(eta - 2 * step, degree) -
      8 * derivative_at(eta - step, degree) +
      8 * derivative_at(eta + step, degree) -
      derivative_at(eta + 2 * step, degree)) /
      (12 * h)
    target <- t(apply(cbind(ind, j), 1L, sort))
    cols <- match(key(target), key(indices[[degree + 1L]]))
    expect_reference_equal(
      d,
      full[[paste0("l", degree + 1L)]][, cols, drop = FALSE],
      tolerance = 5e-6,
      info = paste("degree", degree, "j", j)
    )
  }
}

# Check complete moments independently by integrating the observed density.
params <- rbind(
  c(0.24, 3.2, 0.4),
  c(0.8, 8, 0.25),
  c(0.53, 16, 1e-4),
  c(0.25, 4, 0)
)
dg <- f$gratia_diagnostics(params, wt = 1, scale = 1, y = NULL, eta = NULL)
cut <- params[, 3L] / (1 + 2 * params[, 3L])
a <- params[, 1L] * params[, 2L]
b <- (1 - params[, 1L]) * params[, 2L]
p0 <- pbeta(cut, a, b)
p1 <- pbeta(cut, b, a)
expect_reference_equal(dg$cdf(0), p0, tolerance = 1e-8)
expect_reference_equal(dg$cdf(1), rep(1, nrow(params)), tolerance = 1e-8)
expect_reference_equal(dg$cdf_left(0), rep(0, nrow(params)), tolerance = 1e-8)
expect_reference_equal(dg$cdf_left(1), 1 - p1, tolerance = 1e-8)
expect_identical(dg$cdf_left(1, log_p = TRUE, lower_tail = FALSE)[4L], -Inf)
expect_reference_equal(
  dg$cdf_left(1, log_p = TRUE, lower_tail = FALSE)[1:3],
  pbeta(cut[1:3], b[1:3], a[1:3], log.p = TRUE),
  tolerance = 1e-8
)
for (i in seq_len(nrow(params))) {
  p <- params[i, , drop = FALSE]
  kappa <- p[1L, 3L]
  width <- 1 + 2 * kappa
  density <- function(x) dbeta((x + kappa) / width, a[i], b[i]) / width
  m <- p1[i] +
    integrate(function(x) x * density(x), 0, 1, rel.tol = 1e-10)$value
  v <- p0[i] *
    m^2 +
    p1[i] * (1 - m)^2 +
    integrate(function(x) (x - m)^2 * density(x), 0, 1, rel.tol = 1e-10)$value
  expect_reference_equal(
    dg$mean[i],
    m,
    tolerance = 1e-8,
    info = paste("index", i)
  )
  expect_reference_equal(
    dg$variance[i],
    v,
    tolerance = 1e-8,
    info = paste("index", i)
  )
}
prob <- c(0.005, 0.06, 0.4, 0.8)
reference_q <- pmin(
  1,
  pmax(0, (1 + 2 * params[, 3L]) * qbeta(prob, a, b) - params[, 3L])
)
expect_reference_equal(dg$qf(prob), reference_q, tolerance = 1e-8)
expect_reference_equal(
  dg$qf(log1p(-prob), log_p = TRUE, lower_tail = FALSE),
  reference_q,
  tolerance = 1e-8
)
expect_reference_equal(f$qf(prob, params), reference_q, tolerance = 1e-8)
rare <- f$gratia_diagnostics(cbind(0.55, 170, 1e-10))
rare_cut <- 1e-10 / (1 + 2e-10)
expect_reference_equal(
  rare$cdf(0, log_p = TRUE),
  pbeta(rare_cut, 93.5, 76.5, log.p = TRUE),
  tolerance = 1e-8
)
expect_reference_equal(
  rare$cdf_left(1, log_p = TRUE, lower_tail = FALSE),
  pbeta(rare_cut, 76.5, 93.5, log.p = TRUE),
  tolerance = 1e-8
)
rounded <- f$gratia_diagnostics(cbind(0.05, 800, 0.25))
expect_true(rounded$cdf(0) == 1)
expect_true(rounded$cdf_left(1) == 1)
expect_true(rounded$qf(1) == 1)
expect_true(rounded$qf(0, lower_tail = FALSE) == 1)
expect_true(rounded$qf(-Inf, log_p = TRUE) == 0)
expect_true(rounded$qf(0, log_p = TRUE) == 1)
mid <- c(0.1, 0.55, 0.91, 0.3)
expect_reference_equal(
  f$cdf(mid, params),
  pbeta((mid + params[, 3L]) / (1 + 2 * params[, 3L]), a, b),
  tolerance = 1e-8
)
expect_reference_equal(dg$cdf_left(mid), dg$cdf(mid), tolerance = 1e-8)
set.seed(47)
nsim <- 20000L
sim <- f$rd(params[rep(1L, nsim), , drop = FALSE])
expect_true(all(sim >= 0 & sim <= 1))
expect_reference_equal(
  c(mean(sim == 0), mean(sim == 1), mean(sim), var(sim)),
  c(p0[1L], p1[1L], dg$mean[1L], dg$variance[1L]),
  tolerance = 0.008
)

# Fit the full three-parameter model when two zeros and one one carry all
# endpoint information. Simulating independently makes the atom count explicit.
set.seed(56)
x <- runif(250)
ys <- draw(cbind(
  0.95 * sin(2 * pi * x),
  rep(log(3.7), length(x)),
  rep(log(0.018), length(x))
))
expect_true(sum(ys == 0) == 2L)
expect_true(sum(ys == 1) == 1L)
sparse <- gam(list(ys ~ s(x, k = 5), ~1, ~1), family = f, method = "REML")
expect_identical(sparse$outer.info$conv, "full convergence")
expect_true(all(is.finite(coef(sparse))))
expect_true(all(is.finite(fitted(sparse))))
expect_true(all(fitted(sparse)[, 3L] > 0))

# At large width W, logit(mu) = v/W and phi = p W^2 approach a
# normal measurement with mean 1/2 + v/4 and variance 1/(4p), censored
# at zero and one. Include both masses as well as an interior density.
width <- 1001
v <- c(-1, 0.6, 1)
location <- 0.5 + v / 4
sigma <- 0.25
limit_y <- c(0, 0.2, 1)
big <- cbind(v / width, log(4 * width^2), log((width - 1) / 2))
reference <- c(
  pnorm(0, location[1], sigma, log.p = TRUE),
  dnorm(limit_y[2], location[2], sigma, log = TRUE),
  pnorm(1, location[3], sigma, lower.tail = FALSE, log.p = TRUE)
)
part <- jet(limit_y, big, order = 2L)
law <- f$gratia_diagnostics(parameters(big), 1, 1, limit_y, big)
raw_moment <- function(k) vapply(location, function(m) {
  integrate(function(x) x^k * dnorm(x, m, sigma), 0, 1)$value +
    pnorm(1, m, sigma, lower.tail = FALSE)
}, numeric(1L))
first <- raw_moment(1L)
expect_reference_equal(part$l0, reference, tolerance = 1e-6)
expect_reference_equal(law$mean, first, tolerance = 1e-7)
expect_reference_equal(law$variance, raw_moment(2L) - first^2, tolerance = 1e-7)

# At higher precision a direct subtraction of nearly equal log probabilities
# caused quadrature to reject finite masses when derivatives were requested.
for (u in c(1e4, 1e5)) {
  width <- 1 + 2 * u
  v <- c(0, 1, -1)
  eta <- cbind(v / width, log(4 * width^2), log(u))
  observed <- c(0, 0, 1)
  z <- c(-2, -3, -3)
  for (order in 1:4) {
    part <- jet(observed, eta, order = order)
    expect_true(all(is.finite(unlist(part))))
    expect_reference_equal(part$l0, pnorm(z, log.p = TRUE), tolerance = 1e-7)
    expect_reference_equal(part$l1[, 1] / width,
                           c(-1, -1, 1) * dnorm(z) / pnorm(z), tolerance = 1e-6)
  }
}
