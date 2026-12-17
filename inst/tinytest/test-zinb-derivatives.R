source("helpers.R", local = TRUE)
source("helpers-zinb.R", local = TRUE)

log_jet <- getFromNamespace(".zinb_logjet", "inlaws")
nb_jet <- getFromNamespace(".zinb_nbjet", "inlaws")
spec <- getFromNamespace(".zinb_jet_spec", "inlaws")(4L)

# With an enormous positive component logit, a zero comes from the negative
# binomial. The opposite limit assigns probability one to that zero.
eta <- cbind(0, c(1e20, -1e20), log(2))
limit <- log_jet(c(0, 0), eta, FALSE, 4L)
positive <- nb_jet(0, 0, log(2), spec)
expect_equal(limit$l0, c(dnbinom(0, mu = 1, size = 2, log = TRUE), 0))
expect_equal(limit$l1[1, 1], -2 / 3)
expect_true(all(is.finite(unlist(limit))))
expect_equal(limit$l0[1], positive[1, 1])

# A packed column records how often each of the three predictors was
# differentiated. Add one derivative to identify the next column, checking
# all possible paths through mixed derivatives of order two to four.
packed <- lapply(1:4, function(order) {
  indices <- which(rowSums(spec$a) == order)
  powers <- spec$a[indices, , drop = FALSE]
  powers[base::order(-powers[, 1], -powers[, 2]), , drop = FALSE]
})
grid <- expand.grid(
  y = c(0, 1, 7, 51, 1000),
  log_mu = c(-18, -4, 1, 4),
  logit = c(-30, -2, 1, 30),
  log_theta = c(-3, 1, 8, 23)
)
eta <- as.matrix(grid[, -1])
step <- 1e-4
for (name in names(zinb_families)) {
  hurdle <- name == "hurdle"
  derivatives <- log_jet(grid$y, eta, hurdle, 4)
  for (j in 1:3) {
    label <- paste(name, colnames(eta)[j])
    plus <- eta
    minus <- eta
    plus[, j] <- plus[, j] + step
    minus[, j] <- minus[, j] - step
    upper <- log_jet(grid$y, plus, hurdle, 3)
    lower <- log_jet(grid$y, minus, hurdle, 3)
    expect_scaled_equal(
      derivatives$l1[, j], (upper$l0 - lower$l0) / (2 * step),
      2e-5, info = label
    )
    for (r in 1:3) {
      for (k in seq_len(nrow(packed[[r]]))) {
        powers <- packed[[r]][k, ]
        powers[j] <- powers[j] + 1
        column <- which(apply(packed[[r + 1]], 1, function(x) all(x == powers)))
        expected <- (upper[[r + 1]][, k] - lower[[r + 1]][, k]) / (2 * step)
        expect_scaled_equal(
          derivatives[[r + 2]][, column], expected, 2e-5,
          info = paste(label, "partial", paste(powers, collapse = ","))
        )
      }
    }
  }

  # The hurdle probability factors out of the positive count likelihood.
  # All partials mixing its logit with either count parameter vanish.
  if (hurdle) {
    for (r in 2:4) {
      mixed <- packed[[r]][, 2] > 0 & packed[[r]][, 2] < r
      expect_true(
        all(derivatives[[r + 1]][, mixed] == 0),
        info = paste("Hurdle mixed partials of order", r)
      )
    }
  }
}

# A tiny positive count mean places nearly all conditional mass at one.
# Both the first and second derivatives must retain a small negative term.
tiny <- log_jet(1, matrix(c(-35, 0, 1), 1), TRUE, 4)
expect_true(tiny$l1[1, 1] < 0)
expect_true(tiny$l2[1, 1] < 0)
expect_scaled_equal(tiny$l1[1, 1] / exp(-35), -(1 + exp(-1)) / 2, 1e-6)

# Both truncation series must join continuously at their switch points.
for (mu in c(0.01, expm1(0.1))) {
  plus <- matrix(c(log(mu) + 1e-8, 0.4, 0), 1)
  minus <- matrix(c(log(mu) - 1e-8, 0.4, 0), 1)
  upper <- log_jet(2, plus, TRUE, 4)
  lower <- log_jet(2, minus, TRUE, 4)
  for (k in seq_along(upper)) {
    expect_scaled_equal(
      upper[[k]], lower[[k]], 1e-6,
      info = paste("Truncation at mu", mu, "order", k - 1)
    )
  }
}

# Coefficients and smoothing directions -----------------------------------

differentiate <- function(f, x, j, h = 1e-4) {
  step <- numeric(length(x))
  step[j] <- h
  (f(x - 2 * step) - 8 * f(x - step) +
    8 * f(x + step) - f(x + 2 * step)) / (12 * h)
}

# In the shared design the second coefficient contributes to both the mean
# and probability. Unequal case weights and offsets affect every score.
set.seed(130)
for (name in names(zinb_families)) {
  for (shared in c(FALSE, TRUE)) {
    family <- zinb_families[[name]]()
    label <- paste(name, "shared coefficient", shared)
    n <- 12
    design <- cbind(1, seq(-1, 1, length.out = n), 1, runif(n), 1, rnorm(n))
    columns <- list(1:2, if (shared) 2:4 else 3:4, 5:6)
    attr(design, "lpi") <- columns
    beta <- c(1, 0.2, 0.5, -0.1, 0.7, 0.1)
    y <- rep(c(0, 1, 4, 10), 3)
    weights <- c(0, 0.4, rep(1, 5), rep(2, 5))
    offsets <- replicate(3, runif(n, -0.2, 0.2), simplify = FALSE)
    likelihood <- function(b, deriv = 1, ...) {
      family$ll(
        y, design, b, weights, family, offset = offsets, deriv = deriv, ...
      )
    }
    baseline <- likelihood(beta)
    for (j in seq_along(beta)) {
      expect_scaled_equal(
        baseline$lb[j], differentiate(function(b) likelihood(b, 0)$l, beta, j),
        2e-5, info = paste(label, "score", j)
      )
      expect_scaled_equal(
        baseline$lbb[, j], differentiate(function(b) likelihood(b)$lb, beta, j),
        2e-5, info = paste(label, "Hessian column", j)
      )
    }

    # The first derivatives of the Hessian can be returned as matrices
    # or as traces against V. Difference the same Hessian to check both.
    directions <- matrix(rnorm(12), 6, 2)
    second <- matrix(rnorm(18), 6, 3)
    V <- crossprod(matrix(rnorm(36), 6)) + diag(6)
    R <- chol(solve(V), pivot = TRUE)
    full <- likelihood(
      beta, 4, d1b = directions, d2b = second, fh = R, D = rep(1, 6)
    )
    contracted <- likelihood(beta, 2, d1b = directions, fh = V)
    for (j in 1:2) {
      hessian <- function(a) likelihood(beta + a * directions[, j])$lbb
      change <- differentiate(hessian, 0, 1)
      expect_scaled_equal(
        full$d1H[[j]], change, 2e-5, info = paste(label, "direction", j)
      )
      expect_scaled_equal(
        contracted$d1H[j], sum(V * change), 2e-5,
        info = paste(label, "trace", j)
      )
    }

    # Each second derivative has two contributions. Differentiate the
    # first change and add the curvature of the coefficient path itself.
    pair <- 0L
    for (j in 1:2) {
      for (k in j:2) {
        pair <- pair + 1L
        first_change <- function(a) {
          likelihood(beta + a * directions[, k], 3, d1b = directions)$d1H[[j]]
        }
        curvature <- function(a) likelihood(beta + a * second[, pair])$lbb
        change <- differentiate(first_change, 0, 1) +
          differentiate(curvature, 0, 1)
        expect_scaled_equal(
          full$trHid2H[pair], sum(V * change), 2e-5,
          info = paste(label, "second trace", j, k)
        )
      }
    }

    # Isolate each score by zeroing all other weights. Their cross-product
    # is the sandwich contribution, including any shared coefficient.
    scores <- t(vapply(seq_len(n), function(i) {
      weight <- numeric(n)
      weight[i] <- weights[i]
      family$ll(y, design, beta, weight, family, offset = offsets, deriv = 1)$lb
    }, numeric(6)))
    expect_scaled_equal(
      family$sandwich(y, design, beta, weights, family, offsets),
      crossprod(scores), 2e-5, info = label
    )

    # Supplied predictors include offsets. An overflowing predictor on the
    # first row is harmless because its case weight is zero.
    eta <- vapply(1:3, function(j) {
      cols <- columns[[j]]
      drop(design[, cols, drop = FALSE] %*% beta[cols]) + offsets[[j]]
    }, numeric(n))
    supplied <- family$ll(y, design, beta, weights, family, eta = eta)
    expect_scaled_equal(baseline$l, supplied$l, 2e-5, info = label)
    eta[1, ] <- Inf
    ignored <- family$ll(y, design, beta, weights, family, eta = eta)
    expect_scaled_equal(baseline$l, ignored$l, 2e-5, info = label)
  }
}
