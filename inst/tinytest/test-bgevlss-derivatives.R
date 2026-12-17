source("helpers.R", local = TRUE)

f <- bgevlss()
eval_density <- getFromNamespace(".bgev_eval", "inlaws")
eta <- c(0.6, log(1.3), log(0.27))
v <- function(p) -log(-log(p))
gev_q <- function(p, e) {
  xi <- exp(e[3L])
  e[1L] +
    exp(e[2L]) *
      expm1(xi * (v(p) - v(0.5))) /
      (exp(xi * (v(0.25) - v(0.5))) * expm1(xi * (v(0.75) - v(0.25))))
}
jet <- function(y, eta, order) eval_density(y, matrix(eta, 1), order, f$spec)


# At ordinary left, blend and right points, check all mixed derivatives by
# differentiating the preceding Taylor order with a five-point stencil.
# Also differentiate the CDF in y to check the likelihood's density.
pars <- matrix(c(eta[1], exp(eta[2:3])), 1)
for (y in gev_q(c(0.02, 0.09, 0.15, 0.4, 0.99), eta)) {
  h <- 1e-5
  dd <- (f$cdf(y + h, pars) - f$cdf(y - h, pars)) / (2 * h)
  expect_reference_equal(
    exp(jet(y, eta, 0)$ell),
    dd,
    tolerance = 2e-09,
    info = paste("response", y)
  )
  full <- jet(y, eta, 4L)
  for (order in 0:3) {
    powers <- jet(y, eta, order)$powers
    for (k in 1:3) {
      step <- numeric(3)
      step[k] <- 2e-5
      fd <- (jet(y, eta - 2 * step, order)$ell -
        8 * jet(y, eta - step, order)$ell +
        8 * jet(y, eta + step, order)$ell -
        jet(y, eta + 2 * step, order)$ell) /
        (12 * step[k])
      degree <- powers
      degree[, k] <- degree[, k] + 1L
      ix <- match(
        apply(degree, 1L, paste, collapse = ""),
        apply(full$powers, 1L, paste, collapse = "")
      )
      expect_reference_equal(
        fd,
        full$ell[, ix] * degree[, k],
        tolerance = 1e-7,
        info = paste("order", order, "k", k)
      )
    }
  }
}

# The two joins move with all three predictors. At each boundary, approach
# from both branches along each predictor and compare the full fourth-order
# Taylor jets with the boundary value. Also difference the third-order jets
# across the boundary to verify the fourth-order terms at the join.
for (p in c(0.05, 0.20)) {
  y <- gev_q(p, eta)
  expect_reference_equal(
    f$cdf(y, pars),
    p,
    tolerance = 1e-13,
    info = paste("probability", p)
  )
  at <- jet(y, eta, 4L)
  for (k in 1:3) {
    step <- numeric(3)
    step[k] <- 1e-6
    minus <- jet(y, eta - step, 4L)$ell
    plus <- jet(y, eta + step, 4L)$ell
    expect_reference_equal(
      2 * jet(y, eta - step / 2, 4L)$ell - minus,
      at$ell,
      tolerance = 2e-06,
      info = paste("index", k)
    )
    expect_reference_equal(
      2 * jet(y, eta + step / 2, 4L)$ell - plus,
      at$ell,
      tolerance = 2e-06,
      info = paste("index", k)
    )
    lo <- jet(y, eta - step, 3L)
    hi <- jet(y, eta + step, 3L)
    degree <- lo$powers
    degree[, k] <- degree[, k] + 1L
    ix <- match(
      apply(degree, 1L, paste, collapse = ""),
      apply(at$powers, 1L, paste, collapse = "")
    )
    half <- jet(y, eta + step / 2, 3L)$ell - jet(y, eta - step / 2, 3L)$ell
    fd <- (2 * half - (hi$ell - lo$ell) / 2) / step[k]
    expect_reference_equal(
      fd,
      at$ell[, ix] * degree[, k],
      tolerance = 2e-06,
      info = paste("index", k)
    )
  }
}

# The log-shape derivatives vanish continuously as xi tends to zero.
# Location and spread derivatives remain those of the Gumbel likelihood.
y <- gev_q(c(0.015, 0.1, 0.4, 0.95), c(eta[1:2], log(1e-10)))
small <- eval_density(
  y,
  cbind(eta[1], eta[2], rep(log(1e-10), length(y))),
  4L,
  f$spec
)
gumbel <- eval_density(
  y,
  cbind(eta[1], eta[2], rep(-Inf, length(y))),
  4L,
  f$spec
)
sigma <- exp(eta[2]) / (v(0.75) - v(0.25))
z <- (y - eta[1]) / sigma + v(0.5)
expect_reference_equal(
  gumbel$ell[, 1L],
  -z - exp(-z) - log(sigma),
  tolerance = 2e-14
)
expect_reference_equal(small$ell, gumbel$ell, tolerance = 8e-08)
expect_true(any(small$ell[, small$powers[, 3L] > 0] != 0))
