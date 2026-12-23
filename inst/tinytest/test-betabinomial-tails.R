source("helpers.R", local = TRUE)

bb <- function(m, p, phi) {
  beta_binomial()$gratia_diagnostics(
    cbind(rep_len(p, length(m)), rep_len(phi, length(m))),
    1, 1, cbind(0, m), NULL
  )
}

# A tiny upper probability rounds away when subtracted from one.
# Sum independent log masses on the short tail to locate the first crossing.
d <- bb(100, 0.1, 100)
k <- 74:100
mass <- exp(lchoose(100, k) + lbeta(k + 10, 190 - k) - lbeta(10, 90))
above <- log(sum(mass[-1L]))
at_least <- log(sum(mass))
expect_true(above < -50 && at_least > -50)
expect_numeric_equal(d$cdf(74, log_p = TRUE, lower_tail = FALSE), above, 1e-11)
expect_numeric_equal(d$cdf_left(74, log_p = TRUE, lower_tail = FALSE),
                     at_least, 1e-11)
expect_equal(d$qf(-50, log_p = TRUE, lower_tail = FALSE), 74)
expect_equal(d$qf(exp(-50), lower_tail = FALSE), 74)
expect_equal(d$qf(log1p(-exp(-50)), log_p = TRUE), 74)

# The first Dirichlet-multinomial count has the same beta-binomial law.
eta <- cbind(qlogis(0.9), log(100))
dm <- dirmult()$gratia_diagnostics(eta, 1, 1, cbind(10, 90), eta)
expect_numeric_equal(dm$cdf(cbind(74, 26), log_p = TRUE, lower_tail = FALSE)[1, 1],
                     above, 1e-11)

# Shapes (1, 1) give uniform mass. Include exact jumps in both directions
# and check that the quantile selects the leftmost admissible count.
k <- 0:7
d <- bb(rep(7, length(k)), 0.5, 2)
for (lower in c(TRUE, FALSE)) {
  p <- if (lower) (k + 1) / 8 else (7 - k) / 8
  expect_equal(d$qf(p, lower_tail = lower), as.numeric(k))
  expect_equal(d$qf(log(p), log_p = TRUE, lower_tail = lower), as.numeric(k))
  expect_equal(d$qf(if (lower) 0 else 1, lower_tail = lower), rep(0, 8))
}
# Non-binary fractions challenge both endpoint masses and the smaller
# tail obtained by complementing an ordinary probability near one.
for (m in c(99, 999, 9999, 99999, 999999)) {
  k <- c(0:4, (m - 4):m)
  d <- bb(rep(m, length(k)), 0.5, 2)
  for (lower in c(TRUE, FALSE)) {
    p <- if (lower) (k + 1) / (m + 1) else (m - k) / (m + 1)
    expect_equal(d$qf(p, lower_tail = lower), k)
    lp <- d$cdf(k, log_p = TRUE, lower_tail = lower)
    expect_equal(d$qf(lp, log_p = TRUE, lower_tail = lower), k)
    expect_equal(d$qf(exp(lp), lower_tail = lower), k)
  }
}
m <- c(0, 1, 5, 20, 79, 101)
d <- bb(m, 0.5, 7)
expect_equal(d$qf(0.5), floor(m / 2))
expect_equal(d$qf(log(0.5), log_p = TRUE, lower_tail = FALSE), floor(m / 2))
point <- bb(c(8, 8, 0), c(0, 1, 0.3), 5)
expect_equal(point$qf(0.5), c(0, 8, 0))
expect_equal(point$cdf(0), c(1, 0, 1))

# At one trial both margins are Bernoulli even if plogis(40) rounds to 1.
eta <- cbind(40, log(5))
counts <- cbind(0, 1)
d <- beta_binomial()$gratia_diagnostics(cbind(plogis(40), 5), 1, 1, counts, eta)
dm <- dirmult(1)$gratia_diagnostics(eta, 1, 1, counts, eta)
dir <- dirichlet()$gratia_diagnostics(eta, 1, 1, NULL, eta)
expected <- plogis(-40, log.p = TRUE)
expect_numeric_equal(d$cdf(0, TRUE), expected, 1e-12)
expect_numeric_equal(log(d$variance), expected, 1e-12)
expect_numeric_equal(dm$cdf(cbind(0, 0), TRUE)[1, 2], expected, 1e-12)
expect_numeric_equal(log(dm$variance), rep(expected, 2), 1e-12)
expect_numeric_equal(log(dir$variance), rep(expected - log(6), 2), 1e-12)

# With shapes (1, b) the zero mass telescopes to b / (b + m).
# Compare both the fitting kernel and the diagnostic factory. Along
# logit(mu) = -log(b), log(phi) = log(1+b), the derivative with respect
# to log(b) is m/(m+b).
kernel <- getFromNamespace(".bb_derivatives", "inlaws")
m <- c(1e15, 2^53)
b <- c(1999, 999999)
eta <- cbind(-log(b), log1p(b))
ll <- kernel(c(0, 0), m, eta)
expected <- log(b / (b + m))
expect_numeric_equal(ll$l0, expected, 1e-9)
expect_numeric_equal(-ll$l1[, 1] + b / (1 + b) * ll$l1[, 2], m / (m + b), 1e-6)
expect_numeric_equal(bb(m, 1 / (1 + b), 1 + b)$cdf(0, TRUE), expected, 1e-9)
uniform <- kernel(m / 2, m, cbind(c(0, 0), log(2)))
expect_numeric_equal(uniform$l0, -log(m + 1), 1e-9)

# The uncentred shape scores must also propagate to every mixed partial.
m <- rep(c(1025, 1e4, 1e9), each = 5)
y <- round(m * rep(c(0, 0.01, 0.5, 0.75, 1), 3))
eta <- cbind(rep(c(-3, -0.25, 0, 0.5, 2), 3), log(rep(c(3, 10, 2, 1.1, 8), 3)))
ll <- kernel(y, m, eta)
for (i in 1:2) {
  h <- matrix(0, length(y), 2)
  h[, i] <- 1e-4
  upper <- kernel(y, m, eta + h)
  lower <- kernel(y, m, eta - h)
  for (j in 1:4) {
    approx <- (upper[[j]] - lower[[j]]) / 2e-4
    exact <- ll[[j + 1L]][, i + seq_len(j) - 1L]
    expect_true(max(abs(approx - exact) / (1 + abs(exact))) < 1e-5)
  }
}

# A few endpoint terms suffice even when the total exceeds integer range.
m <- 4e9
d <- bb(m, 0.5, 2)
expect_numeric_equal(d$cdf(2, log_p = TRUE), log(3 / (m + 1)), 1e-10)
expect_numeric_equal(d$cdf(m - 3, log_p = TRUE, lower_tail = FALSE),
                     log(3 / (m + 1)), 1e-10)
expect_equal(d$qf(2.5 / (m + 1)), 2)
expect_true(d$qf(2.5 / (m + 1), lower_tail = FALSE) == m - 2)
expect_error(bb(m, 0.3, 10)$cdf(m / 2), "one million")
expect_error(bb(2^54, 0.3, 10), "trial totals")
expect_numeric_equal(bb(m, 0.25, 4)$cdf(0, log_p = TRUE),
                     log(3 / (m + 3)), 1e-10)
