source("helpers.R", local = TRUE)

pmf <- getFromNamespace(".pig_logpmf", "inlaws")

# Independent integration in log mixing-variable coordinates.
for (mu in c(0.2, 3, 15)) {
  for (th in c(0.05, 0.5, 3)) {
    for (y in c(0, 1, 6, 30)) {
      integrand <- function(z) {
        x <- exp(z)
        exp(
          dpois(y, mu * x, log = TRUE) -
            0.5 * log(2 * pi * th) -
            0.5 * z -
            (x - 1)^2 / (2 * th * x)
        )
      }
      p <- integrate(integrand, -30, 20, rel.tol = 1e-10, abs.tol = 1e-14)$value
      expect_max_error(
        exp(pmf(y, mu, log(th))),
        p,
        tolerance = 1e-10,
        info = paste("th", th)
      )
    }
  }
}

# A scaled Bessel calculation is independent of the probability recurrence.
for (mu in c(0.1, 4, 80)) {
  for (th in c(0.02, 0.8, 10)) {
    y <- c(0:10, 50, 150)
    s <- sqrt(1 + 2 * mu * th)
    lp <- 0.5 *
      log(2 / (pi * th)) +
      y * log(mu) -
      (y - 0.5) * log(s) -
      lgamma(y + 1) -
      2 * mu / (1 + s) +
      log(besselK(s / th, y - 0.5, expon.scaled = TRUE))
    keep <- is.finite(lp)
    expect_max_error(
      pmf(y[keep], mu, log(th)),
      lp[keep],
      tolerance = 1e-7,
      info = paste("th", th)
    )
  }
}
for (th in c(0.01, 0.3, 2)) {
  y <- 0:3000
  p <- exp(pmf(y, 3, log(th)))
  expect_max_error(
    sum(p),
    1,
    tolerance = 1e-7,
    info = paste("th", th)
  )
  expect_max_error(
    sum(y * p),
    3,
    tolerance = 1e-7,
    info = paste("th", th)
  )
  expect_max_error(
    sum((y - 3)^2 * p),
    3 + th * 9,
    tolerance = 1e-7,
    info = paste("th", th)
  )
}
for (mu in c(0.01, 1, 50)) {
  expect_max_error(
    pmf(0:80, mu, log(1e-10)),
    dpois(0:80, mu, log = TRUE),
    tolerance = 1e-7
  )
}
f <- pig(0.6)
y <- 0:100
p <- exp(pmf(y, 3, log(0.6)))
expect_max_error(f$cdf(y, 3), cumsum(p), tolerance = 1e-7)
expect_max_error(f$cdf(y + 0.7, 3), cumsum(p), tolerance = 1e-7)
expect_max_error(f$cdf(y, 3, logp = TRUE), log(cumsum(p)), tolerance = 1e-7)
probs <- c(0.001, 0.1, 0.5, 0.9, 0.999)
q <- f$qf(probs, 3)
expect_true(all(f$cdf(q, 3) >= probs))
expect_true(all(f$cdf(q - 1, 3) < probs))
expect_identical(f$qf(c(0, 1), 3), c(0, Inf))
expect_true(all(f$qf(c(0, 0.5, 1), 0) == 0))
expect_identical(f$cdf(c(-Inf, -1, Inf), 3), c(0, 0, 1))
expect_identical(f$cdf(c(-1, 0, 1), 0), c(0, 1, 1))
expect_true(is.na(f$cdf(NA_real_, 3)))
expect_true(is.na(f$qf(0.5, NA_real_)))
expect_max_error(
  f$cdf(4, c(1, 2, 3)),
  vapply(1:3, function(m) f$cdf(4, m), numeric(1)),
  tolerance = 1e-7
)
expect_error(f$cdf(1:2, 1:3))
expect_error(f$qf(0.5, -1))
expect_error(f$cdf(1e+06, 3))
set.seed(91)
x <- f$rd(rep(4, 150000))
expect_max_error(mean(x), 4, tolerance = 0.015)
expect_max_error(var(x), 4 + 0.6 * 16, tolerance = 0.025)
set.seed(23)
x <- f$rd(rep(2, 20))
set.seed(23)
expect_max_error(x, f$rd(rep(2, 20), wt = 100, scale = 3), tolerance = 1e-7)
expect_true(all(f$rd(rep(0, 20)) == 0))
expect_length(f$rd(numeric()), 0)

expect_error(pig(1e+308)$cdf(1, 1e+308))
expect_error(pmf(0, 1e+308, log(1e+308)))
