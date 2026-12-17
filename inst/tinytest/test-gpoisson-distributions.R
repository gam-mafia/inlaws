source("helpers-gpoisson.R", local = TRUE)

# Constructor and invalid inputs.
expect_inherits(gpoisson(), "extended.family")
expect_true(gpoisson()$n.theta == 1L)
expect_true(gpoisson(2)$n.theta == 0L)
expect_length(gpoisson(1)$getTheta(), 0L)
expect_gp_equal(gpoisson()$getTheta(TRUE), 2)
expect_gp_equal(gpoisson(0)$getTheta(TRUE), 2)
expect_gp_equal(gpoisson(-3)$getTheta(TRUE), 3)
for (bad in list(NA_real_, Inf, -Inf, 0.5, -0.5, -1, c(1, 2), "2", numeric())) {
  expect_error(
    gpoisson(bad),
    "theta must",
    fixed = TRUE,
    info = paste("bad", paste(bad, collapse = ","))
  )
}
expect_error(gpoisson(link = "identity"), "log link", fixed = TRUE)

# Independent direct PMF, normalization, and exact GP-1 moments.
for (phi in c(1, 1 + 1e-7, 2, 10, 50)) {
  f <- gpoisson(phi)
  for (m in c(0.05, 1, 20, 500)) {
    case <- paste("dispersion", phi, "mean", m)
    y <- 0:100000
    p <- exp(ll(y, rep(m, length(y)), log(phi - 1)))
    expect_gp_equal(sum(p), 1, 1e-10, info = case)
    expect_gp_equal(sum(y * p), m, 1e-9, info = case)
    expect_gp_equal(sum((y - m)^2 * p), m * phi, 1e-8, info = case)
    j <- 0:25
    a <- m / sqrt(phi)
    b <- 1 - 1 / sqrt(phi)
    direct <- a * (a + b * j)^(j - 1) * exp(-a - b * j) / factorial(j)
    expect_gp_equal(
      exp(ll(j, rep(m, length(j)), log(phi - 1))),
      direct,
      1e-10,
      info = case
    )
    expect_gp_equal(f$cdf(j, m), cumsum(p)[j + 1], 1e-10, info = case)
    probs <- c(0.001, 0.1, 0.5, 0.9, 0.999)
    qs <- f$qf(probs, m)
    expect_true(all(f$cdf(qs, m) >= probs - 1e-13), info = case)
    expect_true(all(f$cdf(qs - 1, m) < probs + 1e-13), info = case)
    expect_gp_equal(
      f$cdf(j, m, logp = TRUE),
      log(f$cdf(j, m)),
      1e-10,
      info = case
    )
  }
}
f <- gpoisson(2)
expect_gp_equal(f$cdf(c(-Inf, -1, 0, 1, Inf), 0), c(0, 0, 1, 1, 1))
expect_gp_equal(f$qf(c(0, 0.1, 1), 0), c(0, 0, 0))
expect_gp_equal(f$qf(c(0, 1), 2), c(0, Inf))
expect_true(is.na(f$cdf(NA_real_, 1)))
expect_true(is.na(f$qf(NA_real_, 1)))
expect_true(is.nan(suppressWarnings(f$qf(-0.1, 2))))
expect_gp_equal(f$cdf(c(0.2, 1.9, 2.1), 2), f$cdf(0:2, 2))
expect_error(f$cdf(1, -1), "nonnegative", fixed = TRUE)
expect_error(f$qf(1:3 / 4, c(1, 2)), "equal lengths", fixed = TRUE)
expect_error(f$cdf(1e+06, 1), "million terms", fixed = TRUE)
expect_identical(f$qf(numeric(), 1), numeric())
# Underflow in an ordinary probability should not erase a finite log CDF.
expect_gp_equal(f$cdf(0, 2000, logp = TRUE), -2000 / sqrt(2))

# Independent branching simulation should recover the GP-1 moments.
set.seed(461)
for (phi in c(1, 1.01, 2, 10)) {
  z <- gpoisson(phi)$rd(rep(4, 60000))
  expect_true(all(z >= 0 & z == floor(z)), info = paste("phi", phi))
  expect_true(abs(mean(z) - 4) < 0.09, info = paste("phi", phi))
  expect_true(abs(var(z) / (4 * phi) - 1) < 0.06, info = paste("phi", phi))
}
