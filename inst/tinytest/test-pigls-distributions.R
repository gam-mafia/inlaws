source("helpers.R", local = TRUE)

# A different dispersion in every row exposes accidental recycling.
# Compare the vectorised distribution functions with scalar evaluations.
f <- pigls()
pars <- cbind(c(0.1, 1, 3, 10), c(0.02, 0.5, 1, 3))
y <- c(0, 1, 4, 15)
pmf <- getFromNamespace(".pig_logpmf", "inlaws")
sat <- getFromNamespace(".pig_saturated", "inlaws")
expect_scaled_equal(
  pmf(y, pars[, 1], log(pars[, 2])),
  vapply(1:4, function(i) pmf(y[i], pars[i, 1], log(pars[i, 2])), numeric(1)),
  tolerance = 1e-8
)
expect_scaled_equal(
  sat(y, log(pars[, 2])),
  do.call(rbind, lapply(1:4, function(i) sat(y[i], log(pars[i, 2])))),
  tolerance = 1e-8
)
for (logp in c(FALSE, TRUE)) {
  expect_scaled_equal(
    f$cdf(y, pars, logp = logp),
    vapply(
      1:4,
      function(i) pig(pars[i, 2])$cdf(y[i], pars[i, 1], logp = logp),
      numeric(1)
    ),
    tolerance = 1e-8
  )
}
for (p in list(0.7, c(0.1, 0.2, 0.8, 0.95))) {
  q <- f$qf(p, pars)
  expect_scaled_equal(
    q,
    vapply(
      1:4,
      function(i) pig(pars[i, 2])$qf(rep_len(p, 4)[i], pars[i, 1]),
      numeric(1)
    ),
    tolerance = 1e-8
  )
  expect_true(all(f$cdf(q, pars) >= p))
  expect_true(all(f$cdf(q - 1, pars) < p))
}
expect_scaled_equal(
  f$cdf(3, pars),
  vapply(1:4, function(i) pig(pars[i, 2])$cdf(3, pars[i, 1]), numeric(1)),
  tolerance = 1e-8
)
expect_scaled_equal(
  f$qf(c(0.1, 0.5, 0.9), pars[2, , drop = FALSE]),
  pig(pars[2, 2])$qf(c(0.1, 0.5, 0.9), pars[2, 1]),
  tolerance = 1e-8
)
expect_true(f$qf(1, pars[1, , drop = FALSE]) == Inf)
expect_true(f$qf(0, pars[1, , drop = FALSE]) == 0)
expect_true(f$qf(1, cbind(0, 1)) == 0)
expect_true(f$cdf(0, cbind(0, 1)) == 1)
expect_true(is.na(f$cdf(1, cbind(2, NA_real_))))
expect_true(is.na(f$rd(cbind(NA_real_, 1))))
set.seed(7)
a <- f$rd(pars)
set.seed(7)
b <- getFromNamespace(".pig_random", "inlaws")(pars[, 1], log(pars[, 2]))
expect_scaled_equal(a, b, tolerance = 1e-8)

# Distinct row-specific dispersions reproduce their analytic moments.
set.seed(137)
large <- pars[rep(1:4, each = 60000), ]
draws <- f$rd(large)
for (i in 1:4) {
  z <- draws[seq_len(60000) + (i - 1) * 60000]
  expect_scaled_equal(
    mean(z),
    pars[i, 1],
    tolerance = 0.03,
    info = paste("index", i)
  )
  expect_scaled_equal(
    var(z),
    pars[i, 1] + pars[i, 2] * pars[i, 1]^2,
    tolerance = 0.065,
    info = paste("index", i)
  )
}
expect_error(f$cdf(1, c(2, 1)))
expect_error(f$qf(0.5, cbind(1, -1)))
expect_error(f$rd(cbind(-1, 1)))
expect_error(f$cdf(1:3, pars))
expect_length(f$rd(matrix(numeric(), 0, 2)), 0)
expect_length(f$cdf(1, matrix(numeric(), 0, 2)), 0)
