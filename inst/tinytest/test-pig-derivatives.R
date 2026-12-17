source("helpers.R", local = TRUE)

diff5 <- function(f, x, j, h = 1e-4) {
  e <- numeric(length(x))
  e[j] <- h
  (f(x - 2 * e) - 8 * f(x - e) + 8 * f(x + e) - f(x + 2 * e)) / (12 * h)
}
jet <- getFromNamespace(".pig_lljet", "inlaws")
pmf <- getFromNamespace(".pig_logpmf", "inlaws")
saturated <- getFromNamespace(".pig_saturated", "inlaws")
idx <- getFromNamespace(".pig_index", "inlaws")
col <- function(p, q) (p + q) * (p + q + 1) / 2 + q + 1

# Use a relative perturbation of the mean and an additive perturbation of
# log dispersion. Each evaluation returns the entire derivative array for

# all 48 cases. Reuse it for every partial that needs that direction.
grid <- expand.grid(
  y = c(0, 1, 5, 40),
  mu = c(0.03, 2, 30),
  t = log(c(1e-8, 0.03, 1, 20))
)
evaluate <- function(step) {
  jet(grid$y, grid$mu * step[1], grid$t + step[2])
}
centre <- c(1, 0)
derivatives <- evaluate(centre)
differences <- list(diff5(evaluate, centre, 1), diff5(evaluate, centre, 2))
reference <- pmf(grid$y, grid$mu, grid$t)
for (i in seq_len(nrow(grid))) {
  row <- grid[i, ]
  label <- sprintf("count %d, mean %g, log dispersion %g", row$y, row$mu, row$t)
  expect_max_error(derivatives[i, 1], reference[i], 1e-10, info = label)
  for (k in 2:15) {
    # Column (p, q) stores a Taylor coefficient. Restore the factorials
    # and the powers of mu introduced by the relative perturbation.
    p <- idx[k, 1]
    q <- idx[k, 2]
    direction <- if (p > 0) 1L else 2L
    prev_p <- p - (direction == 1L)
    prev_q <- q - (direction == 2L)
    partial <- derivatives[i, k] * factorial(p) * factorial(q) * row$mu^p
    previous <- differences[[direction]][i, col(prev_p, prev_q)]
    expected <- previous * factorial(prev_p) * factorial(prev_q) * row$mu^prev_p
    expect_max_error(
      expected,
      partial,
      tolerance = 2e-5,
      info = sprintf("%s, partial (%d, %d)", label, p, q)
    )
  }
}

# Saturated envelope derivatives include movement of the optimizing mean.
for (t in log(c(0.001, 0.3, 4))) {
  s <- saturated(c(0, 1, 7, 30), t)
  expect_max_error(
    s[, 2],
    diff5(function(x) saturated(c(0, 1, 7, 30), x)[, 1], t, 1),
    tolerance = 2e-5
  )
  expect_max_error(
    s[, 3],
    diff5(function(x) saturated(c(0, 1, 7, 30), x)[, 2], t, 1),
    tolerance = 2e-5
  )
}

# Full extended-family callback contracts, including fractional/zero weights.
y <- c(0, 1, 4, 12)
mu <- c(0.2, 2, 3, 8)
w <- c(0.5, 0, 2, 1)
f <- pig(0.7)
t <- f$getTheta()
dd <- f$Dd(y, mu, t, w, 2)
expect_max_error(
  dd$Dmu,
  diff5(function(z) f$dev.resids(y, mu + z, w, t), 0, 1),
  tolerance = 2e-5
)
for (nm in c("Dmu", "Dmu2", "Dmuth", "Dmu2th")) {
  target <- c(
    Dmu = "Dmu2",
    Dmu2 = "Dmu3",
    Dmuth = "Dmu2th",
    Dmu2th = "Dmu3th"
  )[[nm]]
  expect_max_error(
    dd[[target]],
    diff5(function(z) f$Dd(y, mu + z, t, w, 2)[[nm]], 0, 1),
    tolerance = 2e-5,
    info = paste("nm", nm)
  )
}
expect_max_error(
  dd$Dmu4,
  diff5(function(z) f$Dd(y, mu + z, t, w, 2)$Dmu3, 0, 1),
  tolerance = 2e-5
)
for (nm in c("Dth", "Dmu", "Dmuth", "Dmu2", "Dmu2th")) {
  target <- c(
    Dth = "Dth2",
    Dmu = "Dmuth",
    Dmuth = "Dmuth2",
    Dmu2 = "Dmu2th",
    Dmu2th = "Dmu2th2"
  )[[nm]]
  expect_max_error(
    dd[[target]],
    diff5(function(z) f$Dd(y, mu, z, w, 2)[[nm]], t, 1),
    tolerance = 2e-5,
    info = paste("nm", nm)
  )
}
expect_max_error(
  dd$Dth,
  diff5(function(z) f$dev.resids(y, mu, w, z), t, 1),
  tolerance = 2e-5
)
ls <- f$ls(y, w, t, 1)
expect_max_error(
  ls$lsth1,
  diff5(function(z) f$ls(y, w, z, 1)$ls, t, 1),
  tolerance = 2e-5
)
expect_max_error(
  ls$lsth2,
  diff5(function(z) f$ls(y, w, z, 1)$lsth1, t, 1),
  tolerance = 2e-5
)
expect_max_error(sum(ls$LSTH1), ls$lsth1, tolerance = 2e-5)
expect_max_error(
  ls$ls - sum(f$dev.resids(y, mu, w, t)) / 2,
  sum(w * pmf(y, mu, t)),
  tolerance = 2e-5
)
expect_max_error(
  dd$EDmu3,
  diff5(function(z) f$Dd(y, mu + z, t, w, 1)$EDmu2, 0, 1),
  tolerance = 2e-5
)
expect_max_error(
  dd$EDmu2th,
  diff5(function(z) f$Dd(y, mu, z, w, 1)$EDmu2, t, 1),
  tolerance = 2e-5
)
expect_true(all(dd$EDmu2[w > 0] > 0))
expect_true(all(vapply(dd, function(x) x[2] == 0, logical(1))))

# Zero-weight invalid trial means do not contaminate any callback.
mu[2] <- Inf
expect_true(all(is.finite(unlist(f$Dd(y, mu, t, w, 2)))))
expect_true(all(is.finite(f$dev.resids(y, mu, w))))

# Leading nonzero dispersion derivatives survive close to Poisson.
for (th in c(1e-6, 1e-10, 1e-14)) {
  z <- jet(0, 2, log(th))
  expect_max_error(
    z[, 3] / th,
    2,
    tolerance = 1e-5,
    info = paste("th", th)
  )
  expect_max_error(
    2 * z[, 6] / th,
    2,
    tolerance = 1e-5,
    info = paste("th", th)
  )
}
