library("inlaws")

zip_derivatives <- getFromNamespace(".zip_derivatives", "inlaws")

near <- function(actual, expected, tolerance = 2e-10) {
  stopifnot(length(actual) == length(expected), all(is.finite(actual)),
    all(is.finite(expected)), max(abs(actual - expected) / pmax(1, abs(expected))) < tolerance)
}

# Differentiate the probability formula symbolically, independently of the
# posterior-probability identities in the implementation.
d <- expand.grid(y = c(0, 1, 7, 31), u = log(c(.02, .3, 1.7, 5, 18)),
  v = c(-12, -2, -.1, 0, .7, 3, 12))
d$log_factorial <- lgamma(d$y + 1)
actual <- zip_derivatives(d$y, cbind(d$u, d$v), 4L)
zero_mass <- quote(log((exp(v) + exp(-exp(u))) / (1 + exp(v))))
positive_mass <- quote(y * u - exp(u) - log_factorial - log(1 + exp(v)))
symbolic <- function(ex, a, b) {
  for (j in seq_len(a)) ex <- stats::D(ex, "u")
  for (j in seq_len(b)) ex <- stats::D(ex, "v")
  eval(ex, d)
}
for (r in 0:4) {
  for (b in 0:r) {
    a <- r - b
    expected <- ifelse(d$y == 0, symbolic(zero_mass, a, b), symbolic(positive_mass, a, b))
    value <- if (r == 0) actual$l0 else actual[[r + 1L]][, b + 1L]
    near(value, expected)
  }
}

# Both mixture tails can be below the smallest representable probability while
# their log masses and likelihood derivatives remain finite.
large <- zip_derivatives(c(0, 0, 1), cbind(log(800), c(-1000, -700, 1000)), 4L)
near(large$l0, c(-800, -700, dpois(1, 800, log = TRUE) - 1000))
near(large$l1, rbind(c(-800, 0), c(0, 1), c(-799, -1)))
stopifnot(all(is.finite(unlist(large))))
u <- log(800)
lambda <- exp(u)
balanced <- zip_derivatives(0, cbind(u, -lambda), 4L)
near(balanced$l0 + lambda, log(2))
near(balanced$l1, c(-lambda / 2, .5))

# At a tiny mean, the v derivatives of a zero cannot be obtained by naively
# subtracting nearly equal posterior and prior Bernoulli derivatives.
u <- -50
lambda <- exp(u)
tiny <- zip_derivatives(c(0, 0, 0, 1, 1),
  rbind(c(u, 0), c(u, -1e20), c(u, 100), c(-745, 0), c(-1000, 0)), 4L)
near(tiny$l0[1:2] / lambda, c(-.5, -1))
near(tiny$l1[1, ] / lambda, c(-.5, .25))
near(tiny$l2[1, ] / lambda, c(-.5, .25, 0))
near(tiny$l2[1, 3] / lambda^2, -1 / 16)
near(tiny$l3[1, ] / lambda, c(-.5, .25, 0, -.125))
near(tiny$l4[1, ] / lambda, c(-.5, .25, 0, -.125, 0))
near(tiny$l0[3] / exp(u - 100), -1)
near(tiny$l1[3, ] / exp(u - 100), c(-1, 1))
near(tiny$l0[4:5], c(-745, -1000) - log(2))
stopifnot(all(is.finite(unlist(tiny))))

limit <- zip_derivatives(c(0, 0, 1, 1, 1),
  rbind(c(-Inf, -Inf), c(-Inf, Inf), c(-Inf, 0), c(0, Inf), c(0, -Inf)))
stopifnot(identical(limit$l0[1:4], c(0, 0, -Inf, -Inf)))
near(limit$l0[5], -1)
