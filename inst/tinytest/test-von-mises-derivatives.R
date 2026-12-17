expect_close <- function(x, y, tol = 1e-8, info = NA_character_) {
  expect_true(all(abs(x - y) <= tol * pmax(1, abs(x), abs(y))), info = info)
}

differentiate <- function(f, x, h = 1e-4) {
  (f(x - 2 * h) - 8 * f(x - h) + 8 * f(x + h) - f(x + 2 * h)) / (12 * h)
}

eval_von_mises <- getFromNamespace(".von_mises_eval", "inlaws")
wrap <- getFromNamespace(".von_mises_wrap", "inlaws")
difference <- getFromNamespace(".von_mises_difference", "inlaws")
resultant <- getFromNamespace(".von_mises_resultant", "inlaws")

# Compare with the defining density, then verify each mixed partial by
# differentiating the preceding order along both predictor directions.
kappa <- c(1e-6, 0.12499, 0.12501, 0.9999, 1.0001, 21.999, 22.001, 100, 500)
y <- c(0.8, -0.3, -3.13, 1.2, -0.7, 1.6, 2.4, -pi, 1)
eta <- c(0.4, -3.4, 3.12, -0.4, -0.6, 1.2, -0.8, 2.3, 0.1)
theta <- log(kappa)
for (link in c("identity", "tan_half")) {
  evaluate <- function(m, t, order) eval_von_mises(y, m, t, order, link)
  mu <- if (link == "identity") eta else 2 * atan(eta)
  analytic <- evaluate(eta, theta, 4L)
  reference <- kappa * cos(y - mu) - log(2 * pi * besselI(kappa, 0))
  expect_close(analytic[, 1L], reference, 1e-12, info = link)
  for (degree in 1:4) {
    previous <- (degree - 1L) * degree / 2L + seq_len(degree)
    current <- degree * (degree + 1L) / 2L + seq_len(degree + 1L)
    expect_close(
      analytic[, current[-length(current)]],
      differentiate(
        function(m) evaluate(m, theta, degree - 1L)[, previous, drop = FALSE],
        eta
      ),
      1e-7,
      info = paste(
        "link",
        paste(link, collapse = ","),
        "degree",
        paste(degree, collapse = ",")
      )
    )
    expect_close(
      analytic[, current[-1L]],
      differentiate(
        function(t) evaluate(eta, t, degree - 1L)[, previous, drop = FALSE],
        theta
      ),
      1e-7,
      info = paste(
        "link",
        paste(link, collapse = ","),
        "degree",
        paste(degree, collapse = ",")
      )
    )
  }
}

# Near uniformity, a subnormal resultant survives the Bessel ratio and
# every pure log-concentration derivative tends to kappa * cos(y - mu).
tiny <- 1e-308
expect_close(resultant(tiny) / tiny, 0.5)
flat <- eval_von_mises(0.73, 0, log(tiny), 4L, "identity")
expect_close(flat[1L, 1L], -log(2 * pi))
expect_close(flat[1L, c(3L, 6L, 10L, 15L)] / tiny, rep(cos(0.73), 4L))

# At high concentration the scaled density has the local Gaussian
# limit. The fourth concentration derivative at the mode still retains
# the O(1/kappa) correction, as does one minus the resultant.
high <- 1e300
peak <- eval_von_mises(0, 0, log(high), 4L, "identity")
expect_close(high * peak[1L, 15L], -1 / 8)
expect_close(high * resultant(high, complement = TRUE), 0.5)
sharp <- eval_von_mises(1 / sqrt(high), 0, log(high), 4L, "identity")
expect_true(all(is.finite(sharp)))
expect_close(sharp[1L, 1L], (log(high) - log(2 * pi) - 1) / 2)
expect_close(sharp[1L, c(3L, 6L, 10L, 15L)], c(0, -0.5, -0.5, -0.5))
almost_at_mode <- eval_von_mises(1e-200, 0, log(high), 2L, "identity")
expect_close(almost_at_mode[1L, 6L] / 5e-101, -1)

# The tan-half inverse rounds these fitted directions to the cut. In
# cut-centered coordinates the likelihood still sees displacements +/-2e-150.
at_cut <- eval_von_mises(
  c(-pi, pi),
  c(1e150, -1e150),
  log(high),
  4L,
  "tan_half"
)
expect_close(peak[1L, 1L] - at_cut[, 1L], rep(2, 2L))
expect_close(at_cut[, 3L], rep(-1.5, 2L))
expect_close(at_cut[, 2L] * 1e150, c(4, -4))

# Keep tiny residuals on either side of the angular branch cut.
ulp <- 2 * .Machine$double.eps
expect_identical(wrap(c(-pi, pi, 0, 2 * pi)), c(-pi, -pi, 0, 0))
expect_true(difference(pi - ulp, -pi) == -ulp)
expect_true(difference(-pi, pi - ulp) == ulp)
expect_true(difference(1e-200, 0) == 1e-200)

# Unit conversion preserves the half-open branch and small signed angles.
radians <- getFromNamespace(".von_mises_radians", "inlaws")
expect_identical(radians(c(-180, 0, 180, 360), 360), c(-pi, 0, -pi, 0))
expect_true(radians(-1e-200, 360) < 0)

# The exact largest double is 8 modulo 24. With a subnormal period of three
# times the smallest positive double, one is one third of a turn modulo it.
expect_close(radians(.Machine$double.xmax, 24), 2 * pi / 3)
smallest <- .Machine$double.xmin * .Machine$double.eps
expect_close(radians(1, 3 * smallest), 2 * pi / 3)
expect_true(radians(-smallest, 8) == -smallest)
