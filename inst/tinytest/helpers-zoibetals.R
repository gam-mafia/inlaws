# Use an absolute error bound because the masses at either endpoint
# and their derivatives can be arbitrarily close to zero.
expect_close <- function(x, y, tol = 1e-7, info = NA_character_) {
  expect_length(x, length(y), info = info)
  expect_true(max(abs(as.numeric(x) - as.numeric(y))) < tol, info = info)
}

# Vary the beta mean with x and both the precision and endpoint odds
# with z. Use the same simulations across suites for all three choices
# of active endpoints.
set.seed(104)
n <- 650
dat <- data.frame(x = runif(n, -1, 1), z = runif(n, -1, 1))
modes <- c("both", "zero", "one")
samples <- setNames(
  lapply(modes, function(mode) {
    f <- zoibetals(mode)
    q <- f$nlp
    eta <- cbind(
      0.2 + dat$x,
      2 + 0.8 * dat$z,
      -0.6 + 0.7 * dat$z,
      -0.9 - 0.5 * dat$z
    )[, seq_len(q)]
    dat$y <- f$rd(eta)
    dat
  }),
  modes
)
