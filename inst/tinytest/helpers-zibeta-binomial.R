# Mix structural zeros with a beta-binomial response. The three smooths
# control success probability, precision and the structural-zero probability.

expect_close <- function(x, y, tol = 1e-6, info = NA_character_) {
  expect_length(x, length(y), info = info)
  expect_true(all(is.finite(x)), info = info)
  expect_true(all(is.finite(y)), info = info)
  expect_true(all(abs(x - y) <= tol * pmax(1, abs(x), abs(y))), info = info)
}

mass <- function(y, trials, mu, phi, zi) {
  a <- mu * phi
  b <- (1 - mu) * phi
  (1 - zi) *
    exp(lchoose(trials, y) + lbeta(y + a, trials - y + b) - lbeta(a, b)) +
    zi * (y == 0)
}

family <- zibeta_binomial()
set.seed(7992)
n <- 480L
d <- data.frame(
  x = runif(n),
  z = runif(n),
  u = runif(n),
  m = sample(8:27, n, TRUE),
  a = runif(n, -0.2, 0.2),
  b = runif(n, -0.2, 0.2),
  c = runif(n, -0.2, 0.2)
)
mu <- plogis(0.2 + 1.4 * sin(2 * pi * d$x) + d$a)
phi <- exp(1.5 + 1.15 * cos(2 * pi * d$z) + d$b)
zi <- plogis(-0.75 + 1.3 * sin(2 * pi * d$u) + d$c)
d$y <- rbinom(n, d$m, rbeta(n, mu * phi, (1 - mu) * phi))
d$y[runif(n) < zi] <- 0L
d$w <- sample(0:3, n, TRUE, prob = c(0.02, 0.55, 0.35, 0.08))
form <- list(
  cbind(y, m - y) ~ s(x, k = 5) + offset(a),
  ~ s(z, k = 5) + offset(b),
  ~ s(u, k = 5) + offset(c)
)
idx <- as.vector(rbind(seq(2L, n, by = 2L), seq(1L, n, by = 2L)))
idx[2L] <- idx[1L]
ends <- seq(2L, n, by = 2L)
nei <- list(a = seq_len(n), ma = ends, d = idx, md = ends, jackknife = FALSE)
gamma <- 1.1
fit_model <- function(method, sp = NULL) {
  if (method == "REML") {
    return(gam(form, data = d, family = family, method = method, sp = sp))
  }
  gam(
    form,
    data = d,
    family = family,
    method = method,
    sp = sp,
    nei = nei,
    gamma = gamma
  )
}
