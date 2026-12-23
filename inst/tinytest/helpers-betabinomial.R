# Simulate a different number of trials in each row. Grouped counts and
# proportions with trial weights must represent the same observations.

set.seed(724)
n <- 450L
d <- data.frame(
  x = runif(n),
  z = runif(n),
  m = sample(5:60, n, TRUE),
  a = runif(n, -0.3, 0.3),
  b = runif(n, -0.2, 0.2)
)
d$mu <- plogis(0.2 + sin(2 * pi * d$x) + d$a)
d$phi <- exp(1 + d$z + d$b)
d$y <- rbinom(n, d$m, rbeta(n, d$mu * d$phi, (1 - d$mu) * d$phi))
form <- list(
  cbind(y, m - y) ~ s(x, k = 6) + offset(a),
  ~ s(z, k = 4) + offset(b)
)
family <- beta_binomial()
propform <- form
propform[[1]] <- y / m ~ s(x, k = 6) + offset(a)
