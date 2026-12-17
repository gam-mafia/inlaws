# Each row is a multinomial draw with Dirichlet probabilities. Three
# smooth predictors govern two log ratios and log concentration.
set.seed(1146)
n <- 240L
d <- data.frame(
  x = runif(n),
  z = runif(n),
  o = runif(n, -0.2, 0.2),
  w = rep(c(0.5, 2, 1, 1.5), length.out = n)
)
d$w[5L] <- 0
eta <- cbind(
  0.9 * sin(2 * pi * d$x),
  0.7 * cos(2 * pi * d$x),
  1.8 + 0.8 * sin(2 * pi * d$z)
)
p <- exp(cbind(0, eta[, 1:2]))
p <- p / rowSums(p)
total <- sample(18:35, n, replace = TRUE)
d$y <- t(vapply(
  seq_len(n),
  function(i) {
    alpha <- p[i, ] * exp(eta[i, 3L])
    drop(rmultinom(1, total[i], rgamma(3, shape = alpha)))
  },
  integer(3)
))
form <- list(
  y ~ s(x, k = 5) + offset(o),
  ~ s(x, k = 5) + offset(-o),
  ~ s(z, k = 5) + offset(o / 2)
)
