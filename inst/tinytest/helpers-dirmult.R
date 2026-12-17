prob <- getFromNamespace(".dirmult_prob", "inlaws")
# Simulated count compositions, with identifiable covariate-dependent phi.
set.seed(731)
n <- 500L
d <- data.frame(
  x = runif(n),
  z = runif(n),
  o = rnorm(n, sd = 0.2),
  w = sample(1:3, n, TRUE)
)
truth <- cbind(0.5 * sin(2 * pi * d$x), 0.7 * d$x - 0.2, 1 + 1.5 * d$z)
p <- prob(truth)$p
N <- sample(20:40, n, TRUE)
d$y <- t(vapply(
  seq_len(n),
  function(i) {
    as.numeric(rmultinom(1, N[i], rgamma(3, shape = exp(truth[i, 3]) * p[i, ])))
  },
  numeric(3)
))
colnames(d$y) <- c("a", "b", "c")
