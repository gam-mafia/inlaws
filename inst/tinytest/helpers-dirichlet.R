# Three components with different mean curves and a varying concentration.
set.seed(512)
n <- 500
x <- runif(n)
z <- runif(n)
eta <- cbind(0.6 * sin(2 * pi * x), -0.5 * x, 2.6 + 0.7 * z)
y <- dirichlet(2)$rd(eta, rep(1, n), 1)
colnames(y) <- c("a", "b", "c")
dat <- data.frame(x, z)
dat$y <- y
