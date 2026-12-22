# At a fixed smoothing parameter, compare both covariance matrices with
# finite differences of the joint mass in the original coefficient basis.
source("helpers.R", local = TRUE)
set.seed(5901)
n <- 61L
x <- seq(0, 1, length.out = n)
knots <- seq(0, 1, length.out = 6)
h <- splinefun(knots, sin(2 * pi * knots), method = "natural")(x)
prob <- cbind(1, exp(-0.1), exp(-0.25 + 0.8 * h))
prob <- prob / rowSums(prob)
d <- data.frame(id = rep(seq_len(n), each = 3), taxon = factor(rep(letters[1:3], n)),
                x = rep(x, each = 3), v = rep(c(0, 0, 1), n))
form <- y ~ taxon + s(x, by = v, bs = "cr", k = 6, pc = 0.5)

for (dm in c(FALSE, TRUE)) {
  Y <- t(vapply(seq_len(n), function(i) {
    p <- prob[i, ]
    if (dm) p <- rgamma(3, shape = 12 * p)
    drop(rmultinom(1, 60, p))
  }, integer(3)))
  d$y <- c(t(Y))
  fam <- if (dm) dirmult_long else multinomial_long
  G <- gam(if (dm) list(form, ~ 1) else form, data = d, fit = FALSE,
           family = fam(d$id, d$taxon), knots = list(x = knots), method = "REML")
  X <- G$X
  if (dm) X[, attr(X, "lpi")[[2L]]] <- 0
  # The concentration intercept, when present, is last. The counting
  # constants are independent of b, so omit them when differentiating.
  nll <- function(b) {
    p <- matrix(exp(drop(X %*% b)), ncol = 3, byrow = TRUE)
    p <- p / rowSums(p)
    if (!dm) return(-sum(Y * log(p)))
    phi <- exp(b[length(b)])
    n * (lgamma(60 + phi) - lgamma(phi)) -
      sum(lgamma(Y + phi * p) - lgamma(phi * p))
  }
  sp <- 20
  m <- gam(G = G, method = "REML", sp = sp)
  b <- coef(m)
  H <- optimHess(b, nll, control = list(ndeps = rep(3e-4, length(b))))
  P <- matrix(0, length(b), length(b))
  j <- G$off[1] - 1 + seq_len(nrow(G$S[[1]]))
  P[j, j] <- sp * G$S[[1]]
  Vp <- solve(H + P)
  Ve <- Vp %*% H %*% Vp
  expect_equal(length(m$sp), 0L)
  expect_numeric_equal(m$full.sp, sp, 1e-10)
  expect_true(max(abs(vcov(m) - Vp)) < 1e-5)
  expect_true(max(abs(vcov(m, freq = TRUE) - Ve)) < 1e-5)
  expect_true(max(abs(Vp - Ve)) > 1e-4)
  expect_numeric_equal(sum(m$edf), sum(diag(Vp %*% H)), 1e-5)
}
