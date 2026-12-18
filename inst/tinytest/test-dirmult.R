source("helpers.R", local = TRUE)

dderiv <- getFromNamespace(".dirmult_deriv", "inlaws")
prob <- getFromNamespace(".dirmult_prob", "inlaws")
rising <- getFromNamespace(".dirmult_rising", "inlaws")

# Independent density on moderate inputs (including zeros, totals of one,
# non-unit weights and the >64-count branch of the rising-factorial helper).
reference <- function(y, eta) {
  p <- exp(cbind(0, eta[, -ncol(eta), drop = FALSE]))
  p <- p / rowSums(p)
  phi <- exp(eta[, ncol(eta)])
  alpha <- p * phi
  N <- rowSums(y)
  lgamma(N + 1) -
    rowSums(lgamma(y + 1)) +
    lgamma(phi) -
    lgamma(N + phi) +
    rowSums(lgamma(alpha + y) - lgamma(alpha))
}
set.seed(812)
y <- matrix(sample(0:100, 36, replace = TRUE), 12, 3)
y[1, ] <- c(0, 1, 0)
eta <- matrix(rnorm(36), 12, 3)
w <- seq(0, 2, length.out = 12)
z <- dderiv(y, eta, w)
expect_numeric_equal(z$l0, reference(y, eta), tolerance = 1e-10)
expect_numeric_equal(z$l, sum(w * reference(y, eta)), tolerance = 1e-10)

# Central differences of an independent likelihood and of analytic scores.
i2 <- dirmult(2)$tri$i2
for (j in 1:3) {
  ep <- em <- eta
  ep[, j] <- ep[, j] + 1e-5
  em[, j] <- em[, j] - 1e-5
  expect_numeric_equal(
    z$l1[, j],
    w * (reference(y, ep) - reference(y, em)) / 2e-5,
    tolerance = 2e-6,
    info = paste("predictor", j)
  )
  a <- dderiv(y, ep, w)
  b <- dderiv(y, em, w)
  for (k in 1:3) {
    expect_numeric_equal(
      z$l2[, i2[j, k]],
      (a$l1[, k] - b$l1[, k]) / 2e-5,
      tolerance = 2e-6,
      info = paste("predictor", j)
    )
  }
}
# Check the two-category beta-binomial identity.
y2 <- cbind(0:20, 20:0)
e2 <- cbind(seq(-2, 2, length.out = 21), rep(log(3), 21))
p2 <- plogis(e2[, 1])
a <- 3 * (1 - p2)
b <- 3 * p2
expect_numeric_equal(
  dderiv(y2, e2)$l0,
  lchoose(20, y2[, 1]) + lbeta(y2[, 1] + a, y2[, 2] + b) - lbeta(a, b),
  tolerance = 1e-10
)
# Totals of one have exactly zero concentration score and Hessian.
one <- diag(3)
eo <- cbind(c(-2, 1, 4), c(0, 3, -1), c(-10, 0, 30))
z1 <- dderiv(one, eo)
expect_numeric_equal(z1$l0, log(diag(prob(eo)$p)), tolerance = 1e-10)
expect_numeric_equal(z1$l1[, 3], rep(0, 3), tolerance = 1e-12)
expect_numeric_equal(z1$l2[, i2[3, 3]], rep(0, 3), tolerance = 1e-12)

# Stable recurrence reference covers both branches of the asymptotic switch,
# tiny concentrations, large counts and effectively multinomial data.
for (m in c(0, 1, 64, 65, 1000)) {
  for (la in c(-700, -10, 0, 10, log(max(1, m) * 1e3) + c(-0.01, 0.01), 50)) {
    k <- if (m > 1) seq_len(m - 1) else numeric(0)
    zz <- log(k) - la
    rr <- sum(pmax(zz, 0) + log1p(exp(-abs(zz))))
    q <- c(if (m > 0) 1 else numeric(0), plogis(-zz))
    h <- rising(la, m)
    expect_numeric_equal(
      h$r,
      rr,
      tolerance = 2e-7,
      info = paste("count", m, "log concentration", la)
    )
    expect_numeric_equal(
      h$A,
      sum(q),
      tolerance = 2e-7,
      info = paste("count", m, "log concentration", la)
    )
    expect_numeric_equal(
      h$B,
      -sum(q * q),
      tolerance = 2e-7,
      info = paste("count", m, "log concentration", la)
    )
  }
}
em <- eta
em[, 3] <- 50
pm <- prob(em)$p
expect_numeric_equal(
  dderiv(y, em)$l0,
  lgamma(rowSums(y) + 1) - rowSums(lgamma(y + 1)) + rowSums(y * log(pm)),
  tolerance = 1e-10
)
extreme <- matrix(c(-700, 700, -20, 700, -700, 20), 2, 3, byrow = TRUE)
expect_true(all(is.finite(unlist(dderiv(
  matrix(c(0, 3, 7, 4, 0, 8), 2, 3, byrow = TRUE),
  extreme
)))))

source("helpers-dirmult.R", local = TRUE)

# Intercept-only fit against independent, unpenalized likelihood optimization.
b0 <- gam(
  list(y ~ 1, ~1, ~1),
  family = dirmult(2),
  data = d,
  weights = w,
  method = "REML"
)
opt <- optim(
  c(0, 0, 1),
  function(b) -sum(d$w * reference(d$y, matrix(b, n, 3, byrow = TRUE))),
  method = "L-BFGS-B",
  lower = c(-8, -8, -5),
  upper = c(8, 8, 8),
  control = list(factr = 1e4, pgtol = 1e-6)
)
expect_numeric_equal(coef(b0), opt$par, tolerance = 2e-5)
expect_numeric_equal(as.numeric(logLik(b0)), -opt$value, tolerance = 1e-9)
expect_numeric_equal(
  AIC(b0),
  -2 * as.numeric(logLik(b0)) + 2 * sum(b0$edf),
  tolerance = 1e-10
)
expect_numeric_equal(b0$null.deviance, b0$deviance, tolerance = 1e-7)
# Integer weights agree with replicated rows.
dr <- d[rep(seq_len(n), d$w), ]
br <- gam(list(y ~ 1, ~1, ~1), family = dirmult(2), data = dr, method = "REML")
expect_numeric_equal(coef(br), coef(b0), tolerance = 1e-6)

# Each count pair has total weight two after pooling over x. The null
# beta-binomial with p = 1/2 and phi = 2 gives all three pairs probability
# 1/3, even with a large constant shift in the logit offset.
ds <- data.frame(
  a = rep(0:2, 2),
  b = rep(2:0, 2),
  x = rep(0:1, each = 3),
  w = c(0.5, 1, 1.5, 1.5, 1, 0.5),
  o = -100
)
shifted <- gam(
  list(cbind(a, b) ~ x + offset(o), ~1),
  family = dirmult(),
  data = ds,
  weights = w,
  method = "REML"
)
uniform_deviance <- 2 * sum(ds$w) * log(3)
expect_numeric_equal(shifted$null.deviance, uniform_deviance, tolerance = 1e-8)

# Supplying fitted predictors at the multinomial limit to the original
# callback must still allow the null model to estimate finite concentration.
limit <- shifted$linear.predictors
limit[, 2L] <- 50
expect_numeric_equal(
  shifted$family$null.deviance(shifted$y, ds$w, NULL, limit),
  uniform_deviance,
  tolerance = 1e-8
)

# Retain the between-group differences in both offsets. The beta-binomial
# shapes (1, 1) and (2, 1) give exactly the observed proportions w / 3
# within each group. The intercept absorbs the shift in log concentration.
ds$w <- c(1, 1, 1, 0.5, 1, 1.5)
varying <- gam(
  list(cbind(a, b) ~ offset(-x * log(2)), ~offset(100 + x * log(1.5))),
  family = dirmult(),
  data = ds,
  weights = w,
  method = "REML"
)
expect_numeric_equal(
  varying$null.deviance,
  -2 * sum(ds$w * log(ds$w / 3)),
  tolerance = 1e-8
)

# A large contrast in log concentration can also flatten the likelihood
# at the starting values. At p = 1/2 the first two (pure) pairs each have
# probability 1/2 to machine precision. The other three are uniform at phi = 2.
contrast <- data.frame(
  a = c(2, 0, 0, 1, 2),
  b = c(0, 2, 2, 1, 0),
  o = c(-100, -100, 0, 0, 0)
)
widely_spaced <- gam(
  list(cbind(a, b) ~ 1, ~offset(o)),
  family = dirmult(),
  data = contrast,
  method = "REML"
)
expected <- 4 * log(2) + 6 * log(3)
expect_numeric_equal(widely_spaced$deviance, expected, tolerance = 1e-8)
expect_numeric_equal(widely_spaced$null.deviance, expected, tolerance = 1e-8)

# Reverse the contrast and give the pure rows large totals. The likelihood
# now has two maxima. Symmetry gives p = 1/2, so optimise the independent
# density near the better maximum where the pure rows have finite phi.
contrast$a[1] <- 100
contrast$b[2] <- 100
contrast$o <- -contrast$o
reversed <- gam(
  list(cbind(a, b) ~ 1, ~offset(o)),
  family = dirmult(),
  data = contrast,
  method = "REML"
)
counts <- cbind(contrast$a, contrast$b)
expected <- optimize(
  function(z) -2 * sum(reference(counts, cbind(0, z + contrast$o))),
  c(-105, -95)
)$objective
expect_numeric_equal(reversed$deviance, expected, tolerance = 1e-8)
expect_numeric_equal(reversed$null.deviance, expected, tolerance = 1e-8)

# If all positive-weight rows are pure, the optimum is approached as
# phi tends to zero. The four equally weighted outcomes each have limiting
# probability 1/2. Neither singleton totals nor zero weights inform phi.
pure <- cbind(a = c(2, 0, 1, 0, 1), b = c(0, 2, 0, 1, 1))
pure_null <- dirmult()$null.deviance(
  pure,
  wt = c(1, 1, 1, 1, 0),
  offset = list(NULL, c(-100, 0, 100, 100, 1000))
)
expect_numeric_equal(pure_null, 8 * log(2), tolerance = 1e-5)

# With EFS, estimate two smooth logits and a linear concentration
# predictor. Each offset has a different coefficient, exposing swaps.
b <- gam(
  list(
    y ~ s(x, k = 6) + offset(o),
    ~ s(x, k = 6) + offset(0.3 * o),
    ~ z + offset(0.2 * o)
  ),
  family = dirmult(2),
  data = d,
  weights = w,
  method = "REML",
  optimizer = "efs"
)
expect_true(all(is.finite(coef(b))))
expect_true(all(is.finite(vcov(b))))
expect_true(b$outer.info$conv == "full convergence")
e <- predict(b, type = "link")
expect_numeric_equal(b$l, sum(d$w * reference(d$y, e)), tolerance = 1e-9)
expect_numeric_equal(b$linear.predictors, e, tolerance = 1e-10)
expect_true(abs(coef(b)["z.2"] - 1.5) < 0.5)
pr <- predict(b, type = "response", se.fit = TRUE)
expect_identical(dim(pr$fit), c(n, 4L))
expect_true(all(is.finite(pr$se.fit)))
expect_true(all(pr$se.fit >= 0))
expect_numeric_equal(rowSums(pr$fit[, 1:3]), rep(1, n), tolerance = 1e-12)
expect_numeric_equal(pr$fit[, 4], exp(e[, 3]), tolerance = 1e-12)
nd <- d[1:7, c("x", "z", "o")]
expect_numeric_equal(
  predict(b, newdata = nd, type = "response"),
  pr$fit[1:7, ],
  tolerance = 1e-10
)
expect_numeric_equal(
  predict(
    b,
    newdata = d[, c("x", "z", "o")],
    type = "response",
    block.size = 37
  ),
  pr$fit,
  tolerance = 1e-10
)
# Numerical coefficient Jacobian checks response SEs, including covariance.
X <- predict(b, newdata = nd, type = "lpmatrix")
f <- b$family
base <- f$predict(
  f,
  X = X,
  beta = coef(b),
  off = list(nd$o, 0.3 * nd$o, 0.2 * nd$o),
  se = TRUE,
  Vb = vcov(b)
)
for (k in 1:4) {
  J <- matrix(0, nrow(nd), length(coef(b)))
  for (j in seq_along(coef(b))) {
    bp <- bm <- coef(b)
    bp[j] <- bp[j] + 1e-5
    bm[j] <- bm[j] - 1e-5
    J[, j] <- (f$predict(
      f,
      X = X,
      beta = bp,
      off = list(nd$o, 0.3 * nd$o, 0.2 * nd$o)
    )$fit[, k] -
      f$predict(
        f,
        X = X,
        beta = bm,
        off = list(nd$o, 0.3 * nd$o, 0.2 * nd$o)
      )$fit[, k]) /
      2e-5
  }
  expect_numeric_equal(
    base$se.fit[, k],
    sqrt(rowSums((J %*% vcov(b)) * J)),
    tolerance = 1e-7,
    info = paste("column", k)
  )
}
expect_numeric_equal(
  residuals(b, "response"),
  d$y - N * pr$fit[, 1:3],
  tolerance = 1e-10
)
expect_numeric_equal(sum(residuals(b)^2), b$deviance, tolerance = 1e-10)
expect_true(all(is.finite(residuals(b, "pearson"))))

# Permute category labels in the intercept model. Undoing this
# permutation must also recover the original fitted concentration.
dp <- d
dp$y <- dp$y[, c(3, 1, 2)]
bp <- gam(
  list(y ~ 1, ~1, ~1),
  family = dirmult(2),
  data = dp,
  weights = w,
  method = "REML"
)
expect_numeric_equal(
  predict(bp, type = "response")[, c(2, 3, 1, 4)],
  predict(b0, type = "response"),
  tolerance = 2e-6
)

# Validation and explicit unsupported modes.
validate <- dirmult(2)$validate
expect_error(dirmult(0), "positive integer", fixed = TRUE)
expect_error(dirmult(1.5), "positive integer", fixed = TRUE)
expect_error(validate(y[, 1:2], rep(1, 12)), "K+1", fixed = TRUE)
ybad <- y
ybad[1, 1] <- 0.1
expect_error(validate(ybad, rep(1, 12)), "integers", fixed = TRUE)
ybad[1, 1] <- -1
expect_error(validate(ybad, rep(1, 12)), "integers", fixed = TRUE)
ybad[1, 1] <- Inf
expect_error(validate(ybad, rep(1, 12)), "finite", fixed = TRUE)
ybad <- y
ybad[1, ] <- 0
expect_error(validate(ybad, rep(1, 12)), "totals", fixed = TRUE)
ybad <- y
ybad[, 1] <- 0
expect_error(validate(ybad, rep(1, 12)), "categories", fixed = TRUE)
expect_error(validate(y, rep(-1, 12)), "weights", fixed = TRUE)
expect_error(validate(y, rep(0, 12)), "weights", fixed = TRUE)
expect_error(validate(diag(3), rep(1, 3)), "not identifiable", fixed = TRUE)
expect_error(
  bam(list(y ~ x, ~x, ~z), family = dirmult(2), data = d),
  "general families not supported",
  fixed = TRUE
)

# More than three categories: verify packed cross-Hessian indexing.
set.seed(9)
y6 <- matrix(sample(0:15, 48, TRUE), 8, 6)
e6 <- matrix(rnorm(48), 8, 6)
z6 <- dderiv(y6, e6)
i6 <- dirmult(5)$tri$i2
for (j in 1:6) {
  ep <- em <- e6
  ep[, j] <- ep[, j] + 1e-5
  em[, j] <- em[, j] - 1e-5
  for (k in 1:6) {
    expect_numeric_equal(
      z6$l2[, i6[j, k]],
      (dderiv(y6, ep)$l1[, k] - dderiv(y6, em)$l1[, k]) / 2e-5,
      tolerance = 2e-6,
      info = paste("predictor", j)
    )
  }
}
