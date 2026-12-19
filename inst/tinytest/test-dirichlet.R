source("helpers-compositions.R", local = TRUE)

# Even the log of a gamma draw can overflow at very small concentration.
# In this limit the selected vertex has the fitted component probabilities.
set.seed(4721)
tiny <- cbind(rep(log(3), 3000), rep(c(-720, -800), 1500))
draws <- dirichlet()$rd(tiny)
expect_true(all(is.finite(draws)))
expect_true(all(rowSums(draws) == 1))
expect_true(abs(mean(draws[, 2L]) - 0.75) < 0.04)
eta_small <- cbind(0, -720)
counts <- dirmult()$gratia_diagnostics(eta_small, 1, 1, cbind(3, 5), eta_small)$rd()
expect_true(sum(counts) == 8)

get_internal <- function(x) getFromNamespace(x, "inlaws")
derivatives <- get_internal(".dirichlet_derivatives")
jet_indices <- get_internal(".dirichlet_jets")
parameters <- get_internal(".dirichlet_parameters")

# Check packed products against the definition, including the constant,
# repeated indices and four distinct first derivatives.
for (q in c(1L, 3L, 6L)) {
  z <- jet_indices(q)
  expect_length(z$pairs, choose(q + 4, 4))
  for (j in seq_along(z$pairs)) {
    pair <- z$pairs[[j]]
    goal <- z$powers[j, ]
    left <- which(colSums(t(z$powers) > goal) == 0L)
    expect_identical(pair$left, left)
    sums <- z$powers[left, , drop = FALSE] + z$powers[pair$right, , drop = FALSE]
    expect_true(all(t(sums) == goal))
  }
}

# Independently differentiate each preceding order. This covers every mixed
# partial, repeated index, concentration cross-derivative and packing position.
set.seed(305)
for (q in 2:5) {
  jets <- jet_indices(q)
  eta <- matrix(rnorm(q), 1L)
  eta[, q] <- 1.4
  y <- matrix(seq_len(q) / sum(seq_len(q)), 1L)
  z <- derivatives(y, eta, 2.3, jets, 4L)
  for (r in 1:4) {
    indices <- which(jets$degree == r)
    for (j in seq_along(indices)) {
      a <- jets$powers[indices[j], ]
      k <- which(a > 0)[1L]
      a[k] <- a[k] - 1L
      h <- 1e-4
      ep <- em <- eta
      ep[, k] <- ep[, k] + h
      em[, k] <- em[, k] - h
      low <- function(e) {
        zz <- derivatives(y, e, 2.3, jets, r - 1L)
        if (r == 1L) {
          return(zz$l)
        }
        idx <- which(jets$degree == r - 1L)
        pos <- which(apply(jets$powers[idx, , drop = FALSE], 1L, function(b) {
          all(a == b)
        }))
        zz[[paste0("l", r - 1L)]][1L, pos]
      }
      expect_close(
        as.numeric(z[[paste0("l", r)]][1L, j]),
        (low(ep) - low(em)) / (2 * h),
        2e-6,
        info = paste("components", q, "order", r, "column", j)
      )
    }
  }
}

# Independent density and two-component beta likelihood, including constants.
y <- rbind(c(0.2, 0.3, 0.5), c(0.1, 0.6, 0.3))
e <- rbind(c(0.5, -0.7, 2), c(-0.2, 0.3, 1))
a <- parameters(e)$mu * parameters(e)$phi
reference <- sum(
  c(2, 0.5) *
    (lgamma(rowSums(a)) - rowSums(lgamma(a)) + rowSums((a - 1) * log(y)))
)
expect_close(derivatives(y, e, c(2, .5), jet_indices(3), 0)$l, reference)
p <- parameters(matrix(c(0.4, 2), 1))
expect_close(
  derivatives(
    matrix(c(.3, .7), 1),
    matrix(c(.4, 2), 1),
    1,
    jet_indices(2),
    0
  )$l,
  dbeta(.7, p$mu[2] * p$phi, p$mu[1] * p$phi, log = TRUE)
)

# Finite derivatives near the boundary and over a wide concentration range.
for (phi in c(0.001, 1, 1e4)) {
  e <- matrix(c(-12, 2, log(phi)), 1)
  z <- derivatives(matrix(c(1e-8, 0.3, 0.7 - 1e-8), 1), e, 1, jet_indices(3), 4)
  expect_true(all(is.finite(unlist(z))), info = paste("precision", phi))
}
# The tiny shape contributes log(alpha) plus negligible corrections.
tiny <- derivatives(
  matrix(c(0.3, 0.3, 0.4), 1),
  matrix(c(0, -200, 2), 1),
  1,
  jet_indices(3),
  4L
)
expect_true(all(is.finite(unlist(tiny))))
expect_close(tiny$l1[1, 2], 1)
expect_close(tiny$l4[1, mgcv::trind.generator(3)$i4[2, 2, 2, 2]], 0)
z <- derivatives(
  y,
  rbind(c(0.5, -0.7, 2), c(1000, -1000, 1000)),
  c(1, 0),
  jet_indices(3),
  4
)
expect_true(all(is.finite(unlist(z))))
expect_true(all(z$l1[2, ] == 0))
expect_identical(
  derivatives(
    y[1, , drop = FALSE],
    matrix(c(0, 0, 1000), 1),
    1,
    jet_indices(3),
    0
  )$l,
  -Inf
)

source("helpers-dirichlet.R", local = TRUE)

# Fit separate smooths to both log ratios and log concentration.
# Compare predicted compositions and concentration against the simulation.
b <- gam(
  list(y ~ s(x, k = 6), ~ s(x, k = 5), ~ s(z, k = 4)),
  data = dat,
  family = dirichlet(2),
  method = "REML"
)
expect_identical(b$outer.info$conv, "full convergence")
expect_true(is.finite(as.numeric(logLik(b))))
expect_true(is.na(b$deviance))
expect_true(is.na(b$null.deviance))
expect_true(all(is.finite(vcov(b))))
pr <- predict(b, type = "response", se.fit = TRUE)
expect_identical(b$family$data$component.names, colnames(y))
expect_true(all(pr$fit > 0))
expect_true(max(abs(rowSums(pr$fit) - 1)) < 1e-14)
expect_true(all(pr$se.fit > 0))
expect_true(all(is.finite(pr$se.fit)))
expect_true(sqrt(mean((pr$fit - parameters(eta)$mu)^2)) < 0.06)
expect_true(sqrt(mean((predict(b, type = "link")[, 3] - eta[, 3])^2)) < 0.4)

# Numerical prediction Jacobian against the entire coefficient covariance.
nd <- dat[1:3, ]
X <- predict(b, newdata = nd, type = "lpmatrix")
fam <- b$family
beta <- coef(b)
J <- matrix(0, 3 * 3, length(beta))
for (j in seq_along(beta)) {
  bp <- bm <- beta
  bp[j] <- bp[j] + 1e-5
  bm[j] <- bm[j] - 1e-5
  J[, j] <- as.vector(
    (fam$predict(fam, X = X, beta = bp)$fit -
      fam$predict(fam, X = X, beta = bm)$fit) /
      2e-5
  )
}
se <- matrix(sqrt(rowSums((J %*% vcov(b)) * J)), 3, 3)
expect_close(
  unname(predict(b, newdata = nd, type = "response", se.fit = TRUE)$se.fit),
  se
)
expect_close(
  unname(predict(b, newdata = nd[1, , drop = FALSE], type = "response")),
  unname(pr$fit[1, , drop = FALSE])
)

# Coefficient MLE agrees with an independent optimization of the density.
u <- gam(
  list(y ~ x, ~x, ~z),
  data = dat,
  family = dirichlet(2),
  method = "REML"
)
Xm <- model.matrix(~x, dat)
Xp <- model.matrix(~z, dat)
objective <- function(beta) {
  p <- parameters(cbind(Xm %*% beta[1:2], Xm %*% beta[3:4], Xp %*% beta[5:6]))
  a <- p$mu * p$phi
  -sum(lgamma(rowSums(a)) - rowSums(lgamma(a)) + rowSums((a - 1) * log(y)))
}
opt <- optim(
  coef(u) + 0.05,
  objective,
  method = "BFGS",
  control = list(reltol = 1e-11, maxit = 500)
)
expect_true(opt$convergence == 0)
expect_close(unname(coef(u)), unname(opt$par), 2e-4)
expect_close(as.numeric(logLik(u)), -opt$value, 1e-7)

# Beta reduction with a single mean predictor and estimated constant precision.
bdat <- data.frame(x = x, p = y[, 2] / (y[, 1] + y[, 2]))
bdat$yy <- cbind(1 - bdat$p, bdat$p)
bb <- gam(p ~ x, data = bdat, family = betar(), method = "ML")
bd <- gam(list(yy ~ x, ~1), data = bdat, family = dirichlet(), method = "REML")
expect_close(
  as.numeric(predict(bb, type = "response")),
  as.numeric(predict(bd, type = "response")[, 2]),
  2e-4
)
expect_close(as.numeric(exp(coef(bd)[3])), bb$family$getTheta(TRUE), 2e-3)

# Adding offsets in the span of the model matrix shifts the slopes
# while leaving fitted compositions unchanged.
dat$o1 <- 0.2 * x
dat$o2 <- -0.3 * x
dat$o3 <- 0.4 * z
of <- gam(
  list(y ~ x + offset(o1), ~ x + offset(o2), ~ z + offset(o3)),
  data = dat,
  family = dirichlet(2),
  method = "REML"
)
expect_close(
  unname(predict(of, type = "response")),
  unname(predict(u, type = "response")),
  1e-5
)

# Trace of the twice differentiated coefficient Hessian with overlapping
# predictor blocks. A finite difference on the assembled Hessian exercises
# the matrix contraction independently of the observation derivative tests.
set.seed(42)
X <- matrix(rnorm(60), 15L)
attr(X, "lpi") <- list(1:2, 2:3, 3:4)
yy <- matrix(rgamma(45, 2), 15L)
yy <- yy / rowSums(yy)
beta <- c(0.1, -0.2, 0.3, 0.6)
d1b <- matrix(c(0.1, 0.3, 0.2, 0.15), 4L)
d2b <- matrix(c(0.1, 0.2, 0.07, 0.05), 4L)
f <- dirichlet(2)
ll <- function(t, order) {
  f$ll(
    yy,
    X,
    beta + d1b[, 1L] * t + d2b[, 1L] * t^2 / 2,
    rep(1, nrow(yy)),
    f,
    deriv = order,
    d1b = d1b,
    d2b = d2b,
    fh = eigen(diag(4), symmetric = TRUE),
    D = rep(1, 4)
  )
}
h <- 2e-4
expect_close(
  ll(0, 4)$trHid2H,
  sum(diag(ll(h, 1)$lbb - 2 * ll(0, 1)$lbb + ll(-h, 1)$lbb)) / h^2,
  1e-5
)

# The rd callback consumes link-scale predictors and returns a simplex matrix.
set.seed(31)
sim <- b$family$rd(fitted(b), NULL, 1)
expect_identical(colnames(sim), colnames(y))
one <- fitted(b)[1, , drop = FALSE]
restored <- unserialize(serialize(b$family, NULL))
expect_identical(colnames(restored$rd(one, NULL, 1)), colnames(y))
bound <- restored$gratia_diagnostics(one, 1, 1, y[1, , drop = FALSE], one)
expect_identical(colnames(bound$rd()), colnames(y))
expect_null(colnames(dirichlet(2)$rd(one, NULL, 1)))
expect_identical(dim(sim), c(as.integer(n), 3L))
expect_true(max(abs(rowSums(sim) - 1)) < 1e-14)
set.seed(31)
expect_close(sim, b$family$rd(predict(b, type = "link"), NULL, 1))

# Repeated draws at fixed parameters should have the Dirichlet moments.
set.seed(81)
et <- matrix(rep(c(0.3, -0.5, log(10)), each = 15000), 15000)
draw <- dirichlet(2)$rd(et, NULL, 1)
pm <- parameters(et)$mu[1, ]
expect_close(colMeans(draw), pm, .006)
expect_close(apply(draw, 2, var), pm * (1 - pm) / 11, .002)

# Residuals and simulated QQ diagnostics use the same scalar discrepancy.
expect_close(unname(residuals(b, type = "response")), unname(y - pr$fit))
expect_length(residuals(b, type = "pearson"), n)
# tinytest provides a temporary graphics device for this QQ plot.
qq.gam(b, type = "pearson", rep = 5)
expect_error(residuals(b), "deviance residuals are undefined")

# Validation errors are informative and happen before fitting.
for (bad in list(0, -1, 1.5, NA_real_, Inf, c(1, 2), "2")) {
  expect_error(
    dirichlet(bad),
    "positive integer",
    info = paste("invalid", paste(bad, collapse = ", "))
  )
}
fitbad <- function(yy, ww = rep(1, nrow(yy))) {
  dd <- data.frame(x = seq_len(nrow(yy)), w = ww)
  dd$y <- yy
  gam(
    list(y ~ 1, ~1, ~1),
    data = dd,
    weights = w,
    family = dirichlet(2),
    method = "REML"
  )
}
yy <- y
yy[1, ] <- c(0, 0.5, 0.5)
expect_error(fitbad(yy), "strictly between")
yy <- y
yy[1, 1] <- Inf
expect_error(fitbad(yy), "finite")
expect_error(fitbad(y * 0.9), "sum to one")
expect_error(fitbad(y[, 1:2]), "K \\+ 1 columns")
expect_error(fitbad(y, rep(0, n)), "positive weight")
expect_error(fitbad(y, rep(-1, n)), "negative|nonnegative")
expect_error(
  gam(list(y ~ 1, ~1), family = dirichlet(2), data = dat),
  "formula|predictor"
)
expect_error(
  bam(list(y ~ x, ~x, ~1), family = dirichlet(2), data = dat),
  "general families not supported"
)
# Rounding-level discrepancies are normalized, without changing observations otherwise.
bn <- fitbad(y * (1 + 1e-10))
expect_close(unname(bn$y), unname(y))
