expect_close <- function(actual, expected, tol = 1e-6, info = NA_character_) {
  expect_identical(dim(actual), dim(expected), info = info)
  expect_true(all(is.finite(actual)), info = info)
  expect_true(all(is.finite(expected)), info = info)
  expect_true(
    max(abs(actual - expected) / pmax(1, abs(expected))) < tol,
    info = info
  )
}


# Stan's full-density formula using the scale matrix and a dense solve.
log_density <- function(y, eta, min.df = 3) {
  D <- ncol(y)
  location <- seq_len(D)
  log_scale <- D + location
  vapply(
    seq_len(nrow(y)),
    function(i) {
      raw <- diag(D)
      raw_t <- t(raw)
      raw_t[upper.tri(raw_t)] <- eta[i, (2L * D + 2L):ncol(eta)]
      raw <- t(raw_t)
      L <- raw * (exp(eta[i, log_scale]) / sqrt(rowSums(raw^2)))
      scale <- tcrossprod(L)
      v <- y[i, ] - eta[i, location]
      delta <- sum(v * solve(scale, v))
      nu <- min.df + exp(eta[i, 2L * D + 1L])
      lgamma((nu + D) / 2) -
        lgamma(nu / 2) -
        (D * log(nu * pi) + as.numeric(determinant(scale)$modulus)) / 2 -
        (nu + D) / 2 * log1p(delta / nu)
    },
    numeric(1L)
  )
}

# Generate independently of the family, with offsets in all types of
# predictor except correlation and a shared inverse chi-squared multiplier.
set.seed(5120)
n <- 180L
dat <- data.frame(
  x = runif(n),
  s1 = rnorm(n, sd = 0.05),
  s2 = rnorm(n, sd = 0.05),
  os = rnorm(n, sd = 0.04),
  od = rnorm(n, sd = 0.1),
  w = rep(c(0.75, 1, 1.25), length.out = n)
)
dat$w[5L] <- 0
location <- with(
  dat,
  cbind(1.4 * sin(2 * pi * x) + s1, 1.2 * cos(2 * pi * x) + s2)
)
scales <- with(dat, cbind(exp(-0.75 + 0.4 * x + os), 0.52))
nu <- 3 + exp(0.5 + dat$od)
rho <- 0.5
noise <- matrix(rnorm(2L * n), n) %*% chol(matrix(c(1, rho, rho, 1), 2L))
dat$y <- location + scales * noise / sqrt(rchisq(n, nu) / nu)
colnames(dat$y) <- c("a", "b")
fam <- mvt()

# The two location smooths have independent penalties. Only the first
# log scale varies with x. The last two intercepts describe the
# degrees of freedom (with an offset) and constant correlation.
form <- list(
  y ~ s(x, k = 6) + offset(s1),
  ~ s(x, k = 6) + offset(s2),
  ~ x + offset(os),
  ~1,
  ~ 1 + offset(od),
  ~1
)

fit_mvt <- function(method) {
  fit <- gam(form, data = dat, weights = w, family = mvt(), method = method)
  expect_identical(fit$method, method)
  expect_length(fit$sp, 2L)
  expect_true(all(is.finite(fit$sp) & fit$sp > 0))
  expect_true(all(is.finite(vcov(fit))))
  expect_true(is.finite(fit$gcv.ubre))
  expect_true(fit$outer.info$conv == "full convergence")
  if (method != "REML") {
    expect_identical(fit$family$qapprox, method == "QNCV")
    expect_true(is.finite(fit$NCV))
  }
  fit
}
