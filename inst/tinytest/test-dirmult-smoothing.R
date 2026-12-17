source("helpers.R", local = TRUE)

source("helpers-dirmult-smoothing.R", local = TRUE)
fam <- dirmult(2)

# Grouped deletions with differently sized, reordered and repeated prediction
# sets. Include the zero case weight and a non-unit gamma.
nei <- list(
  a = c(4, 5, 6, 11, 12, 13, 4, 5, 6, 19, 20, 21),
  ma = c(3, 6, 9, 12),
  d = c(5, 6, 13, 12, 6, 20),
  md = c(2, 4, 5, 6),
  jackknife = FALSE
)

# Compare outer derivatives against finite differences with a singleton
# coefficient block and a coefficient block shared across two predictors.
shared <- list(
  y ~ offset(o),
  ~ 1 + offset(-o),
  ~ 1 + offset(o / 2),
  1 + 2 ~ s(x, k = 5) - 1
)
G <- gam(shared, family = fam, data = d, weights = w, fit = FALSE)
nsp <- length(G$sp)
expect_true(nsp == 1L)
setup_penalty <- getFromNamespace("Sl.setup", "mgcv")
reparameterise <- getFromNamespace("Sl.initial.repara", "mgcv")
fit_gam <- getFromNamespace("gam.fit5", "mgcv")
Sl <- setup_penalty(G)
X <- reparameterise(Sl, G$X, both.sides = FALSE)
control <- gam.control(epsilon = 1e-10)
rho <- log(2)
start <- NULL
fit_at <- function(rho, score = "REML", deriv = 1L, qapprox = FALSE) {
  family <- fam
  family$qapprox <- qapprox
  fit_gam(
    X,
    G$y,
    rho,
    Sl,
    weights = G$w,
    offset = G$offset,
    deriv = deriv,
    family = family,
    scoreType = score,
    control = control,
    start = start,
    gamma = 1.2,
    nei = nei
  )
}
base <- fit_at(rho, deriv = 2L)
start <- base$coefficients
h <- 0.01
stencil <- c(1, -8, 8, -1) / (12 * h)
reml <- lapply(rho + h * c(-2, -1, 1, 2), fit_at)
expect_scaled_equal(
  base$REML1,
  sum(stencil * vapply(reml, function(f) f$REML, numeric(1))),
  tolerance = 5e-5
)
expect_scaled_equal(
  base$REML2,
  sum(stencil * vapply(reml, function(f) f$REML1, numeric(1))),
  tolerance = 1e-4
)

for (quad in c(FALSE, TRUE)) {
  base <- fit_at(rho, "NCV", qapprox = quad)
  pp <- fit_at(rho + h, "NCV", qapprox = quad)
  mm <- fit_at(rho - h, "NCV", qapprox = quad)
  expect_scaled_equal(
    base$NCV1,
    (as.numeric(pp$NCV) - as.numeric(mm$NCV)) / (2 * h),
    tolerance = 1e-4,
    info = if (quad) "QNCV" else "NCV"
  )
  if (!quad) {
    # Independently score the held-out count vectors, including normalization,
    # case weights and the weighted full-data correction for gamma.
    rows <- nei$d
    held_out <- attr(base$NCV, "eta.cv")
    logpmf <- function(eta) {
      y <- d$y[rows, , drop = FALSE]
      ex <- exp(cbind(0, eta[, 1:2, drop = FALSE]))
      phi <- exp(eta[, 3L])
      alpha <- phi * ex / rowSums(ex)
      N <- rowSums(y)
      lgamma(N + 1) -
        rowSums(lgamma(y + 1)) +
        lgamma(phi) -
        lgamma(phi + N) +
        rowSums(lgamma(alpha + y) - lgamma(alpha))
    }
    v <- d$w[rows] *
      (1.2 *
        logpmf(held_out) -
        0.2 * logpmf(base$linear.predictors[rows, , drop = FALSE]))
    expect_scaled_equal(
      base$NCV,
      -sum(v),
      tolerance = 1e-10,
      info = if (quad) "QNCV" else "NCV"
    )
  }
}
