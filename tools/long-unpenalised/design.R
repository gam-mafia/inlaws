# Unpenalised long-format recovery study. Run from the Inlaws checkout.
settings <- expand.grid(
  model = c("mn", "dm"),
  design = c("intercept", "linear", "multi", "rare"),
  n = c(31L, 121L, 481L),
  stringsAsFactors = FALSE
)
settings$id <- with(settings, paste(model, design, n, sep = "_"))
settings$seed <- 819400L + seq_len(nrow(settings))

# Build the design for both the generator and independent reference fit.
design_data <- function(s) {
  n <- s$n
  dm <- s$model == "dm"
  linear <- s$design != "intercept"
  multi <- s$design %in% c("multi", "rare")
  x <- seq(-1, 1, length.out = n)
  z <- cos(pi * x)
  b0 <- -0.3
  c0 <- if (s$design == "rare") -3.6 else -0.6
  b <- c(b0, c0)
  nm <- c("b", "c")
  Xb <- cbind(rep(1, n), 0)
  Xc <- cbind(rep(0, n), 1)
  if (linear) {
    b <- c(b, 0.65, -0.5)
    nm <- c(nm, "bx", "cx")
    Xb <- cbind(Xb, x, 0)
    Xc <- cbind(Xc, 0, x)
  }
  if (multi) {
    b <- c(b, -0.4, 0.35)
    nm <- c(nm, "bz", "cz")
    Xb <- cbind(Xb, z, 0)
    Xc <- cbind(Xc, 0, z)
  }
  Z <- NULL
  if (dm) {
    Z <- cbind(matrix(0, n, length(b)), 1)
    Xb <- cbind(Xb, 0)
    Xc <- cbind(Xc, 0)
    b <- c(b, log(12))
    nm <- c(nm, "log_phi")
    if (multi) {
      Z <- cbind(Z, z)
      Xb <- cbind(Xb, 0)
      Xc <- cbind(Xc, 0)
      b <- c(b, 0.65)
      nm <- c(nm, "phi_z")
    }
  }
  names(b) <- nm
  odds <- cbind(1, exp(drop(Xb %*% b)), exp(drop(Xc %*% b)))
  p <- odds / rowSums(odds)
  phi <- if (dm) exp(drop(Z %*% b)) else NULL
  N <- if (multi) {
    rep(c(10L, 25L, 40L, 65L, 80L), length.out = n)
  } else {
    rep(60L, n)
  }
  list(
    id = s$id,
    dm = dm,
    n = n,
    x = x,
    z = z,
    N = N,
    Xb = Xb,
    Xc = Xc,
    Z = Z,
    beta = b,
    p = p,
    phi = phi
  )
}

draw <- function(d) {
  p <- d$p
  if (d$dm) {
    p[] <- rgamma(length(p), shape = d$phi * p)
    p <- p / rowSums(p)
  }
  # Successive binomials yield one joint draw per group with its own total.
  a <- rbinom(d$n, d$N, p[, 1])
  b <- rbinom(d$n, d$N - a, p[, 2] / (p[, 2] + p[, 3]))
  cbind(a, b, d$N - a - b)
}

setup <- function(s, d) {
  g <- data.frame(
    id = rep(seq_len(d$n), each = 3L),
    taxon = factor(rep(letters[1:3], d$n)),
    x = rep(d$x, each = 3L),
    z = rep(d$z, each = 3L),
    y = 1
  )
  g$xb <- g$x * (g$taxon == "b")
  g$xc <- g$x * (g$taxon == "c")
  g$zb <- g$z * (g$taxon == "b")
  g$zc <- g$z * (g$taxon == "c")
  multi <- s$design %in% c("multi", "rare")
  form <- if (multi) {
    y ~ taxon + xb + xc + zb + zc
  } else if (s$design == "linear") {
    y ~ taxon + xb + xc
  } else {
    y ~ taxon
  }
  if (d$dm) {
    form <- list(form, if (multi) ~z else ~1)
  }
  fam <- if (d$dm) {
    dirmult_long(g$id, g$taxon)
  } else {
    multinomial_long(g$id, g$taxon)
  }
  G <- gam(form, data = g, family = fam, method = "REML", fit = FALSE)
  # Verify that coefficient order and reference category match the generator.
  X <- G$X
  if (d$dm) {
    j <- attr(X, "lpi")[[2L]]
    Z <- 0 * X
    Z[, j] <- X[, j]
    stopifnot(all(Z == d$Z[g$id, ]))
    X[, j] <- 0
  }
  stopifnot(
    !length(G$S),
    all(X[g$taxon == "a", ] == 0),
    all(X[g$taxon == "b", ] == d$Xb),
    all(X[g$taxon == "c", ] == d$Xc)
  )
  G
}
