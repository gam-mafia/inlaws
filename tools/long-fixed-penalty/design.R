# A fully representable mean curve, with the c smooth anchored at x = 0.5.
design <- function(model, n, shape = "curve") {
  x <- seq(0, 1, length.out = n)
  knots <- seq(0, 1, length.out = 6)
  curve <- if (shape == "linear") {
    x - 0.5
  } else {
    splinefun(knots, sin(2 * pi * knots), method = "natural")(x)
  }
  eta <- cbind(0, -0.1, -0.25 + 0.8 * curve)
  prob <- exp(eta) / rowSums(exp(eta))
  g <- data.frame(
    id = rep(seq_len(n), each = 3),
    taxon = factor(rep(letters[1:3], n)),
    x = rep(x, each = 3),
    v = rep(c(0, 0, 1), n),
    y = 1
  )
  dm <- model == "dm"
  fam <- if (dm) dirmult_long else multinomial_long
  f <- y ~ taxon + s(x, by = v, bs = "cr", k = 6, pc = 0.5)
  if (dm) {
    f <- list(f, ~1)
  }
  G <- gam(
    f,
    data = g,
    family = fam(g$id, g$taxon),
    knots = list(x = knots),
    method = "REML",
    fit = FALSE
  )
  X <- G$X
  R <- rep(0, ncol(X))
  if (dm) {
    j <- attr(X, "lpi")[[2]]
    R[j] <- 1
    stopifnot(length(j) == 1, all(X[, j] == 1))
    X[, j] <- 0
  }
  b <- qr.solve(rbind(X, R), c(t(eta), if (dm) log(12) else 0))
  stopifnot(
    max(abs(X %*% b - c(t(eta)))) < 1e-10,
    max(abs(sum(R * b) - if (dm) log(12) else 0)) < 1e-10
  )
  S <- matrix(0, ncol(X), ncol(X))
  j <- G$off[1] + seq_len(nrow(G$S[[1]])) - 1
  S[j, j] <- G$S[[1]]
  stopifnot(length(G$S) == 1L, qr(S)$rank == 4L, ncol(X) == 7L + dm)
  if (shape == "linear") {
    stopifnot(max(abs(S %*% b)) < 1e-10)
  }
  list(
    model = model,
    dm = dm,
    shape = shape,
    n = n,
    N = 60L,
    x = x,
    truth = prob,
    G = G,
    X = X,
    R = R,
    beta = b,
    S = S
  )
}

draw <- function(d) {
  p <- d$truth
  if (d$dm) {
    p[] <- rgamma(length(p), 12 * p)
    p <- p / rowSums(p)
  }
  a <- rbinom(d$n, d$N, p[, 1])
  b <- rbinom(d$n, d$N - a, p[, 2] / (p[, 2] + p[, 3]))
  c(rbind(a, b, d$N - a - b))
}

# The three sitewise targets and their first derivatives.
targets <- function(d, beta) {
  eta <- matrix(drop(d$X %*% beta), ncol = 3, byrow = TRUE)
  p <- exp(eta) / rowSums(exp(eta))
  b <- d$X[seq(2, nrow(d$X), 3), , drop = FALSE]
  c <- d$X[seq(3, nrow(d$X), 3), , drop = FALSE]
  m <- b * p[, 2] + c * p[, 3]
  pc <- (c - m) * p[, 3]
  list(
    value = cbind(log_ca = eta[, 3], p_c = p[, 3], diff_ca = p[, 3] - p[, 1]),
    L = rbind(c, pc, pc + m * p[, 1])
  )
}
