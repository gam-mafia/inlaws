library("inlaws")

derivatives <- getFromNamespace(".multinomial_deriv", "inlaws")
probabilities <- getFromNamespace(".multinomial_prob", "inlaws")
near <- function(actual, expected, tol = 1e-9) {
  stopifnot(length(actual) == length(expected),
            all(abs(actual - expected) <= tol * (1 + abs(expected))))
}

# Compare the complete likelihood and each packed derivative with independent
# likelihood values or finite differences of the preceding derivative.
column <- function(tri, index) {
  if (length(index) == 1L) return(index)
  do.call(`[`, c(list(tri[[paste0("i", length(index))]]), as.list(index)))
}
mass <- function(y, eta) {
  vapply(seq_len(nrow(y)), function(i) {
    stats::dmultinom(y[i, ], prob = exp(c(0, eta[i, ])), log = TRUE)
  }, numeric(1))
}

set.seed(503)
for (K in c(1L, 2L, 4L)) {
  y <- matrix(sample(0:18, 5 * (K + 1), replace = TRUE), 5)
  y[1, 1] <- 0
  y[2, ] <- c(1, rep(0, K))
  eta <- matrix(rnorm(5 * K), 5)
  w <- c(1, .4, 2, 0, 1)
  tri <- mgcv::trind.generator(K, reverse = FALSE)
  z <- derivatives(y, eta, w, order = 4L)
  expected <- mass(y, eta)
  near(z$l0, expected, 1e-12)
  near(z$l, sum(w * expected), 1e-12)
  for (d in 1:4) {
    ld <- z[[paste0("l", d)]]
    stopifnot(identical(dim(ld), c(5L, as.integer(choose(K + d - 1, d)))),
              all(ld[4, ] == 0))
  }
  h <- 1e-4
  for (j in seq_len(K)) {
    ep <- em <- eta
    ep[, j] <- ep[, j] + h
    em[, j] <- em[, j] - h
    near(z$l1[, j], w * (mass(y, ep) - mass(y, em)) / (2 * h), 2e-6)
    pp <- derivatives(y, ep, w, order = 3L)
    mm <- derivatives(y, em, w, order = 3L)
    for (d in 1:3) {
      tuples <- as.matrix(expand.grid(rep(list(seq_len(K)), d)))
      tuples <- tuples[apply(tuples, 1, function(index) all(diff(index) >= 0)),
                       , drop = FALSE]
      low <- paste0("l", d)
      high <- paste0("l", d + 1L)
      for (i in seq_len(nrow(tuples))) {
        from <- column(tri, tuples[i, ])
        to <- column(tri, sort(c(tuples[i, ], j)))
        near(z[[high]][, to], (pp[[low]][, from] - mm[[low]][, from]) / (2 * h), 2e-6)
      }
    }
  }
}

# A dominant category still contributes its small log probability and
# Bernoulli derivatives when the probability itself rounds to one.
eta <- matrix(c(40, -40), ncol = 1)
y <- rbind(c(0, 11), c(3, 0))
z <- derivatives(y, eta, order = 4L)
tiny <- stats::plogis(-40)
variance <- tiny * (1 - tiny)
expected <- cbind(-log1p(exp(-40)), c(tiny, -tiny), -variance,
                  c(1, -1) * variance * (1 - 2 * tiny), -variance * (1 - 6 * variance))
actual <- cbind(z$l0, z$l1, z$l2, z$l3, z$l4)
stopifnot(all(abs(actual / (expected * rowSums(y)) - 1) < 1e-12))

# Evaluate finite log probabilities after the corresponding probabilities
# underflow. A zero count in that category contributes zero.
eta <- rbind(c(1000, -1000), c(1000, -1000), c(Inf, NaN))
y <- rbind(c(0, 10, 0), c(0, 9, 1), c(0, 1, 1))
pr <- probabilities(eta[1, , drop = FALSE])
stopifnot(identical(as.vector(pr$p), c(0, 1, 0)),
          identical(as.vector(pr$logp), c(-1000, 0, -2000)))
z <- derivatives(y, eta, c(1, 2, 0), order = 4L)
near(z$l0[1:2], c(0, log(10) - 2000))
near(z$l, 2 * z$l0[2])
stopifnot(all(vapply(z[paste0("l", 1:4)], function(x) all(x[3, ] == 0), logical(1))))

# Near the mode, the large factorial terms and probability powers cancel.
# Independent binomial factorizations avoid that loss of precision.
y <- rbind(c(5e15, 5e15, 0), c(1e14 - 1, 1, 0), c(6e13, 3e13, 1e13))
eta <- rbind(c(0, -1000), c(-log(1e14 - 1), -1000), log(c(3, 1) / 6))
expected <- c(dbinom(5e15, 1e16, 0.5, log = TRUE),
              dbinom(1, 1e14, 1e-14, log = TRUE),
              dbinom(6e13, 1e14, 0.6, log = TRUE) +
                dbinom(1e13, 4e13, 0.25, log = TRUE))
near(derivatives(y, eta, order = 0L)$l0, expected, 1e-12)

# A large row also needs finite log mass when an observed probability
# underflows, and must sum the tiny failure mass when no failure was observed.
y <- rbind(c(2e6 - 1, 1), c(1e14, 0))
eta <- matrix(c(-1000, -746), ncol = 1)
z <- derivatives(y, eta, order = 0L)$l0
near(z[1], log(2e6) - 1000, 1e-12)
stopifnot(abs(z[2] / -exp(log(1e14) - 746) - 1) < 1e-12)
