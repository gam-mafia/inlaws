source("helpers.R", local = TRUE)
evaluate <- getFromNamespace(".mln_factor_deriv", "inlaws")

# Independent reference for the joint probability and its full gradient.
# Build a fixed normal rule from the Hermite recurrence, then integrate
# the multinomial score under the prior without posterior adaptation.
check_mass <- function(r) {
  J <- r + 1L
  y <- c(2, 0, 1, 3, 1, 2)[seq_len(J)]
  mu <- seq(-0.3, 0.4, length.out = J)
  load <- rbind(0, 0.13 * diag(r) + outer(sin(1:r), cos(1:r)) / 40)
  H <- matrix(0, 7L, 7L)
  H[cbind(1:6, 2:7)] <- sqrt(1:6)
  gh <- eigen(H + t(H), symmetric = TRUE)
  ix <- as.matrix(expand.grid(rep(list(1:7), r)))
  u <- matrix(gh$values[ix], ncol = r)
  w <- exp(rowSums(matrix(log(gh$vectors[1L, ]^2)[ix], ncol = r)))
  constant <- lgamma(sum(y) + 1) - sum(lgamma(y + 1))
  for (ref in c(1L, 3L)) {
    # Carry the Gaussian contrasts through a change of reference and
    # impose a lower triangular loading block in reverse anchor order.
    other <- seq_len(J)[-ref]
    anchors <- rev(other)
    B <- sweep(load[anchors, ], 2L, load[ref, ], "-")
    B <- t(chol(tcrossprod(B)))[r:1, ]
    map <- unname(which(B != 0, arr.ind = TRUE))
    eta <- c(mu[other] - mu[ref], B[map])
    reference <- function(par) {
      B[map] <- par[-seq_len(r)]
      logits <- sweep(tcrossprod(u, B), 2L, par[seq_len(r)], "+")
      rates <- exp(logits)
      denom <- 1 + rowSums(rates)
      mass <- w * exp(constant + drop(logits %*% y[other]) - sum(y) * log(denom))
      score <- sweep(-sum(y) * rates / denom, 2L, y[other], "+")
      post <- mass / sum(mass)
      list(l = log(sum(mass)), g = c(colSums(post * score), crossprod(score, u * post)[map]))
    }
    truth <- reference(eta)
    f <- multinomial_logistic_normal(r, rank = r, sigma = 0, refcat = ref,
      anchors = anchors, sparse_level = r + 1L)
    expect_identical(f$loading.map, map)
    z <- evaluate(rbind(y), rbind(eta), 1, f, 3L)
    expect_max_error(z$l, truth$l, 1e-10)
    expect_max_error(z$l1[1L, ], truth$g, 1e-8)
    if (ref == 1L) baseline <- z$l else expect_max_error(z$l, baseline, 1e-10)

    # Differentiate the independent score in a direction that changes
    # all loading columns. Compare H v and T[v,v] with packed derivatives.
    v <- cos(seq_along(eta)) / sqrt(length(eta))
    h <- 0.0005
    plus <- reference(eta + h * v)$g
    minus <- reference(eta - h * v)$g
    p <- length(eta)
    hess <- matrix(z$l2[1L, f$tri$i2], p)
    third <- matrix(z$l3[1L, f$tri$i3], p)
    expect_max_error(hess %*% v, (plus - minus) / (2 * h), 1e-6)
    expect_max_error(third %*% c(outer(v, v)), (plus + minus - 2 * truth$g) / h^2, 1e-5)
  }
}
check_mass(4L)
check_mass(5L)

# Exercise every axis, a free non-anchor row and a log SD. Compare
# signed slices with the complete grid, including a direct REML trace.
check_slices <- function(r) {
  f <- multinomial_logistic_normal(r + 1L, rank = r, sparse_level = r, nodes = 9L)
  p <- f$nlp
  y <- rbind(c(0, 2, 3, 1, 4, 0, 2)[seq_len(r + 2L)])
  eta <- rbind(0.18 * sin(seq_len(p)))
  eta[1L, r + 2L] <- log(0.25)
  fit <- function(limit, metric = NULL)
    evaluate(y, eta, 1.3, f, 3L, metric = metric, max_entries = limit)
  z <- fit(Inf)
  f$nthreads <- 2L
  sliced <- fit(20000L)
  expect_reference_equal(unlist(sliced), unlist(z), 2e-9)
  A <- rbind(cos(seq_len(choose(p + 1L, 2L))))
  direct <- fit(20000L, A)
  expected <- matrix(z$l3[1L, f$tri$i3], p) %*% A[1L, f$tri$i2]
  expect_reference_equal(direct$contracted[1L, ], drop(expected), 2e-9)
}
check_slices(4L)
check_slices(5L)

# Setting the last loading to zero recovers the rank-four product
# integral. Its posterior for the omitted score stays standard normal.
y <- rbind(c(0, 2, 1, 4, 0, 3))
five <- multinomial_logistic_normal(5L, rank = 5L, sigma = 0, factor_nodes = 5L)
four <- multinomial_logistic_normal(5L, rank = 4L, sigma = 0, factor_nodes = 5L)
eta <- rbind(0.18 * sin(seq_len(four$nlp)))
a <- evaluate(y, cbind(eta, 0), 1, five, 3L, scores = TRUE)
b <- evaluate(y, eta, 1, four, 3L)
j <- seq_len(four$nlp)
expect_reference_equal(a$l, b$l, 1e-11)
expect_reference_equal(a$l1[1L, j], b$l1[1L, ], 1e-11)
expect_reference_equal(a$l2[1L, five$tri$i2[j, j]], b$l2[1L, four$tri$i2], 1e-11)
expect_reference_equal(a$l3[1L, five$tri$i3[j, j, j]], b$l3[1L, four$tri$i3], 1e-11)
expect_reference_equal(a$scores$covariance[1L, 5L, ], c(0, 0, 0, 0, 1), 1e-11)
