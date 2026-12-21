source("helpers.R", local = TRUE)
for (bad in list(0, 3, 6, 4.5, NA, Inf, "4", numeric(), 4:5, matrix(4))) {
  expect_error(multinomial_logistic_normal(5, rank = 3, sparse_level = bad),
               "sparse_level")
}
for (rank in 0:2)
  expect_error(multinomial_logistic_normal(5, rank = rank, sparse_level = 4), "rank")
expect_error(multinomial_logistic_normal(5, rank = 3, factor_nodes = 7,
                                         sparse_level = 4), "factor_nodes")
expect_true(is.null(multinomial_logistic_normal(5, rank = 3)$sparse.grid))

sparse_grid <- getFromNamespace(".mln_sparse_grid", "inlaws")
for (level in 4:5) {
  grid <- sparse_grid(level)
  x <- grid$nodes
  w <- grid$weights
  expect_identical(dim(x), c(if (level == 4L) 297L else 513L, 3L))
  expect_true(!anyDuplicated(x) && all(w != 0) && any(w < 0))
  expect_true(abs(sum(w) - 1) < 1e-13)

  # A separate sign reversal on any coordinate preserves the weighted
  # grid, so every monomial with an odd exponent integrates to zero.
  sort_rows <- function(x) order(x[, 1L], x[, 2L], x[, 3L])
  ix <- sort_rows(x)
  for (j in 1:3) {
    flipped <- x
    flipped[, j] <- -x[, j]
    other <- sort_rows(flipped)
    expect_identical(x[ix, ], flipped[other, ])
    expect_identical(w[ix], w[other])
  }

  # The minimum levels for powers 0, 2, 4 and 6 through 14 are
  # respectively 0, 1, 1 and 2. Check all supported mixed even moments.
  powers <- as.matrix(expand.grid(0:7, 0:7, 0:7))
  cost <- c(0L, 1L, 1L, rep(2L, 5L))
  keep <- rowSums(matrix(cost[powers + 1L], ncol = 3L)) <= level
  moments <- cumprod(c(1, seq(1, 13, 2)))
  terms <- w
  for (j in 1:3) {
    norm <- sweep(outer(x[, j]^2, 0:7, "^"), 2L, moments, "/")
    terms <- terms * norm[, powers[keep, j] + 1L]
  }
  expect_true(max(abs(colSums(terms) - 1)) < 1e-10)
}

# For larger grids check every coordinate and mixed products that use
# the whole level budget, including the last axis.
sizes <- rbind(c(753L, 1809L, 3537L), c(1561L, 4353L, 11673L))
for (r in 4:5) {
  limit <- if (r == 4L) 26L else 13L
  f <- multinomial_logistic_normal(r, rank = r, sigma = 0, factor_nodes = limit)
  expect_identical(f$factor_nodes, limit)
  expect_identical(f$nlp, as.integer(r + choose(r + 1L, 2L)))
  expect_error(multinomial_logistic_normal(r, rank = r, sigma = 0,
    factor_nodes = limit + 1L), "factor_nodes")
  expect_error(multinomial_logistic_normal(r, rank = r), "Too many")
  for (bad in c(3, 7))
    expect_error(multinomial_logistic_normal(r + 1L, rank = r, sparse_level = bad),
                 "sparse_level")
  for (level in 4:6) {
    grid <- sparse_grid(level, r)
    x <- grid$nodes
    w <- grid$weights
    expect_identical(dim(x), c(sizes[r - 3L, level - 3L], r))
    expect_true(!anyDuplicated(x) && all(w != 0) && any(w < 0))
    expect_true(abs(sum(w) - 1) < 1e-12)
    expect_max_error(crossprod(x, w * x), diag(r), 1e-11)
    expect_max_error(colSums(w * x^6), rep(15, r), 1e-10)
    moment <- x[, r]^6 * x[, 1L]^6
    if (level >= 5L) moment <- moment * x[, 2L]^2
    if (level >= 6L) moment <- moment * x[, 3L]^2
    expect_max_error(sum(w * moment), 225, 1e-9)
  }
}

# Cancellation is assessed per row, after shifting the log weights.
normalise <- getFromNamespace(".mln_normalise", "inlaws")
signed <- getFromNamespace(".mln_signed", "inlaws")
post <- signed(normalise(1000 + log(c(7, 5, 3, 2)), 2L), c(1, -1))
expect_max_error(post$logmass - 1000, log(c(4, 3)), 1e-12)
expect_max_error(post$prob, cbind(c(7 / 4, 5 / 3), c(-3 / 4, -2 / 3)), 1e-12)
for (a in c(1, 1 + 1e-12, 0.9))
  expect_error(signed(normalise(log(c(3, a, 1, 1)), 2L), c(1, -1)), "unstable")

# Compare signed integration in one pass, across slices that straddle the
# sign boundary, and in the R implementation of the conditional moments.
evaluate <- getFromNamespace(".mln_factor_deriv", "inlaws")
blocks <- getFromNamespace(".mln_cache_blocks", "inlaws")
compare <- function(level) {
  old <- options(inlaws.mln.stage = 8L)
  on.exit(options(old))
  f <- multinomial_logistic_normal(5, rank = 3, sparse_level = level, nodes = 9,
                                  refcat = 2L, anchors = c(4, 6, 1), ncv_block_size = 3)
  m <- if (level == 4L) 297L else 513L
  bytes <- 3 * (choose(f$nlp + 2, 3) + m * 4) * 8
  f$ncv.cache <- (bytes - 1) / 2^20
  expect_equal(blocks(f, 9L), 0)
  f$ncv.cache <- bytes / 2^20
  expect_equal(blocks(f, 9L), 1)
  y <- matrix(0:17 %% 7, 3L)
  eta <- matrix(sin(seq_len(3L * f$nlp)) / 5, 3L)
  eta[, 6L] <- log(c(0.13, 0.21, 0.3))
  A <- matrix(cos(seq_len(3L * choose(f$nlp + 1L, 2L))), 3L)
  for (k in 0:4) {
    calc <- function(limit) {
      evaluate(y, eta, c(0.5, 0, 1.3), f, min(k, 3L), scores = TRUE,
               metric = if (k == 4L) A, max_entries = limit)
    }
    ref <- calc(Inf)
    sliced <- calc(3000L)
    expect_identical(names(sliced), names(ref))
    expect_reference_equal(unlist(sliced), unlist(ref), 2e-10)
    if (k == 3L) {
      options(inlaws.mln.stage = 0L)
      slow <- calc(Inf)
      options(inlaws.mln.stage = 8L)
      expect_reference_equal(unlist(slow), unlist(ref), 2e-9)
    }
  }
  # Zero loadings yield independent logits and a standard normal posterior.
  eta[, 7:f$nlp] <- 0
  z <- evaluate(y, eta, rep(1, 3), f, 0L, scores = TRUE)
  base <- multinomial_logistic_normal(5, refcat = 2L, nodes = 9)
  mass <- base$ll(y, NULL, NULL, NULL, base, eta = eta[, 1:6])$l0
  expect_max_error(z$l0, mass, 1e-10)
  expect_true(max(abs(z$scores$mean)) < 1e-10)
  expect_max_error(z$scores$covariance[1L, , ], diag(3), 1e-10)
}
compare(4L)
compare(5L)
