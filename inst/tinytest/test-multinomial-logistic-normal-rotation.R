source("helpers.R", local = TRUE)
pilot <- getFromNamespace(".mln_factor_pilot_matrix", "inlaws")
anchors <- getFromNamespace(".mln_factor_anchors", "inlaws")
triangular <- getFromNamespace(".mln_factor_triangular", "inlaws")
rotation <- getFromNamespace(".mln_factor_rotation", "inlaws")
start <- getFromNamespace(".mln_factor_start", "inlaws")

# The mean trend is orthogonal to the two simulated loading directions.
# Compare the two subspaces via the cosine of the larger principal angle.
set.seed(9182)
n <- 180L
J <- 9L
ref <- 4L
idx <- 2 * pi * seq_len(J) / J
b <- cbind(0.5 * sin(idx), 0.4 * cos(idx))
x <- seq(-1, 1, length.out = n)
trend <- 1.7 * outer(sin(3 * x), sin(2 * idx))
off <- lapply(seq_len(J)[-ref], function(j) trend[, j] - trend[, ref])
logits <- trend + tcrossprod(matrix(rnorm(n * 2), n), b) +
  matrix(rnorm(n * J, sd = 0.17), n)
y <- t(vapply(seq_len(n), function(i) {
  drop(rmultinom(1L, 110L, exp(logits[i, ])))
}, integer(J)))
w <- rep(c(0, 0.5, 1), n / 3)
alignment <- function(B) {
  u <- matrix(0, J, 2)
  u[-ref, ] <- B
  product <- crossprod(qr.Q(qr(b)), qr.Q(qr(scale(u, scale = FALSE))))
  min(svd(product)$d)
}
d <- data.frame(x = x, w = w)
d$y <- y
for (f in list(multinomial_logistic_normal(J - 1L, rank = 2L, refcat = ref),
               multinomial_logistic_normal(J - 1L, rank = 2L, refcat = ref,
                                           dispersion = "category"),
               multinomial_logistic_normal(J - 1L, rank = 2L, refcat = ref,
                                           dispersion = rep(1:3, 3)),
               multinomial_logistic_normal(J - 1L, rank = 2L, refcat = ref, sigma = 0.17))) {
  form <- multinomial_logistic_normal_formula(y ~ s(x, k = 6), f)
  G <- gam(form, family = f, data = d, weights = w, method = "REML", fit = FALSE)
  trendB <- pilot(y, w, f, G$X, G$offset)
  offsetB <- pilot(y, w, f, offset = off)
  nullB <- pilot(y, w, f)
  expect_true(alignment(trendB) > 0.9)
  expect_true(alignment(offsetB) > 0.9)
  expect_true(alignment(nullB) < 0.25)
  altered <- y
  altered[w == 0, ] <- 10
  expect_identical(trendB, pilot(altered, w, f, G$X, G$offset))

  f <- f$preinitialize(G)$family
  expect_identical(f$anchors, anchors(trendB))
  expect_identical(f$loading.start, triangular(trendB, f$anchors)[f$loading.map])
  expect_identical(start(y, w, f, G$X, G$offset), f$loading.start)
  null <- triangular(nullB, f$anchors)
  expect_identical(start(y, w, f), null[f$loading.map])
}

# Even perfectly flat counts should yield independent starting directions.
seed <- .Random.seed
B <- pilot(matrix(2L, 10, J), NULL, f)
expect_identical(.Random.seed, seed)
expect_true(qr(B)$rank == 2L)
expect_true(all(diag(triangular(B, anchors(B))[anchors(B), ]) > 0))

# Pivoting selects long, independent contrasts over short or collinear ones.
B <- rbind(c(0.01, 0), c(0, -0.5), c(-1.5, 0), c(1, 0.1))
expect_identical(anchors(B), c(3L, 2L))
Q <- matrix(c(0.6, 0.8, -0.8, 0.6), 2)
expect_identical(anchors(B %*% Q), anchors(B))
T0 <- triangular(B, anchors(B))
expect_numeric_equal(T0, triangular(B %*% Q, anchors(B)), 1e-12)
expect_numeric_equal(tcrossprod(T0), tcrossprod(B), 1e-12)
expect_true(T0[3L, 2L] == 0 && T0[3L, 1L] > 0 && T0[2L, 2L] > 0)
weak <- triangular(B, c(1L, 3L))
expect_true(all(diag(weak[c(1L, 3L), ]) > 0))

# Include the reference and an extra row exactly at the column means.
B <- rbind(T0, 0, colMeans(rbind(T0, 0)))
rownames(B) <- letters[seq_len(nrow(B))]
target <- sweep(B %*% Q, 2, c(1, -3), "+")
centred <- scale(B, scale = FALSE)
expect_identical(rotation(B, "triangular"), diag(2))
for (type in c("principal", "varimax", "procrustes")) {
  A <- rotation(B, type, if (type == "procrustes") target)
  expect_numeric_equal(crossprod(A), diag(2), 1e-12)
  expect_numeric_equal(tcrossprod(B %*% A), tcrossprod(B), 1e-12)
  shifted <- sweep(B, 2L, B[4L, ], "-")
  A1 <- rotation(shifted, type, if (type == "procrustes") target)
  expect_numeric_equal(A, A1, 1e-10)
}
axes <- centred %*% rotation(B, "principal")
expect_numeric_equal(crossprod(axes), diag(svd(centred)$d^2), 1e-12)
expected <- varimax(centred, normalize = FALSE)$rotmat
expect_numeric_equal(abs(crossprod(rotation(B, "varimax"), expected)), diag(2), 1e-10)
expect_numeric_equal(rotation(B, "procrustes", target), Q, 1e-12)
expect_error(rotation(B, "procrustes"), "target")
expect_error(rotation(B, "procrustes", target[-1L, ]), "target")
expect_error(rotation(B, "procrustes", target[6:1, ]), "category order")
expect_error(rotation(B, "unused"), "rotation")
