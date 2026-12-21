source("helpers.R", local = TRUE)
f <- multinomial_logistic_normal(5L, rank = 3L, refcat = 2L,
                                   anchors = c(4, 6, 1))
expect_identical(f$anchors, c(3L, 5L, 1L))
expect_identical(f$factor_nodes, 7L)
expect_identical(f$nlp, 18L)
expect_identical(tabulate(f$loading.map[, 2L]), 5:3)
forms <- multinomial_logistic_normal_formula(y ~ x, f, scale = ~ z)
expect_length(forms, 18L)
expect_identical(forms[[6L]][[2L]], quote(z))
expect_true(all(vapply(forms[7:18], function(f) identical(f[[2L]], 1), TRUE)))
expect_identical(multinomial_logistic_normal(3, rank = 3, sigma = 0)$factor_nodes, 15L)
expect_identical(multinomial_logistic_normal(7, rank = 3, dispersion = "category")$n.sd, 8L)
expect_error(multinomial_logistic_normal(2, rank = 3, sigma = 0), "rank")
expect_error(multinomial_logistic_normal(3, rank = 3), "Too many")
expect_error(multinomial_logistic_normal(6, rank = 3, dispersion = "category"), "Too many")
for (bad in list(2:3, c(2, 2, 3), 2:5, c(2, 3, 7), c("a", "a", "b")))
  expect_error(multinomial_logistic_normal(5, rank = 3, anchors = bad), "anchors")
expect_error(multinomial_logistic_normal(5, rank = 3, anchors = 1:3), "reference")

# The triangular pilot must preserve all contrasts with non-degenerate
# anchors. A weak signal still needs three independent starting directions.
triangular <- getFromNamespace(".mln_factor_triangular", "inlaws")
anchors <- getFromNamespace(".mln_factor_anchors", "inlaws")
pilot <- getFromNamespace(".mln_factor_pilot_matrix", "inlaws")
y <- matrix(rep(c(3, 1, 4, 2, 6, 5), each = 8L), 8L)
B <- pilot(y, rep(1, nrow(y)), f)
a <- anchors(B)
L <- triangular(B, a)
expect_identical(qr(L)$rank, 3L)
expect_true(all(L[a, ][upper.tri(L[a, ])] == 0))
expect_true(all(diag(L[a, ]) > 0))
expect_numeric_equal(tcrossprod(L), tcrossprod(B), 1e-12)

# Force small slices, including an incomplete final slice. Compare every
# order and the REML trace against one unsliced integral. Include case
# weights, a zero-weight row and row-specific loadings and SDs.
evaluate <- getFromNamespace(".mln_factor_deriv", "inlaws")
f$factor_nodes <- 5L
y <- matrix(0:17 %% 7, 3L)
eta <- matrix(sin(seq_len(3L * f$nlp)) / 4, 3L)
eta[, 6L] <- log(c(0.13, 0.21, 0.3))
A <- matrix(cos(seq_len(3L * choose(f$nlp + 1L, 2L))), 3L)
for (k in 0:4) {
  calc <- function(limit) {
    evaluate(y, eta, c(0.5, 0, 1.3), f, min(k, 3L), scores = TRUE,
             metric = if (k == 4L) A, max_entries = limit)
  }
  ref <- calc(Inf)
  sliced <- calc(2000L)
  expect_identical(names(sliced), names(ref))
  expect_reference_equal(unlist(sliced), unlist(ref), 2e-10)
}
