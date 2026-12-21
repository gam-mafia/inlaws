source("helpers.R", local = TRUE)
deriv <- getFromNamespace(".mln_deriv", "inlaws")
# Each column of each packed derivative must agree with the reference.
# The two 9 by 9 rules span more than one 64-node native workspace.
compare_factor <- function(family, y, eta) {
  previous <- options(inlaws.mln.stage = 0L)
  on.exit(options(previous))
  wt <- c(2, 0, 0.6)[seq_len(nrow(y))]
  reference <- deriv(y, eta, wt, family, 3L)
  for (stage in 1:2) {
    options(inlaws.mln.stage = stage)
    for (d in 1:3) {
      fit <- deriv(y, eta, wt, family, d)
      for (key in c("l", "l0", paste0("l", seq_len(d)))) {
        label <- paste("rank", family$rank, "stage", stage, "order", d, key)
        expect_identical(dim(fit[[key]]), dim(reference[[key]]), info = label)
        expect_reference_equal(fit[[key]], reference[[key]],
                               tolerance = 2e-9, info = label)
      }
    }
  }
}

y <- rbind(c(0, 12, 4, 17, 7), c(5, 1, 0, 17, 1), c(10, 0, 2, 1, 3))
mu <- rbind(c(0.1, 1.1, -0.5, 0.3), c(1, 0, -0.2, 0.25), c(-0.2, 0.6, 0.4, 1.2))
a <- c(0.4, -0.35, 0.6, 0.3)
b <- c(-0.4, 0.5, -0.1)
load <- matrix(c(a, b), nrow(y), 7L, byrow = TRUE)
f <- multinomial_logistic_normal(4, rank = 2, sigma = 0, refcat = 3,
                                   factor_nodes = 9, anchors = c(4, 2))
compare_factor(f, y, cbind(mu, load))
f <- multinomial_logistic_normal(4, rank = 2, dispersion = c(2, 1, 1, 2, 2),
                                   factor_nodes = 9, anchors = c(3, 5))
compare_factor(f, y, cbind(mu, log(0.5), log(0.4), load))
f <- multinomial_logistic_normal(1, rank = 1, sigma = 0.2)
compare_factor(f, y[1, 1:2, drop = FALSE], rbind(c(0.2, 0.55)))
f <- multinomial_logistic_normal(4, rank = 1, dispersion = "category")
compare_factor(f, y, cbind(mu, log(0.4), log(0.5), log(0.2), log(0.3), log(0.6),
                           load[, 1:4]))

# At each grid point the zero-SD calculation needs that composition's
# own counts, log odds (including offsets), and loading multipliers.
factor_grid <- getFromNamespace(".mln_factor_deriv", "inlaws")
check_counts <- function(large) {
  previous <- options(inlaws.mln.stage = 0L)
  on.exit(options(previous))
  f <- multinomial_logistic_normal(4, sigma = 0, rank = 3, refcat = 3,
                                   sparse_level = 4, anchors = c(5, 2, 1))
  y <- rbind(c(17L, 0L, 0L, 0L, 0L), c(0L, 3L, 5L, 0L, 2L),
             c(7L, 1L, 0L, 3L, 0L))
  offset <- c(0.1, -0.3, 0.4)
  eta <- matrix(sin(seq_len(3L * f$nlp)) / 5, 3L)
  eta[, 1L] <- c(40, -0.1, 0.5) + offset
  # The total crosses 1e5 although no single category count does.
  if (large) {
    y[2L, ] <- c(25001L, 25002L, 25003L, 25004L, 0L)
    eta[2L, ] <- eta[2L, ] / 100
    eta[2L, 4L] <- -12
  }
  run <- function(d, limit) {
    factor_grid(y, eta, c(1, 0.7, 0), f, d, scores = TRUE, max_entries = limit)
  }
  ref <- run(3L, Inf)
  options(inlaws.mln.stage = 8L)
  # Split the signed grid into slices with a short final slice.
  for (d in 0:3) for (limit in c(Inf, 3000L)) {
    z <- run(d, limit)
    expect_identical(names(z), names(ref)[seq_along(z)])
    expect_reference_equal(unlist(z), unlist(ref[names(z)]), 2e-9,
                           info = paste(large, d, limit))
    # A naive 1 - p loses the rare tail completely in this row.
    if (d >= 1L) expect_true(abs(z$l1[1L, 1L] / ref$l1[1L, 1L] - 1) < 1e-10)
    if (d >= 2L) expect_true(abs(z$l2[1L, 1L] / ref$l2[1L, 1L] - 1) < 1e-10)
  }
}
check_counts(FALSE)
check_counts(TRUE)
