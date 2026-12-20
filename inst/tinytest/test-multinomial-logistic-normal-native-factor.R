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
