source("helpers.R", local = TRUE)

# Compare every entry, including off-diagonal terms in the packed arrays.
# Stage one retains the R outer integration. Stage two also accumulates
# the derivatives in C. The reference stage runs both levels in R.
deriv <- getFromNamespace(".mln_deriv", "inlaws")
compare_quadrature <- function(family, y, eta, wt = NULL, tol = 2e-10) {
  previous <- options(inlaws.mln.stage = 0L)
  on.exit(options(previous))
  reference <- deriv(y, eta, wt, family, 3L)
  for (stage in 1:2) {
    options(inlaws.mln.stage = stage)
    for (d in 0:3) {
      fit <- deriv(y, eta, wt, family, d)
      label <- paste("stage", stage, "order", d)
      expect_identical(names(fit), names(reference)[seq_len(d + 2L)], info = label)
      for (key in names(fit)) {
        info <- paste(label, key)
        expect_identical(dim(fit[[key]]), dim(reference[[key]]), info = info)
        expect_reference_equal(fit[[key]], reference[[key]], tol, info = info)
      }
    }
  }
}

y <- rbind(c(0L, 0L, 0L, 1L), c(5L, 29L, 7L, 15L), c(2L, 0L, 4L, 7L))
colnames(y) <- letters[1:4]
mu <- rbind(c(0.1, 0.3, -1), c(1.2, 0, -0.5), c(-0.2, 0.6, 0.4))
f <- multinomial_logistic_normal(3, sigma = c(0, 0.3, 0, 0.4))
compare_quadrature(f, y, mu)
f <- multinomial_logistic_normal(3, dispersion = c(2, 1, 2, 1), refcat = "c")
compare_quadrature(f, y, cbind(mu, log(0.45), log(0.2)), wt = c(1.5, 0, 0.5))
f <- multinomial_logistic_normal(3, dispersion = "category", refcat = 2)
compare_quadrature(f, y, cbind(mu, log(0.15), log(0.4), log(0.5), log(0.3)))

# Exercise the common-SD rule with observation-specific scales. A short
# rule is particularly sensitive to the outer Newton stopping criterion.
f <- multinomial_logistic_normal(3, nodes = 7)
compare_quadrature(f, y, cbind(mu, log(c(6, 0.3, 0.05))))
f <- multinomial_logistic_normal(1, nodes = 60)
compare_quadrature(f, y[1, 3:4, drop = FALSE], rbind(c(0.2, log(5))))

# Very large counts use dpois() to avoid subtracting large log factorials.
f <- multinomial_logistic_normal(3)
compare_quadrature(f, rbind(c(150000, 160002, 3, 20000)),
                   rbind(c(0, -8, -2, log(0.3))), tol = 2e-8)

# Conditional on the factors, zero independent variation gives an exact
# multinomial. Retain the small complements when one probability dominates.
f <- multinomial_logistic_normal(3, sigma = 0, refcat = 2)
compare_quadrature(f, y, rbind(c(40, 0, -30), c(0, -45, 37), mu[3L, ]),
                   wt = c(1.5, 0.75, 0))
compare_quadrature(f, y[2L, , drop = FALSE], mu[2L, , drop = FALSE])

# The C inner integral and the independent R log-Jacobian calculation
# must agree, including at nodes with negligible posterior weights.
inner <- getFromNamespace(".mln_inner", "inlaws")
rule <- getFromNamespace(".mln_rule", "inlaws")
check_inner <- function(base, y, sd, tolerance) {
  previous <- options(inlaws.mln.stage = 0L)
  on.exit(options(previous))
  for (n in c(7L, 15L, 60L)) {
    gh <- rule(n)
    options(inlaws.mln.stage = 0L)
    ref <- inner(base, y, sd, gh, 3L, TRUE)
    options(inlaws.mln.stage = 1L)
    for (d in 0:3) for (estimate in c(FALSE, TRUE)) {
      z <- inner(base, y, sd, gh, d, estimate)
      expect_reference_equal(unlist(z), unlist(ref[names(z)]), tolerance,
                             info = paste(n, d, estimate))
    }
  }
}
# Overflowing tail rates carry zero posterior mass for the large SD.
check_inner(c(-800, -7, -1, 0, 3, 5, 0, 5), c(1, 0, 0, 2, 45, 296, 0, 100),
            c(0.5, 1e-8, 0.3, 0.1, 0.3, 1, 30, 0), 2e-10)
# One large count activates the stable dpois() branch for all rows.
check_inner(c(-800, 12, 14, 8), c(1, 150002, 1e6, 200000),
            c(0.5, 0.3, 1e-3, 2), 2e-8)
