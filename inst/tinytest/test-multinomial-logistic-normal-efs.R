# Only the first penalised coefficient solve should receive the pilot.
expect_false("efs_pilot" %in% names(formals(multinomial_logistic_normal)))
set.seed(8125L)
n <- 34L
d <- data.frame(x = sample(seq(0, 1, length.out = n)),
                o = sin(seq_len(n)) / 10, w = rep_len(c(1, 0.6, 1, 0), n))
eta <- matrix(rnorm(n * 4L, sd = 0.4), n)
eta[, 1L] <- eta[, 1L] + sin(6 * d$x) + d$o
d$y <- t(vapply(seq_len(n), function(i)
  drop(rmultinom(1L, 400L + i, exp(c(0, eta[i, ])))), integer(5L)))
f <- multinomial_logistic_normal(4, sigma = 0, rank = 4, sparse_level = 4)
form <- multinomial_logistic_normal_formula(y ~ 1, f)
form[[1L]] <- y ~ s(x, k = 4) + offset(o)
prepare <- f$prepare.fit
seen <- new.env()
f$prepare.fit <- function(G) {
  result <- prepare(G)
  pilot <- result$family$efs.start
  if (is.function(pilot)) {
    result$family$efs.start <- function(y, X, wt, offset, family, b, S) {
      seen$calls <- seen$calls + 1L
      if (isTRUE(seen$fail)) stop("Simulated pilot failure")
      value <- function(a)
        family$ll(y, X, a, wt, family, offset)$l - sum(a * (S %*% a)) / 2
      candidate <- pilot(y, X, wt, offset, family, b, S)
      seen$improvement <- value(candidate) - value(b)
      seen$penalty <- S
      candidate
    }
  }
  result
}
fit <- function(family, start = NULL) {
  seen$calls <- 0L
  gam(form, family = family, data = d, weights = w, method = "REML",
      optimizer = "efs", start = start)
}
a <- fit(f)
expect_identical(seen$calls, 1L)
expect_true(seen$improvement > 0)
expect_true(any(seen$penalty != 0))
expect_identical(a$outer.info$conv, "full convergence")
ordinary <- f
ordinary$efs.pilot <- FALSE
cold <- fit(ordinary)
expect_identical(seen$calls, 0L)
expect_equal(deviance(a), deviance(cold), tolerance = 1e-6)
expect_equal(log(a$sp), log(cold$sp), tolerance = 1e-5)
expect_equal(multinomial_logistic_normal_covariance(a),
             multinomial_logistic_normal_covariance(cold), tolerance = 1e-5)
# A failed pilot must leave the ordinary start intact.
seen$fail <- TRUE
fallback <- fit(f)
expect_identical(seen$calls, 1L)
expect_equal(coef(fallback), coef(cold), tolerance = 1e-10)
seen$fail <- FALSE

# Explicit starting coefficients bypass the pilot.
b <- fit(f, coef(a))
expect_identical(seen$calls, 0L)
expect_equal(deviance(a), deviance(b), tolerance = 1e-6)
