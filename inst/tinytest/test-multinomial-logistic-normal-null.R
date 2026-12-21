source("helpers.R", local = TRUE)
# Weighted null deviance includes the multinomial constant for every row.
# At zero dispersion, the weighted pooled counts give the exact optimum.
set.seed(8149)
n <- 40L
d <- data.frame(x = runif(n, -1, 1), z = runif(n, -1, 1),
                w = rep(c(0, 0.6, 1, 1.4, 1), length.out = n))
d$o <- 0.35 * d$x
d$s <- 0.3 * d$z
B <- cbind(c(-0.2, 0, 0.32, 0.58), c(0.43, 0, -0.41, 0))
eta <- cbind(0.3 + d$o, 0, -0.55, -0.2 - d$o) +
  tcrossprod(matrix(rnorm(n * 2L), n), B) + matrix(rnorm(n * 4L, sd = 0.24), n)
d$y <- t(vapply(seq_len(n), function(i) {
  drop(rmultinom(1L, 28L + i %% 19L, exp(eta[i, ])))
}, integer(4L)))
colnames(d$y) <- letters[1:4]
d$y[1L, ] <- c(0, 500, 0, 0)
p <- colSums(d$w * d$y)
p <- p / sum(p)
mass <- apply(d$y, 1L, dmultinom, prob = p, log = TRUE)
f <- multinomial_logistic_normal(3, sigma = 0, refcat = 2L)
expected <- -2 * sum(d$w * mass)
expect_true(abs(f$null.deviance(d$y, d$w, NULL, f) - expected) < 1e-6)

# Compare the null calculation against an unpenalised GAM which estimates
# all intercepts explicitly. Offsets in both the mean and log SD remain
# part of the null model. Group 1 includes the non-default reference.
check_null <- function(f) {
  form <- multinomial_logistic_normal_formula(y ~ 1, f)
  form[[1L]] <- y ~ offset(o)
  form[[3L]] <- ~ offset(-o)
  off <- list(d$o, NULL, -d$o)
  if (f$n.sd) {
    form[[f$K + f$n.sd]] <- ~ offset(s)
    off[[f$K + f$n.sd]] <- d$s
  }
  g <- gam(form, family = f, data = d, weights = w, method = "REML")
  null <- f$null.deviance(d$y, d$w, off, f)
  expect_true(is.finite(null) && abs(null - deviance(g)) < 1e-5)
  expect_true(abs(null - g$null.deviance) < 1e-5)

  # Refitting the means with a covariate must leave the null model alone.
  if (f$rank == 2L) {
    form[[1L]] <- y ~ z + offset(o)
    alt <- gam(form, family = f, data = d, weights = w, method = "REML")
    expect_true(abs(alt$null.deviance - deviance(g)) < 1e-5)
    expect_true(alt$null.deviance > deviance(alt))
  }

  # Zero weights exclude whole compositions, including their offsets.
  use <- d$w > 0
  active <- f$null.deviance(d$y[use, ], d$w[use], lapply(off, "[", use), f)
  expect_true(abs(null - active) < 1e-5)
}
check_null(multinomial_logistic_normal(3, refcat = 2L, sigma = c(0.15, 0.3, 0.1, 0.4)))
check_null(multinomial_logistic_normal(3, refcat = 2L, dispersion = c(2, 1, 1, 2)))
check_null(multinomial_logistic_normal(3, refcat = 2L, dispersion = "category"))
check_null(multinomial_logistic_normal(3, refcat = 2L, rank = 1L))
check_null(multinomial_logistic_normal(3, refcat = 2L, rank = 2L,
                                       sigma = 0, anchors = c(4, 1), factor_nodes = 11L))
check_null(multinomial_logistic_normal(3, refcat = 2L, rank = 3L,
                                       sigma = 0, anchors = c(4, 1, 3), sparse_level = 4L))

# All formulas can be intercept-only while pooling still penalises the
# fitted SDs. The null deviance compares unpenalised log SD intercepts.
f <- multinomial_logistic_normal(3, refcat = 2L, dispersion = "category")
form <- multinomial_logistic_normal_formula(y ~ 1, f)
setup <- gam(form, family = f, data = d, weights = w, fit = FALSE)
ordinary <- gam(G = setup, method = "REML")
pooled <- gam(G = multinomial_logistic_normal_pool(setup, sp = 50), method = "REML")
expect_true(abs(pooled$null.deviance - deviance(ordinary)) < 1e-5)
expect_true(deviance(pooled) > pooled$null.deviance + 0.01)


# A higher-rank sparse rule and its pilot give different log masses.
# Compare the actual refinement with a fresh BFGS fit on the requested
# grid. Test the fast path directly so a fallback cannot hide a failure.
set.seed(8125)
n <- 30L
x <- sample(seq(0, 1, length.out = n))
A <- 0.4 * diag(4L)
A[lower.tri(A)] <- rep(c(0.10, -0.07, 0.04), 2L)
eta <- tcrossprod(matrix(rnorm(n * 4L), n), A)
eta[, 1L] <- eta[, 1L] + sin(6 * x)
totals <- 200L + sample(1:150, n)
y <- t(vapply(seq_len(n), function(i) {
  drop(rmultinom(1L, totals[i], exp(c(0, eta[i, ]))))
}, integer(5L)))
f <- multinomial_logistic_normal(4, rank = 4L, sigma = 0, sparse_level = 4L)
wt <- rep(1, n)
off <- matrix(0, n, f$nlp)
b <- c(getFromNamespace(".mln_intercepts", "inlaws")(y, wt, f),
       getFromNamespace(".mln_factor_start", "inlaws")(y, wt, f))
refine <- getFromNamespace(".mln_null_refine", "inlaws")
bfgs <- getFromNamespace(".mln_null_bfgs", "inlaws")
base <- bfgs(y, wt, off, f, b)
result <- refine(y, wt, off, f, b)
expect_true(base$convergence == 0L && length(result) == 1L)
coarse <- f
coarse$sparse.grid <- coarse$sparse_level <- NULL
coarse$factor_nodes <- 3L
pilot <- bfgs(y, wt, off, coarse, b, pilot = TRUE)
expect_true(abs(result - 2 * pilot$value) > 1e-3)
expect_max_error(result, 2 * base$value, 1e-6)
expect_max_error(f$null.deviance(y, wt, NULL, f), result, 1e-9)
expect_max_error(f$null.deviance(y, 3 * wt, NULL, f), 3 * result, 1e-6)

# With a small one-factor product skip the pilot. With nonzero offsets
# and no extra dispersion the pooled proportions alone do not suffice.
small <- multinomial_logistic_normal(4, rank = 1L, sigma = 0, factor_nodes = 5L)
j <- seq_len(small$nlp)
expect_true(is.null(refine(y, wt, off[, j], small, b[j])))
expect_true(is.finite(small$null.deviance(y, wt, NULL, small)))
check_null(multinomial_logistic_normal(3, refcat = 2L, sigma = 0))
