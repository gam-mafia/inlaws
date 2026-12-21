# NCV cache scope, budgets and compatibility of adaptive quadrature groups.
source("helpers.R", local = TRUE)
for (bad in list(-1, NA_real_, Inf, "1", TRUE, 1:2, numeric(), matrix(1))) {
  expect_error(multinomial_logistic_normal(3, ncv_cache = bad), "ncv_cache")
}
blocks <- getFromNamespace(".mln_cache_blocks", "inlaws")
f <- multinomial_logistic_normal(29, rank = 2L)
expect_equal(blocks(f, 105L), 1)
f$ncv.cache <- 0
expect_equal(blocks(f, 105L), 0)
f$ncv.cache <- 128
expect_equal(blocks(f, 105L), 2)
expect_equal(blocks(multinomial_logistic_normal(69), 180L), 0)
expect_equal(blocks(multinomial_logistic_normal(69, rank = 2L), 180L), 1)

# Budget includes the factor grid and the packed derivative matrix.
f <- multinomial_logistic_normal(3, rank = 1L, ncv_block_size = 3)
f$ncv.cache <- 3 * choose(f$nlp + 2, 3) * 8 / 2^20
expect_equal(blocks(f, 8L), 0)
f$ncv.cache <- f$ncv.cache + 3 * f$factor_nodes * 2 * 8 / 2^20
expect_equal(blocks(f, 8L), 1)

# Direct hits include the short last block. Repeated predictions and
# overlapping deletion sets can also request one cached block twice.
set.seed(62)
n <- 8L
y <- t(rmultinom(n, 12, c(0.35, 0.1, 0.4, 0.15)))
wt <- c(1, 0.7, 0, 1, 1, 0.8, 1.2, 1)
rows <- c(1:3, 4:6, 1:3, 7:8)
nei <- list(a = rows, ma = c(3, 6, 9, 11), d = c(3, 1, 6, 2, 7),
            md = c(2, 3, 4, 5), jackknife = FALSE)
evaluate <- function(rank, stage, budget) {
  old <- options(inlaws.mln.stage = stage)
  on.exit(options(old))
  f <- multinomial_logistic_normal(3, rank = rank, ncv_cache = budget,
                                    ncv_block_size = 3L, factor_nodes = 5L)
  p <- f$nlp
  X <- matrix(1, n, p)
  attr(X, "lpi") <- as.list(seq_len(p))
  db <- matrix(sin(seq_len(2L * p)) / 20, p)
  b <- c(0.2, -0.5, 0.1, log(0.4), rep(0.25, p - 4L))
  off <- list(0.1, seq(0, 0.2, length.out = n))
  z <- f$ll(y, X, b, wt, f, offset = off, deriv = 3L, ncv = TRUE, d1b = db)
  H <- diag(100, p) - z$lbb
  score <- function(q) {
    f$qapprox <- q
    f$ncv(X, y, wt, nei, b, f, z, R = chol(H), offset = off,
          dH = z$d1H, db = db, deriv = 1L)
  }
  cv <- score(FALSE)
  expect_identical(score(FALSE), cv)
  tr <- f$ll(y, X, b, wt, f, offset = off, deriv = 2L,
             d1b = db, fh = solve(H))
  expect_true(is.null(tr$mln.cache))
  list(cache = length(z$mln.cache), dH = z$d1H, ncv = cv, qncv = score(TRUE))
}
for (rank in 0:2) {
  ref <- evaluate(rank, 6L, 1)
  disabled <- evaluate(rank, 7L, 0)
  expect_identical(disabled, ref)
  for (budget in list(NULL, 1)) {
    z <- evaluate(rank, 7L, budget)
    hits <- if (is.null(budget)) as.integer(rank > 0) else 3L
    expect_equal(z$cache, hits)
    expect_identical(z$dH, ref$dH)
    for (method in c("ncv", "qncv")) {
      expect_equal(z[[method]]$mln.reused, c(0, 6, 9, 11)[hits + 1L])
      expect_identical(z[[method]][names(z[[method]]) != "mln.reused"],
                       ref[[method]][names(ref[[method]]) != "mln.reused"])
    }
  }
}

# Groups of two conditional responses. With zero independent logit SD
# there is no adaptive log-rate step, so the grid is row-independent.
# A changed grid or different order invalidates just its own group.
factor_deriv <- getFromNamespace(".mln_factor_deriv", "inlaws")
f <- multinomial_logistic_normal(12, sigma = 0, rank = 2L, factor_nodes = 35L)
n <- 5L
y <- t(rmultinom(n, 20, 1:13))
eta <- matrix(rnorm(n * f$nlp, sd = 0.25), n)
wt <- c(1, 1, 2, 0.5, 1)
z <- factor_deriv(y, eta, wt, f, 3L, retain = TRUE)
cached <- list(l3 = z$l3, grid = z$grid)
reuse <- function(rows, block) {
  plan <- list(blocks = list(block), id = rep(1L, length(rows)), row = rows)
  factor_deriv(y[rows, , drop = FALSE], eta[rows, , drop = FALSE], wt[rows],
               f, 3L, reuse = plan)
}
partial <- reuse(1:3, cached)
expect_equal(partial$reused, 2L)
expect_identical(partial$l3, z$l3[1:3, ])
partial <- reuse(c(2, 1, 3, 4, 5), cached)
expect_equal(partial$reused, 3L)
expect_identical(partial$l3, z$l3[c(2, 1, 3, 4, 5), ])
cached$grid[1, 1] <- cached$grid[1, 1] + 1e-14
cached$l3[1:2, ] <- NA_real_
partial <- reuse(1:4, cached)
expect_equal(partial$reused, 2L)
expect_identical(partial$l3, z$l3[1:4, ])
