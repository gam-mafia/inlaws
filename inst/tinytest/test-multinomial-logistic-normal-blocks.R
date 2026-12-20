source("helpers.R", local = TRUE)
source("helpers-ncv-neighbourhoods.R", local = TRUE)

for (bad in list(0, -Inf, 1.5, NA, numeric(), c(1L, 2L), "5"))
  expect_error(multinomial_logistic_normal(2, ncv_block_size = bad), "ncv_block_size")
expect_equal(multinomial_logistic_normal(2, ncv_block_size = Inf)$ncv.block, Inf)

# A sample can occur in more than one deletion or prediction set. Deletions
# and predictions can have different lengths and need not have the same rows.
nei <- list(a = c(1:3, 3:4, 6:7, 4L, 8L), ma = c(3L, 5L, 7L, 9L),
            d = c(3L, 1L, 3L, 5L, 6L, 8L, 4L), md = c(2L, 3L, 5L, 7L),
            jackknife = FALSE)
group <- getFromNamespace(".mln_neighbourhoods", "inlaws")
blocks <- group(nei, 4L)
expect_length(blocks, 3L)
expect_identical(blocks[[1L]]$rows, 1:4)
expect_identical(group(nei, 1L)[[1L]]$rows, 1:3)
expect_identical(unlist(lapply(blocks, function(b) b$rows[b$nei$d])), nei$d)

# Include a zero weight, offsets, two smoothing directions and a non-unit
# gamma. Check both the trace and full-matrix Hessian derivatives.
set.seed(5086)
n <- 8L
y <- t(rmultinom(n, 19, c(0.1, 0.35, 0.4, 0.15)))
wt <- c(1, 0.7, 0, 1, 2, 1, 0.5, 1)
family <- multinomial_logistic_normal(3, rank = 2L, factor_nodes = 5L,
                                       ncv_block_size = 4L)
p <- family$nlp
X <- cbind(runif(n), matrix(1, n, p))
attr(X, "lpi") <- c(list(1:2), as.list(3:(p + 1L)))
beta <- c(0.5, 0.1, 0.4, -0.3, log(0.25), 0.6, -0.1, 0.3, 0.5, -0.2)
db <- matrix(rnorm(2L * ncol(X), sd = 0.02), ncol = 2L)
off <- vector("list", p)
off[[1L]] <- runif(n, -0.2, 0.2)
off[[3L]] <- 0.03
compare_stage <- function(stage) {
  old <- options(inlaws.mln.stage = stage)
  on.exit(options(old))
  z <- family$ll(y, X, beta, wt, family, offset = off, deriv = 3L, ncv = TRUE, d1b = db)
  expect_identical(is.null(z$l3), stage == 4L)
  z$gamma <- 1.2
  H <- diag(100, ncol(X)) - z$lbb
  tr <- family$ll(y, X, beta, wt, family, offset = off, deriv = 2L,
                  d1b = db, fh = solve(H))$d1H
  score <- function(quadratic, deriv) {
    family$qapprox <- quadratic
    a <- family$ncv(X, y, wt, nei, beta, family, z, R = chol(H),
                    offset = off, dH = z$d1H, db = db, deriv = deriv)
    list(score = as.numeric(a$NCV), grad = a$NCV1, Vg = a$Vg,
         eta = attr(a$NCV, "eta.cv"), deta = attr(a$NCV, "deta.cv"))
  }
  list(ll = z[c("l", "l0", "lb", "lbb", "d1H", "l1", "l2")], trace = tr,
       ncv = score(FALSE, 1L), qncv = score(TRUE, 1L), jack = score(TRUE, -1L),
       fixed = score(TRUE, 0L))
}
ref <- compare_stage(0L)
for (s in 1:4) {
  value <- compare_stage(s)
  for (field in names(ref)) {
    expect_equal(value[[field]], ref[[field]], tolerance = 1e-8, info = paste(s, field))
  }
}

# If any neighbourhood rejects a trial, the gradient for the full trial
# is zero, including contributions from otherwise finite blocks.
invalid_trial <- function() {
  old <- options(inlaws.mln.stage = 4L)
  on.exit(options(old))
  z <- family$ll(y, X, beta, wt, family, offset = off, deriv = 3L, ncv = TRUE, d1b = db)
  ll <- family$ll
  first <- y[3L, ]
  family$ll <- function(y, ...) {
    if (identical(y[1L, ], first)) return(list(l = -Inf))
    ll(y, ...)
  }
  family$ncv(X, y, wt, nei, beta, family, z, R = chol(diag(100, ncol(X)) - z$lbb),
             offset = off, dH = z$d1H, db = db, deriv = 1L)
}
rejected <- invalid_trial()
expect_equal(as.numeric(rejected$NCV), Inf)
expect_true(all(rejected$NCV1 == 0) && all(rejected$Vg == 0))

# Check the actual mgcv callbacks with one smooth, offsets, and reversed
# predictions within each deletion group. Force several blocks even for
# this small fit. Allow the final block to be shorter than the others.
set.seed(238)
n <- 42L
dat <- data.frame(x = runif(n), z = runif(n))
dat$y <- t(vapply(seq_len(n), function(i) {
  drop(rmultinom(1, 24, exp(c(0, sin(6 * dat$x[i]), 0.1 * dat$z[i]))))
}, integer(3L)))
fit <- function(method, block) {
  f <- multinomial_logistic_normal(2, sigma = 0.2, ncv_block_size = block)
  nei <- if (method != "REML") grouped_neighbours(n)
  gam(list(y ~ s(x, k = 5), ~ 1 + offset(I(0.1 * z))),
      data = dat, family = f, method = method, nei = nei)
}
for (method in c("REML", "NCV", "QNCV")) {
  full <- fit(method, Inf)
  small <- fit(method, 5L)
  check_neighbourhood_fit(small, method, method, method != "REML")
  expect_numeric_equal(coef(small), coef(full), tolerance = 1e-7)
  expect_numeric_equal(small$sp, full$sp, tolerance = 1e-7)
  expect_equal(small$NCV, full$NCV, tolerance = 1e-7)
}
