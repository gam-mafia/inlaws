source("helpers.R", local = TRUE)

# A column is shared by the first two log ratios and the third is offset-only.
# Neighbourhoods overlap, can exceed the block size and predict rows in a
# different order and number from the rows deleted. The second group drops
# only a zero-weight row, giving zero right hand sides for the solver.
set.seed(6781)
n <- 7L
y <- t(rmultinom(n, 12, c(0.35, 0.1, 0.4, 0.15)))
wt <- c(1, 0.6, 0, 1, 2, 1, 1.2)
nei <- list(a = c(4, 2, 3, 3, 6, 2, 1, 7), ma = c(3, 4, 6, 8),
            d = c(3, 4, 1, 5, 2, 7, 1, 6), md = c(2, 4, 5, 8), jackknife = FALSE)
f <- multinomial_logistic_normal(3, rank = 2L, factor_nodes = 9L)
p <- f$nlp
X <- matrix(1, n, p)
X[, 2L] <- seq(-1, 1, length.out = n)
attr(X, "lpi") <- c(list(1:2, c(2, 3), integer()), as.list(4:p))
off <- list(runif(n, -0.1, 0.1), NULL, -0.2)
beta <- c(0.3, 0.1, -0.5, log(0.25), 0.35, -0.2, 0.3, 0.25, 0.15)
db <- matrix(rnorm(p * 3L, sd = 0.1), p)
P <- diag(150, p)
dP <- lapply(1:3, function(j) diag(as.numeric(seq_len(p) == j)))

evaluate <- function(stage, block, quadratic, b = beta, penalty = P,
                     gradient = TRUE, groups = nei, dH = NULL) {
  old <- options(inlaws.mln.stage = stage)
  on.exit(options(old))
  f$ncv.block <- block
  f$qapprox <- quadratic
  z <- f$ll(y, X, b, wt, f, offset = off, deriv = if (gradient) 3L else 1L,
            ncv = TRUE, d1b = db)
  z$gamma <- 1.2
  H <- penalty - z$lbb
  if (gradient && is.null(dH)) dH <- Map(`-`, z$d1H, dP)
  a <- f$ncv(X, y, wt, groups, b, f, z, H = H, Hi = solve(H), offset = off,
             dH = dH, db = db, deriv = as.integer(gradient))
  list(score = as.numeric(a$NCV), grad = a$NCV1, Vg = a$Vg,
       eta = attr(a$NCV, "eta.cv"), deta = attr(a$NCV, "deta.cv"))
}

for (quadratic in c(FALSE, TRUE)) {
  ref <- evaluate(4L, Inf, quadratic)
  for (stage in 5:6) for (block in c(Inf, 2L)) {
    value <- evaluate(stage, block, quadratic)
    expect_equal(value, ref, tolerance = 1e-10,
                 info = paste("stage", stage, "quadratic", quadratic, "block", block))
  }

  # Independently differentiate the score and the stacked held-out links
  # along each coefficient and penalty direction. mgcv passes -dH for
  # H = penalty - lbb. A fixed ridge keeps every deletion well conditioned.
  h <- 5e-5
  for (j in seq_len(ncol(db))) {
    step <- function(t) {
      a <- evaluate(4L, Inf, quadratic, beta + t * db[, j], P + t * dP[[j]],
                    gradient = FALSE)
      c(a$score, a$eta)
    }
    numeric_deriv <- (step(h) - step(-h)) / (2 * h)
    expect_scaled_equal(c(value$grad[j], value$deta[, j]), numeric_deriv,
                        tolerance = 1e-7,
                        info = paste("quadratic", quadratic, "direction", j))
  }
}

# Reject invalid indices and shapes before accessing native buffers.
bad <- nei
bad$a[1L] <- 0L
expect_error(evaluate(6L, Inf, TRUE, groups = bad), "Invalid")
bad <- nei
bad$d[1L] <- n + 1L
expect_error(evaluate(6L, Inf, TRUE, groups = bad), "Invalid")
bad <- dP
bad[[2L]] <- bad[[2L]][-1L, ]
expect_error(evaluate(6L, Inf, TRUE, dH = bad), "Invalid")
