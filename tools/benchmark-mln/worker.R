# Incremental benchmarks of the multinomial logistic-normal family.
# Run in a fresh R process with this checkout installed. See the accompanying
# notes for the driver, cases and interpretation of resident memory.
suppressPackageStartupMessages(library("inlaws"))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
stage <- as.integer(args[1L])
case <- args[2L]
path <- args[3L]
options(inlaws.mln.stage = stage)
stopifnot(stage %in% 0:4, "ncv_block_size" %in% names(formals(multinomial_logistic_normal)))
# Force even the small example to use more than one block by default.
setting <- Sys.getenv("MLN_BLOCK_ROWS", "9")
block <- if (setting != "auto") as.numeric(setting)

fit_case <- function() {
  set.seed(9231)
  n <- 72L
  d <- data.frame(x = runif(n), z = runif(n, -1, 1))
  B <- cbind(c(-0.2, 0.65, -0.48, 0.25, 0), c(0.13, -0.2, 0.48, 0.6, 0))
  mu <- cbind(sin(6 * d$x), -0.1, 0.3 * d$z, 0.1, 0)
  U <- matrix(rnorm(n * 2L), n)
  logits <- mu + tcrossprod(U, B) + matrix(rnorm(n * 5, sd = 0.32), n, 5)
  N <- sample(24:46, n, replace = TRUE)
  d$w <- rep(1, n)
  d$w[c(2L, 6L)] <- 0
  d$y <- t(vapply(seq_len(n), function(i) {
    drop(rmultinom(1, N[i], exp(logits[i, ])))
  }, integer(5L)))
  colnames(d$y) <- letters[1:5]
  f <- multinomial_logistic_normal(4, rank = 2, nodes = 11, refcat = "e",
                                    anchors = c("b", "d"), ncv_block_size = block)
  form <- multinomial_logistic_normal_formula(y ~ 1, f)
  form[[1L]] <- y ~ s(x, k = 5)
  form[[3L]] <- ~ z
  function() {
    g <- gam(form, data = d, weights = w, family = f, method = "QNCV")
    stopifnot(g$outer.info$conv == "full convergence")
    list(beta = coef(g), sp = g$sp, criterion = as.numeric(g$NCV),
         loglik = as.numeric(logLik(g)), fitted = fitted(g), null = g$null.deviance)
  }
}

# One evaluation at known coefficients. The positive ridge makes the
# deletion systems well conditioned away from an optimum. Use a single
# smoothing direction to keep the unmodified R benchmark practical.
score_case <- function(J, hessian = FALSE, quadratic = TRUE) {
  set.seed(2027 + J)
  n <- 105L
  K <- J - 1L
  x <- runif(n)
  loading <- cbind(0.48 * sin(seq_len(J) * 2.3), 0.42 * cos(seq_len(J) * 1.3))
  B <- sweep(loading[-1L, ], 2L, loading[1L, ], "-")
  pivot <- qr(t(B), LAPACK = TRUE)$pivot[1:2]
  B <- B %*% qr.Q(qr(t(B[pivot, ])))
  B[pivot[1L], 2L] <- 0
  family <- multinomial_logistic_normal(K, rank = 2L, anchors = pivot + 1L,
                                         ncv_block_size = block)
  p <- family$nlp
  family$qapprox <- quadratic
  alpha <- seq(-1.5, 1.5, length.out = J)
  u <- matrix(rnorm(n * 2L), n)
  logits <- matrix(rnorm(n * J, sd = 0.32), n, J) + rep(alpha, each = n) +
    tcrossprod(u, loading)
  logits[, 2L] <- logits[, 2L] + sin(6 * x)
  y <- t(vapply(seq_len(n), function(i) {
    drop(rmultinom(1L, sample(85:200, 1L), exp(logits[i, ])))
  }, integer(J)))
  X <- cbind(sin(6 * x), matrix(1, n, p))
  attr(X, "lpi") <- c(list(1:2), as.list(3:(p + 1L)))
  beta <- c(1, alpha[-1L] - alpha[1L], log(0.32), B[family$loading.map])
  wt <- rep(1, n)
  db <- matrix(rnorm(p + 1L, sd = 0.01), ncol = 1L)
  ends <- seq.int(3L, n, 3L)
  nei <- list(a = 1:n, ma = ends, d = as.vector(matrix(1:n, 3L)[3:1, ]),
              md = ends, jackknife = FALSE)
  function() {
    z <- family$ll(y, X, beta, wt, family, deriv = if (hessian) 1L else 3L,
                   ncv = !hessian, d1b = db)
    result <- z[c("l", "l0", "lb", "lbb")]
    if (hessian) return(result)
    H <- -z$lbb + diag(500, ncol(X))
    z$gamma <- 1
    v <- family$ncv(X, y, wt, nei, beta, family, z,
                    R = chol(H), dH = z$d1H, db = db, deriv = 1L)
    c(result, list(dH = z$d1H[[1L]], score = as.numeric(v$NCV),
                   gradient = v$NCV1, Vg = v$Vg,
                   eta = attr(v$NCV, "eta.cv"), deta = attr(v$NCV, "deta.cv")))
  }
}
# One rank-one NCV fit at the lower end of the target category range.
sparse_case <- function() {
  set.seed(3771)
  n <- 105L
  J <- 30L
  d <- data.frame(x = runif(n))
  a <- 0.6 * sin(seq_len(J) * 1.7)
  logits <- outer(rnorm(n), a) + rep(seq(-1.6, 1.6, length.out = J), each = n)
  logits[, 2L] <- logits[, 2L] + 1.4 * sin(6 * d$x)
  d$y <- t(vapply(seq_len(n), function(i) {
    drop(rmultinom(1L, sample(85:200, 1L), exp(logits[i, ])))
  }, integer(J)))
  f <- multinomial_logistic_normal(J - 1L, sigma = 0, rank = 1L,
                                    ncv_block_size = block)
  form <- multinomial_logistic_normal_formula(y ~ 1, f)
  form[[1L]] <- y ~ s(x, k = 5)
  ends <- seq.int(3L, n, 3L)
  nei <- list(a = 1:n, ma = ends, d = as.vector(matrix(1:n, 3L)[3:1, ]),
              md = ends, jackknife = FALSE)
  function() {
    g <- gam(form, data = d, family = f, method = "NCV", nei = nei)
    stopifnot(g$outer.info$conv == "full convergence")
    list(beta = coef(g), sp = g$sp, criterion = as.numeric(g$NCV),
         loglik = as.numeric(logLik(g)), fitted = fitted(g), null = g$null.deviance,
         eta = attr(g$NCV, "eta.cv"))
  }
}

run <- switch(case, fit = fit_case(), sparse = sparse_case(), hessian = score_case(70L, TRUE),
              medium = score_case(30L), large = score_case(70L),
              ncv = score_case(30L, quadratic = FALSE),
              stop("Unknown benchmark case"))
invisible(gc(reset = TRUE))
timing <- system.time(value <- run())
heap <- gc()
stopifnot(all(is.finite(unlist(value))))
cat("stage", stage, "case", case, "elapsed", timing[["elapsed"]], "\n")
saveRDS(list(value = value, elapsed = timing[["elapsed"]], heap = heap,
             block = setting, stage = stage, case = case),
        path, compress = FALSE)
