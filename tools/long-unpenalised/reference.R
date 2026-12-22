# Cross-check the unpenalised fits using only saved counts and design matrices.
# Run Rscript --vanilla /path/to/reference.R OUTPUT from the Inlaws checkout.
# Parameter initialisation, optimisation and covariance calculations do not
# use the fitted coefficients or any package likelihood implementation.

# First draw a out of N, then b out of b+c. For a Dirichlet mixture the
# corresponding beta-binomial shape pairs are (a,b+c) and (b,c), using the
# appropriate Dirichlet parameters rather than the observed counts.
objective <- function(x) {
  n <- nrow(x$y)
  a <- x$y[, 1L]
  b <- x$y[, 2L]
  other <- b + x$y[, 3L]
  total <- a + other
  combinatorial <- lchoose(total, a) + lchoose(other, b)
  function(beta) {
    u <- drop(x$Xb %*% beta)
    v <- drop(x$Xc %*% beta)
    if (!x$dm) {
      p <- 1 / (1 + exp(u) + exp(v))
      ll <- dbinom(a, total, p, log = TRUE) +
        dbinom(b, other, plogis(u - v), log = TRUE)
    } else {
      phi <- exp(drop(x$Z %*% beta))
      aa <- phi / (1 + exp(u) + exp(v))
      ab <- aa * exp(u)
      ac <- aa * exp(v)
      ll <- combinatorial +
        lbeta(a + aa, other + ab + ac) -
        lbeta(aa, ab + ac) +
        lbeta(b + ab, other - b + ac) -
        lbeta(ab, ac)
    }
    -sum(ll) / n
  }
}

reference <- function(x) {
  f <- objective(x)
  counts <- colSums(x$y)
  n <- nrow(x$y)
  k <- ncol(x$Xb)
  pooled <- log(counts[2:3] / counts[1L])
  gradient <- function(par) {
    d <- diag(k) * 1e-5
    vapply(
      seq_len(k),
      function(j) {
        (f(par + d[j, ]) - f(par - d[j, ])) / 2e-5
      },
      0
    )
  }
  if (!x$dm && k == 2L) {
    # MLE and inverse information for two constant baseline logits.
    A <- solve(rbind(x$Xb[1L, ], x$Xc[1L, ]))
    par <- drop(A %*% pooled)
    V <- A %*% (diag(1 / counts[2:3]) + 1 / counts[1L]) %*% t(A)
    solver <- "analytic"
    convergence <- 0L
  } else {
    # Initial constant logits and, where needed, constant log precision.
    design <- rbind(x$Xb, x$Xc, x$Z)
    target <- rep(c(pooled, if (x$dm) log(10)), each = n)
    start <- qr.solve(design, target)
    fit <- optim(
      start,
      f,
      method = "BFGS",
      control = list(reltol = 1e-13, maxit = 3000L, ndeps = rep(1e-5, k))
    )
    convergence <- fit$convergence
    solver <- "BFGS"
    # Polish the solution with a numerical Newton step and differentiate
    # the independent objective again at the resulting optimum.
    hessian <- function(par) {
      numeric_hessian <- function(h) {
        optimHess(par, f, control = list(ndeps = rep(h, k)))
      }
      # Richardson extrapolation reduces cancellation on flat profiles.
      (4 * numeric_hessian(1e-3) - numeric_hessian(2e-3)) / 3
    }
    par <- fit$par - solve(hessian(fit$par), gradient(fit$par))
    V <- chol2inv(chol(hessian(par))) / n
  }
  se <- sqrt(diag(V))
  delta <- abs(V - x$V)
  data.frame(
    id = x$id,
    replicate = x$replicate,
    solver,
    convergence,
    beta_error = max(abs(par - x$beta)),
    scaled_beta_error = max(abs(par - x$beta) / se),
    loglik_error = abs(-n * f(par) - x$ll),
    covariance_error = max(delta),
    scaled_covariance_error = max(delta / outer(se, se)),
    relative_se_error = max(abs(sqrt(diag(x$V)) / se - 1)),
    native_score = max(abs(gradient(x$beta))),
    reference_score = max(abs(gradient(par)))
  )
}

compare_reference <- function(out) {
  files <- list.files(out, pattern = "^case_.*[.]rds$", full.names = TRUE)
  if (!length(files)) {
    stop("No case files found")
  }
  results <- lapply(files, function(path) {
    cases <- Filter(Negate(is.null), readRDS(path))
    if (!length(cases)) {
      stop("No valid examples in ", path)
    }
    do.call(rbind, lapply(cases, reference))
  })
  z <- do.call(rbind, results)
  write.csv(z, file.path(out, "reference.csv"), row.names = FALSE)
  print(table(z$solver))
  print(sapply(z[4:ncol(z)], max))
  stopifnot(all(z$convergence == 0L), all(is.finite(as.matrix(z[5:ncol(z)]))))
  invisible(z)
}

if (sys.nframe() == 0L) {
  compare_reference(commandArgs(TRUE)[1L])
}
