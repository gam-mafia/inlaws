# Run Rscript --vanilla /path/to/verify-oracle.R from the Inlaws checkout.
# Independently average the package likelihood over every feasible composition.
# Work one site at a time to keep the replicated design small.
enumerated <- function(d, b) {
  grid <- as.matrix(expand.grid(0:d$N, 0:d$N))
  grid <- grid[rowSums(grid) <= d$N, , drop = FALSE]
  y <- cbind(grid, d$N - rowSums(grid))
  count <- c(t(y))
  id <- rep(seq_len(nrow(y)), each = 3)
  taxon <- rep(1:3, nrow(y))
  fam <- if (d$dm) dirmult_long(id, taxon) else multinomial_long(id, taxon)
  unit <- rep(1, length(count))
  multinomial <- lgamma(1 + d$N) - rowSums(lgamma(1 + y))
  g <- numeric(length(b))
  H <- B <- matrix(0, length(b), length(b))
  for (i in seq_len(d$n)) {
    p <- d$truth[i, ]
    # Direct joint mass on the original count scale.
    if (d$dm) {
      a <- 12 * p
      log_p <- multinomial +
        lgamma(12) -
        lgamma(12 + d$N) +
        rowSums(lgamma(sweep(y, 2, a, "+"))) -
        sum(lgamma(a))
    } else {
      log_p <- multinomial + drop(y %*% log(p))
    }
    prob <- exp(log_p)
    stopifnot(abs(sum(prob) - 1) < 1e-11)
    X <- d$G$X[3 * (i - 1) + taxon, , drop = FALSE]
    attr(X, "lpi") <- attr(d$G$X, "lpi")
    # Differentiate the expected log likelihood using group case weights.
    weighted <- fam$ll(count, X, b, prob[id], fam, deriv = 1L)
    g <- g + weighted$lb
    H <- H - weighted$lbb
    # Retain the joint score for each outcome before centring within site.
    z <- fam$ll(count, X, b, unit, fam, deriv = 1L, ncv = TRUE)
    score <- if (d$dm) {
      Reduce(
        `+`,
        lapply(seq_along(z$design), function(j) z$design[[j]] * z$l1[, j])
      )
    } else {
      rowsum(z$Z * z$score, id, reorder = FALSE)
    }
    mu <- drop(crossprod(prob, score))
    stopifnot(max(abs(mu - weighted$lb)) < 1e-10)
    centred <- sweep(score, 2, mu)
    B <- B + crossprod(centred, prob * centred)
  }
  list(g = g, H = H, B = B)
}

verify_oracle <- function(model) {
  d <- design(model, 61L)
  # Perturb log odds, smooth coefficients and log concentration jointly.
  b <- d$beta + 0.18 * sin(seq_along(d$beta))
  ref <- enumerated(d, b)
  oracle <- population(d, b, support(d), variance = TRUE)
  out <- do.call(
    rbind,
    lapply(names(ref), function(key) {
      stopifnot(length(ref[[key]]) == length(oracle[[key]]))
      err <- max(abs(c(ref[[key]]) - c(oracle[[key]])))
      data.frame(
        model,
        quantity = key,
        max_error = err,
        relative = err / max(1, max(abs(ref[[key]])))
      )
    })
  )
  stopifnot(max(out$relative) < 1e-10)
  out
}

if (sys.nframe() == 0L) {
  library("mgcv")
  pkgload::load_all(".", export_all = FALSE)
  here <- dirname(sub(
    "^--file=",
    "",
    grep("^--file=", commandArgs(), value = TRUE)
  ))
  source(file.path(here, "design.R"))
  source(file.path(here, "oracle.R"))
  print(rbind(verify_oracle("mn"), verify_oracle("dm")))
}
