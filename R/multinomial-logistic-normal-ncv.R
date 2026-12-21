# Internal switch for numerical regression and incremental benchmarks.
# 0 = R reference, 1 = inner quadrature, 2 = outer and factor moments,
# 3 = coefficient derivatives, 4 = blockwise neighbourhood gradients,
# 5 = contract third partials with the shift before smoothing directions,
# 6 = batch smoothing directions in the reference summation order,
# 7 = reuse compatible quadrature batches and accumulate Hessian derivatives,
# 8 = contract REML third derivatives during quadrature.
.mln_stage <- function() {
  s <- getOption("inlaws.mln.stage", 8L)
  if (!is.numeric(s) || length(s) != 1L || !(s %in% 0:8))
    stop("inlaws.mln.stage must be an integer from 0 to 8")
  as.integer(s)
}


# Subsetting a design matrix drops mgcv's predictor-to-coefficient map.
.mln_design_rows <- function(X, rows) {
  out <- X[rows, , drop = FALSE]
  attr(out, "lpi") <- attr(X, "lpi")
  out
}

# Keep whole first-pass blocks by reference, private to this likelihood
# evaluation. The automatic budget allows at most one factor block.
# Include the factor nodes and log weights used to check compatibility.
.mln_cache_blocks <- function(family, n) {
  limit <- family$ncv.cache
  size <- family$ncv.block
  if (is.null(limit) && !family$rank) return(0L)
  nodes <- if (family$rank) family$factor_nodes^family$rank else 0
  bytes <- 8 * (choose(family$nlp + 2, 3) + nodes * (family$rank + 1))
  rows <- floor((if (is.null(limit)) 64 else limit) * 2^20 / bytes)
  if (is.null(limit)) rows <- min(rows, size)
  if (rows >= n) ceiling(n / size) else floor(rows / size)
}

# Map second-pass rows back into first-pass blocks. Direct reuse of an
# entire unchanged block needs no further checks. Regrouped factor rows
# must also agree on the adaptive grid and conditional quadrature batches.
.mln_cv_third <- function(counts, eta, wt, family, llf, i) {
  blocks <- llf$mln.cache
  size <- llf$mln.block
  if (length(blocks)) {
    id <- (i - 1L) %/% size + 1L
    row <- (i - 1L) %% size + 1L
    if (length(i) && id[1L] <= length(blocks) && all(id == id[1L])) {
      z <- blocks[[id[1L]]]$l3
      if (length(i) == nrow(z) && all(row == seq_along(i)))
        return(list(l3 = z, reused = length(i)))
    }
    if (family$rank && any(id <= length(blocks))) {
      reuse <- list(blocks = blocks, id = id, row = row)
      return(.mln_factor_deriv(counts, eta, wt, family, 3L, reuse = reuse))
    }
  }
  z <- .mln_deriv(counts, eta, wt, family, 3L)
  list(l3 = z$l3, reused = 0L)
}

# Pass one. For REML only the traces are needed. For NCV keep the
# coefficient Hessian derivatives and the first two predictor derivatives
# for deletion.
.mln_block_ll <- function(y, X, eta, wt, family, d1b, deriv, fh, D, ncv,
                          direct = FALSE) {
  n <- nrow(y)
  p <- family$nlp
  size <- family$ncv.block
  wt <- rep_len(wt, n)
  active <- wt > 0
  l0 <- numeric(n)
  gh <- state <- NULL
  accumulate <- ncv && deriv == 3L && .mln_stage() >= 7L &&
    is.matrix(X) && is.double(X)
  keep <- if (accumulate) .mln_cache_blocks(family, n) else 0L
  cache <- vector("list", keep)
  if (ncv) {
    l1 <- matrix(0, n, p)
    l2 <- matrix(0, n, choose(p + 1L, 2L))
  }
  for (start in seq.int(1L, n, by = size)) {
    ix <- seq.int(start, min(n, start + size - 1L))
    k <- (start - 1L) %/% size + 1L
    design <- .mln_design_rows(X, ix)
    metric <- if (direct) .Call(C_mln_trace_metric, design, attr(design, "lpi"), fh)
    z <- .mln_deriv(y[ix, , drop = FALSE], eta[ix, , drop = FALSE],
                    wt[ix], family, 3L, retain = k <= keep, metric = metric)
    ok <- active[ix]
    l0[ix[ok]] <- wt[ix[ok]] * z$l0[ok]
    if (!is.finite(z$l)) return(list(l = z$l, l0 = l0))
    if (ncv) {
      l1[ix, ] <- z$l1
      l2[ix, ] <- z$l2
    }
    if (k <= keep) cache[[k]] <- list(l3 = z$l3, grid = z$grid)
    if (accumulate) {
      part <- .mln_gh_accumulate(design, z, d1b, state, last = ix[length(ix)] == n)
      state <- part$d1H
    } else {
      part <- .mln_gh(design, z, family, d1b, deriv - 1L, fh, D)
    }
    rm(z)
    if (is.null(gh)) {
      gh <- part
    } else {
      gh$lb <- gh$lb + part$lb
      gh$lbb <- gh$lbb + part$lbb
      gh$d1H <- if (accumulate) state else if (is.list(part$d1H))
        Map(`+`, gh$d1H, part$d1H) else gh$d1H + part$d1H
    }
    rm(part)
  }
  out <- c(list(l = sum(l0), l0 = l0), gh)
  if (ncv) {
    out$l1 <- l1
    out$l2 <- l2
    out$mln.eta <- eta
    out$mln.block <- size
    if (keep) out$mln.cache <- cache
  }
  out
}

# Group consecutive neighbourhoods by their union of source rows. Never
# split a deletion set, even when it exceeds the requested block size.
# Prediction and deletion sets can have different lengths and orders.
.mln_neighbourhoods <- function(nei, size) {
  a <- c(0L, nei$ma)
  d <- c(0L, nei$md)
  span <- function(x, first, last) x[first] + seq_len(x[last + 1L] - x[first])
  blocks <- list()
  first <- 1L
  while (first <= length(nei$ma)) {
    rows <- integer()
    for (last in seq.int(first, length(nei$ma))) {
      new <- unique(c(rows, nei$a[span(a, last, last)], nei$d[span(d, last, last)]))
      if (last > first && length(new) > size) {
        last <- last - 1L
        break
      }
      rows <- new
    }
    aa <- span(a, first, last)
    dd <- span(d, first, last)
    local <- list(a = match(nei$a[aa], rows), ma = nei$ma[first:last] - a[first],
                  d = match(nei$d[dd], rows), md = nei$md[first:last] - d[first],
                  jackknife = nei$jackknife)
    blocks[[length(blocks) + 1L]] <- list(rows = rows, pred = dd, nei = local)
    first <- last + 1L
  }
  blocks
}

# Pass two. Reuse or recompute the third partials required for a batch of
# whole neighbourhoods. Each solve still uses the global penalized H,
# its inverse and its global derivatives supplied by gam.fit5.
.mln_ncv <- function(X, y, wt, nei, beta, family, llf, H = NULL, Hi = NULL,
                     R = NULL, offset = NULL, dH = NULL, db = NULL,
                     deriv = FALSE, nt = family$ncv.threads) {
  # gam.fit5 omits nt when it supplies H and Hi instead of a Cholesky
  # factor. Use the same setting for replay and held-out likelihoods.
  nt <- .mln_threads(nt)
  family$nthreads <- nt
  if (is.null(llf$mln.block) || deriv <= 0L)
    return(.inlaws_gamlss_ncv(X, y, wt, nei, beta, family, llf, H, Hi, R,
                             offset, dH, db, deriv, nt))
  if (!is.null(R)) {
    H <- crossprod(R)
    Hi <- chol2inv(R)
  }
  n <- nrow(X)
  wt <- rep_len(if (is.null(wt)) 1 else wt, n)
  evaluate <- function(block) {
    i <- block$rows
    counts <- y[i, , drop = FALSE]
    z <- .mln_cv_third(counts, llf$mln.eta[i, , drop = FALSE], wt[i], family, llf, i)
    local <- list(l0 = llf$l0[i], l1 = llf$l1[i, , drop = FALSE],
                  l2 = llf$l2[i, , drop = FALSE], l3 = z$l3, gamma = llf$gamma)
    off <- lapply(offset, function(o) if (length(o)) rep_len(o, n)[i])
    ans <- .inlaws_gamlss_ncv(.mln_design_rows(X, i), counts, wt[i], block$nei,
                             beta, family, local, H, Hi, NULL, off, dH, db, deriv, nt)
    ans$reused <- z$reused
    ans
  }
  m <- length(nei$d)
  p <- family$nlp
  eta <- matrix(0, m, p)
  deta <- matrix(0, m * p, ncol(db))
  score <- iterations <- reused <- 0L
  grad <- numeric(ncol(db))
  Vg <- matrix(0, ncol(db), ncol(db))
  for (block in .mln_neighbourhoods(nei, llf$mln.block)) {
    ret <- evaluate(block)
    reused <- reused + ret$reused
    score <- score + as.numeric(ret$NCV)
    grad <- grad + ret$NCV1
    Vg <- Vg + ret$Vg
    iterations <- max(iterations, ret$cg.iterations)
    eta[block$pred, ] <- attr(ret$NCV, "eta.cv")
    rows <- as.vector(outer(block$pred, (seq_len(p) - 1L) * m, "+"))
    deta[rows, ] <- attr(ret$NCV, "deta.cv")
  }
  # An infinite held-out loss rejects the whole trial. The unblocked
  # criterion skips all gradient contributions in this case.
  if (!is.finite(score)) {
    grad[] <- 0
    Vg[] <- 0
  }
  attr(score, "eta.cv") <- eta
  attr(score, "deta.cv") <- deta
  list(NCV = score, NCV1 = grad, error = 0L, Vg = Vg, cg.iterations = iterations,
       mln.reused = reused)
}
