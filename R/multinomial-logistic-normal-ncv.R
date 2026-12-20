# Internal switch for numerical regression and incremental benchmarks.
# 0 = R reference, 1 = inner quadrature, 2 = outer and factor moments,
# 3 = coefficient derivatives, 4 = blockwise neighbourhood gradients.
.mln_stage <- function() {
  s <- getOption("inlaws.mln.stage", 4L)
  if (!is.numeric(s) || length(s) != 1L || !(s %in% 0:4))
    stop("inlaws.mln.stage must be an integer from 0 to 4")
  as.integer(s)
}


# Subsetting a design matrix drops mgcv's predictor-to-coefficient map.
.mln_design_rows <- function(X, rows) {
  out <- X[rows, , drop = FALSE]
  attr(out, "lpi") <- attr(X, "lpi")
  out
}

# Pass one. Contract the packed third derivatives immediately. For REML
# only the traces are needed. For NCV keep the coefficient Hessian
# derivatives, and the first two predictor derivatives for deletion.
.mln_block_ll <- function(y, X, eta, wt, family, d1b, deriv, fh, D, ncv) {
  n <- nrow(y)
  p <- family$nlp
  size <- family$ncv.block
  wt <- rep_len(wt, n)
  active <- wt > 0
  l0 <- numeric(n)
  gh <- NULL
  if (ncv) {
    l1 <- matrix(0, n, p)
    l2 <- matrix(0, n, choose(p + 1L, 2L))
  }
  for (start in seq.int(1L, n, by = size)) {
    ix <- seq.int(start, min(n, start + size - 1L))
    z <- .mln_deriv(y[ix, , drop = FALSE], eta[ix, , drop = FALSE],
                    wt[ix], family, 3L)
    ok <- active[ix]
    l0[ix[ok]] <- wt[ix[ok]] * z$l0[ok]
    if (!is.finite(z$l)) return(list(l = z$l, l0 = l0))
    if (ncv) {
      l1[ix, ] <- z$l1
      l2[ix, ] <- z$l2
    }
    part <- .mln_gh(.mln_design_rows(X, ix), z, family, d1b, deriv - 1L, fh, D)
    rm(z)
    if (is.null(gh)) {
      gh <- part
    } else {
      gh$lb <- gh$lb + part$lb
      gh$lbb <- gh$lbb + part$lbb
      gh$d1H <- if (is.list(part$d1H)) Map(`+`, gh$d1H, part$d1H) else
        gh$d1H + part$d1H
    }
    rm(part)
  }
  out <- c(list(l = sum(l0), l0 = l0), gh)
  if (ncv) {
    out$l1 <- l1
    out$l2 <- l2
    out$mln.eta <- eta
    out$mln.block <- size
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

# Pass two. Recreate only the third partials required for a batch of
# whole neighbourhoods. Each solve still uses the global penalized H,
# its inverse and its global derivatives supplied by gam.fit5.
.mln_ncv <- function(X, y, wt, nei, beta, family, llf, H = NULL, Hi = NULL,
                     R = NULL, offset = NULL, dH = NULL, db = NULL,
                     deriv = FALSE, nt = 1) {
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
    z <- .mln_deriv(counts, llf$mln.eta[i, , drop = FALSE], wt[i], family, 3L)
    local <- list(l0 = llf$l0[i], l1 = llf$l1[i, , drop = FALSE],
                  l2 = llf$l2[i, , drop = FALSE], l3 = z$l3, gamma = llf$gamma)
    off <- lapply(offset, function(o) if (length(o)) rep_len(o, n)[i])
    .inlaws_gamlss_ncv(.mln_design_rows(X, i), counts, wt[i], block$nei,
                      beta, family, local, H, Hi, NULL, off, dH, db, deriv, nt)
  }
  m <- length(nei$d)
  p <- family$nlp
  eta <- matrix(0, m, p)
  deta <- matrix(0, m * p, ncol(db))
  score <- iterations <- 0L
  grad <- numeric(ncol(db))
  Vg <- matrix(0, ncol(db), ncol(db))
  for (block in .mln_neighbourhoods(nei, llf$mln.block)) {
    ret <- evaluate(block)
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
  list(NCV = score, NCV1 = grad, error = 0L, Vg = Vg, cg.iterations = iterations)
}
