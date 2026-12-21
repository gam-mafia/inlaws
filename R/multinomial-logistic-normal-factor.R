# Loading intercepts are stored by factor, in non-reference response
# order. An anchor for axis j has structural zeros on later axes.
.mln_loading_map <- function(K, rank, anchors = seq_len(rank)) {
  free <- matrix(TRUE, K, rank)
  if (rank > 1L) free[anchors, ] <- lower.tri(diag(rank), diag = TRUE)
  unname(which(free, arr.ind = TRUE))
}

.mln_resolve_anchors <- function(request, ref, labels, J) {
  ids <- vapply(request, .mln_reference, integer(1L), labels = labels, J = J)
  if (ref %in% ids) stop("Factor anchors cannot include the reference category")
  match(ids, seq_len(J)[-ref])
}

# Expand into the original response coordinates, with zero reference row.
.mln_loading_array <- function(eta, family, ref = family$refcat) {
  K <- family$K
  map <- family$loading.map
  out <- matrix(0, nrow(eta), (K + 1L) * family$rank)
  index <- seq_len(K + 1L)[-ref][map[, 1L]] + (K + 1L) * (map[, 2L] - 1L)
  out[, index] <- eta[, K + family$n.sd + seq_len(nrow(map)), drop = FALSE]
  dim(out) <- c(nrow(eta), K + 1L, family$rank)
  out
}

# Marginalise one standard normal score per sample. Conditional on the
# score, the original independent-logit likelihood applies with shifted
# means. A global reversal of all loadings reverses the integration axis.

# Place the quadrature rule near the posterior mode of the score. Profile
# the common log rate only for node placement. Its joint curvature with u
# gives the Schur complement below, including the unit prior precision.
.mln_factor_grid <- function(y, mu, loading, sd, rule) {
  n <- nrow(y)
  u <- numeric(n)
  lower <- rep(-Inf, n)
  upper <- rep(Inf, n)
  pure <- all(sd == 0)
  counts <- rowSums(y)
  for (iter in 1:20) {
    logits <- mu + loading * u
    if (pure) {
      top <- logits[cbind(seq_len(n), max.col(logits, ties.method = "first"))]
      rate <- exp(logits - top)
      rate <- rate * (counts / rowSums(rate))
      b <- 1
      score <- rowSums(loading * (y - rate)) - u
    } else {
      mode <- .mln_log_rate_mode(logits, y, sd)
      rate <- mode$rate
      b <- mode$b
      score <- rowSums(loading * (y - rate - 0.5 * (1 - b) * b)) - u
    }
    info <- rate * b
    centered <- loading - rowSums(loading * info) / rowSums(info)
    precision <- 1 + rowSums(info * centered^2)
    step <- score / precision
    if (max(abs(step)) < 1e-7 || iter == 20L) break
    # Safeguard Newton when the counts concentrate on a single category.
    up <- score > 0
    lower[up] <- u[up]
    upper[!up] <- u[!up]
    trial <- u + pmax(-5, pmin(5, step))
    outside <- trial < lower | trial > upper
    trial[outside] <- (lower[outside] + upper[outside]) / 2
    u <- trial
  }
  width <- 1 / sqrt(precision)
  skew <- rowSums(rate * (b * centered)^3) * width^3 / 6
  grid <- .mln_grid(rule, pmax(-0.15, pmin(0.15, skew)))
  u <- u + width * grid$delta
  list(u = u, logw = grid$logw + log(width) - u^2 / 2)
}

# Adaptive product quadrature. Conditional on the factor vector, all
# existing independent-logit integration and its derivatives apply.
# The matrix of loadings can differ by row for deletion predictions.
.mln_factor_shift <- function(eta, loading, row, u) {
  K <- ncol(loading[[1L]])
  z <- eta[row, , drop = FALSE]
  mu <- z[, seq_len(K), drop = FALSE]
  for (j in seq_along(loading))
    mu <- mu + u[, j] * loading[[j]][row, , drop = FALSE]
  z[, seq_len(K)] <- mu
  z
}

.mln_product_grid <- function(y, eta, loading, base, rule) {
  n <- nrow(y)
  r <- length(loading)
  K <- base$K
  means <- seq_len(K)
  pairs <- base$tri$i2[means, means, drop = FALSE]
  u <- matrix(0, n, r)
  R <- vector("list", n)
  # Newton steps on log L(y | u) - u'u/2, using the integrated
  # conditional likelihood. Halve a rejected step separately by row.
  current <- rep(-Inf, n)
  last <- u
  todo <- seq_len(n)
  for (iter in seq_len(30L)) {
    e <- .mln_factor_shift(eta, loading, todo, u[todo, , drop = FALSE])
    z <- .mln_deriv(y[todo, , drop = FALSE], e, NULL, base, 2L)
    next_row <- logical(n)
    for (a in seq_along(todo)) {
      i <- todo[a]
      value <- z$l0[a] - sum(u[i, ]^2) / 2
      if (value < current[i] - 1e-10) {
        u[i, ] <- (u[i, ] + last[i, ]) / 2
        next_row[i] <- TRUE
        next
      }
      current[i] <- value
      last[i, ] <- u[i, ]
      B <- vapply(loading, function(x) x[i, ], numeric(K))
      score <- drop(crossprod(B, z$l1[a, means])) - u[i, ]
      h <- matrix(z$l2[a, pairs], K)
      info <- diag(r) - crossprod(B, h %*% B)
      # Exact likelihood curvature gives info >= I. Protect node
      # placement against quadrature noise on extreme trial steps.
      R[[i]] <- tryCatch(chol(info), error = function(e) {
        eig <- eigen(info, symmetric = TRUE)
        chol(tcrossprod(sweep(eig$vectors, 2L, sqrt(pmax(eig$values, 1)), "*")))
      })
      step <- backsolve(R[[i]], forwardsolve(t(R[[i]]), score))
      if (max(abs(step)) > 1e-7) {
        u[i, ] <- u[i, ] + step / max(1, sqrt(sum(step^2)) / 2)
        next_row[i] <- TRUE
      }
    }
    todo <- which(next_row)
    if (!length(todo)) break
  }
  # For precision R'R, transform a row of standard nodes z to
  # mode + z R^(-T). Restore the prior density and the Jacobian.
  if (!is.null(rule$nodes))
    return(list(nodes = rule$nodes, weights = rule$logw, mode = last, R = R))
  axes <- as.matrix(do.call(expand.grid, rep(list(seq_along(rule$x)), r)))
  nodes <- matrix(rule$x[axes], ncol = r)
  weights <- rowSums(matrix(rule$logw[axes], ncol = r))
  list(nodes = nodes, weights = weights, mode = last, R = R)
}

# Transform just the observations in this batch. The common product
# rule is shared even when its full sample-by-node grid would be large.
.mln_product_points <- function(rule, rows) {
  n <- length(rows)
  m <- nrow(rule$nodes)
  locations <- matrix(0, n * m, ncol(rule$nodes))
  logw <- numeric(n * m)
  for (i in seq_len(n)) {
    at <- seq.int(i, n * m, by = n)
    j <- rows[i]
    R <- rule$R[[j]]
    draw <- sweep(t(backsolve(R, t(rule$nodes))), 2L, rule$mode[j, ], "+")
    locations[at, ] <- draw
    logw[at] <- rule$weights - rowSums(draw^2) / 2 - sum(log(diag(R)))
  }
  list(u = locations, logw = logw)
}

# Each loading partial multiplies its conditional mean derivative by
# the associated coordinate of u. Only distinct monomials through degree
# three are needed. The base-four code counts occurrences of each axis.
.mln_factor_map <- function(family, order) {
  if (order < 2L) return(NULL)
  q <- family$K + family$n.sd
  j <- c(seq_len(q), family$loading.map[, 1L])
  axis <- c(rep.int(0L, q), family$loading.map[, 2L])
  code <- ifelse(axis == 0L, 0L, 4L^(axis - 1L))
  p <- length(j)
  tri <- family$tri
  base <- family$base.tri
  pair <- which(upper.tri(tri$i2, diag = TRUE), arr.ind = TRUE)
  pair <- pair[order(tri$i2[pair]), , drop = FALSE]
  a <- pair[, 1L]
  b <- pair[, 2L]
  degree <- code[a] + code[b]
  keep <- !duplicated(degree)
  h <- cbind(match(degree, degree[keep]), base$i2[cbind(j[a], j[b])])
  map <- list(pair = pair, h = h, h.axes = cbind(axis[a[keep]], axis[b[keep]]) + 1L)
  if (order == 3L) {
    ab <- rep(seq_len(nrow(pair)), p + 1L - b)
    k <- sequence(p + 1L - b, from = b)
    i <- a[ab]
    l <- b[ab]
    degree <- degree[ab] + code[k]
    keep <- !duplicated(degree)
    map$t <- cbind(match(degree, degree[keep]), base$i3[cbind(j[i], j[l], j[k])])
    map$t.axes <- cbind(axis[i[keep]], axis[l[keep]], axis[k[keep]]) + 1L
    map$kij <- cbind(k, ab)
    map$ijk <- cbind(i, tri$i2[cbind(l, k)])
    map$jik <- cbind(l, tri$i2[cbind(i, k)])
  }
  map
}

# Each group of shifted responses is integrated together. Reuse its
# packed third derivatives only if the rows, their order, and all adaptive
# nodes and log weights match exactly. The group boundaries affect both
# Newton stopping and the numerical treatment of large counts.
.mln_factor_hits <- function(reuse, grid, size) {
  n <- length(reuse$row)
  hits <- logical(n)
  for (first in seq.int(1L, n, by = size)) {
    ix <- seq.int(first, min(first + size - 1L, n))
    id <- reuse$id[first]
    if (id > length(reuse$blocks) || any(reuse$id[ix] != id)) next
    block <- reuse$blocks[[id]]
    row <- reuse$row[ix]
    start <- row[1L]
    if ((start - 1L) %% size || length(row) != min(size, nrow(block$l3) - start + 1L) ||
        any(row != start + seq_along(row) - 1L)) next
    hits[ix] <- identical(block$grid[row, , drop = FALSE], grid[ix, , drop = FALSE],
                          num.eq = FALSE)
  }
  hits
}

# A single high-dimensional product rule can exceed the row-block
# budget. Integrate contiguous slices of its nodes, then treat the
# slice masses as another finite mixture. The same centred moments
# combine the derivatives, now in the full predictor coordinates, so
# no further loading multipliers are needed. Apply case weights once.
.mln_factor_batch <- function(y, eta, loading, base, ix, u, logw, order, map,
                              wt, metric, native, chunk, scores, signs = NULL) {
  len <- length(ix)
  m <- nrow(u) %/% len
  direct <- !is.null(metric)
  mix <- function(prob, points, partials, index, weights) {
    third <- if (order == 3L) partials[[3L]]
    if (direct)
      .Call(C_mln_factor_trace, prob, points, partials[[1L]], partials[[2L]],
            third, index, weights, metric, base$nthreads)
    else
      .Call(C_mln_factor, prob, points, partials[[1L]],
            if (order >= 2L) partials[[2L]], third, index, weights,
            as.integer(order), base$nthreads)
  }
  block <- NULL
  starts <- seq.int(1L, m, by = chunk)
  # For derivatives each partial integral must have a usable log mass.
  # Split at the sign boundary so each slice can be integrated using
  # positive weights, then subtract negative slices from the running sum.
  if (!is.null(signs) && native && chunk < m)
    starts <- sort(unique(c(starts, match(-1, signs))))
  ends <- c(starts[-1L] - 1L, m)
  for (s in seq_along(starts)) {
    start <- starts[s]
    end <- ends[s]
    idx <- seq.int((start - 1L) * len + 1L, end * len)
    nodes <- if (chunk >= m) u else u[idx, , drop = FALSE]
    if (!is.null(base$node.counts)) {
      # l2 holds probabilities, tail complements and totals until mix().
      z <- .Call(C_mln_factor_counts, base$node.counts, eta, loading, ix,
                 nodes, as.integer(order))
      names(z) <- c("l0", "l1", "l2")[seq_along(z)]
    } else {
      at <- rep(ix, end - start + 1L)
      shifted <- .mln_factor_shift(eta, loading, at, nodes)
      A <- if (direct) .Call(C_mln_factor_metric, metric, nodes, map, as.integer(base$nlp))
      z <- .mln_deriv(y[at, , drop = FALSE], shifted, NULL, base, order, metric = A)
    }
    logw[idx] <- logw[idx] + z$l0
    if (!native) next
    post <- .mln_normalise(logw[idx], len)
    if (chunk >= m && !is.null(signs)) post <- .mln_signed(post, signs)
    d <- list(z$l1, z$l2, if (direct) z$contracted else z$l3)
    part <- mix(post$prob, nodes, d, map, if (chunk >= m) wt else rep(1, len))
    if (chunk >= m)
      return(list(logmass = post$logmass, block = part, prob = post$prob))
    rm(z, d)
    if (is.null(block)) {
      block <- part
      mass <- post$logmass
    } else {
      both <- .mln_normalise(c(mass, post$logmass), len)
      if (!is.null(signs) && signs[start] < 0) both <- .mln_signed(both, c(1, -1))
      block <- mix(both$prob, NULL, Map(rbind, block, part), NULL,
                   if (end == m) wt else rep(1, len))
      mass <- both$logmass
    }
    rm(part)
  }
  if (!native || scores || !is.null(signs)) {
    post <- .mln_normalise(logw, len)
    # Check cancellation across the whole grid, including all slices.
    if (!is.null(signs)) post <- .mln_signed(post, signs)
    if (!native) return(c(post, list(z = z)))
  }
  list(logmass = mass, block = block, prob = if (scores) post$prob)
}

.mln_factor_deriv <- function(y, eta, wt, family, order, scores = FALSE,
                              retain = FALSE, reuse = NULL, metric = NULL,
                              max_entries = NULL) {
  direct <- !is.null(metric)
  n <- nrow(y)
  K <- family$K
  q <- K + family$n.sd
  p <- family$nlp
  active <- wt > 0
  ok <- rowSums(!is.finite(eta)) == 0
  if (family$n.sd)
    ok <- ok & rowSums(eta[, K + seq_len(family$n.sd), drop = FALSE] >= log(1e4)) == 0
  if (any(!ok & active)) return(list(l = -Inf, l0 = ifelse(ok, 0, -Inf)))
  eta[!ok, ] <- 0

  base <- family
  base$rank <- 0L
  base$nlp <- q
  base$tri <- family$base.tri
  if (is.character(base$refcat)) base$refcat <- match(base$refcat, colnames(y))
  ref <- base$refcat
  lm <- family$loading.map
  B <- .mln_loading_array(eta, family, ref)
  loading <- lapply(seq_len(family$rank), function(j)
    matrix(B[, -ref, j], n, K))
  rule <- family$sparse.grid
  if (is.null(rule)) rule <- .mln_rule(family$factor_nodes)
  conditional <- eta[, seq_len(q), drop = FALSE]
  m <- .mln_factor_count(family, rule)
  # The null fit repeatedly revisits the same rows and needs no grid
  # cache for neighbourhood deletion. Transform only the current batch.
  compact <- isTRUE(family$null.fit)
  lazy <- (compact || n * m > 1e6) && family$rank > 1L && !retain && is.null(reuse)
  if (family$rank == 1L) {
    perm <- c(seq_len(K + 1L)[-ref], ref)
    sd <- if (family$n.sd) exp(eta[, K + family$sd.group[perm], drop = FALSE]) else
      matrix(rep_len(family$sigma, K + 1L)[perm], n, K + 1L, byrow = TRUE)
    grid <- .mln_factor_grid(y[, perm, drop = FALSE],
      cbind(eta[, seq_len(K), drop = FALSE], 0), cbind(loading[[1L]], 0), sd, rule)
    grid$u <- matrix(grid$u)
  } else {
    product <- .mln_product_grid(y, conditional, loading, base, rule)
    if (!lazy) grid <- .mln_product_points(product, seq_len(n))
  }
  # For ordinary totals the counting constant is shared by all nodes
  # of a composition. Keep the stable binomial path for large totals.
  if (order <= 2L && .mln_stage() >= 2L && !is.null(base$sigma) && all(base$sigma == 0)) {
    total <- rowSums(y)
    if (all(total <= 1e5)) {
      counts <- y[, c(ref, seq_len(K + 1L)[-ref]), drop = FALSE]
      constant <- lgamma(total + 1) - rowSums(lgamma(counts + 1))
      base$node.counts <- cbind(counts, total, constant)
      if (!is.double(conditional)) storage.mode(conditional) <- "double"
    }
  }
  native <- order > 0L && .mln_stage() >= 2L
  if (!native) map <- .mln_factor_map(family, order)
  l0 <- numeric(n)
  if (scores) {
    means <- matrix(0, n, family$rank)
    variance <- array(0, c(n, family$rank, family$rank))
  }

  # Keep the conditional derivatives in blocks. Do not materialise a full
  # sample-by-node-by-triple array in the expanded predictor coordinates.
  # Keep the same adaptive Newton batches for packed and direct traces.
  entries <- max(q, choose(q + order - 1L, order))
  # With few partials, several copies of the shifted logits, counts
  # and SDs dominate memory. Bound each such matrix near 1 MiB on
  # sparse grids and during null fitting, including the pilot product.
  budget <- if ((compact || !is.null(rule$signs)) && order < 2L) 2^17 else 1e6
  size <- max(1L, floor(budget / (m * entries)))
  chunk <- m
  if (family$rank >= 3L && (native || !order)) {
    # Traces need only a conditional metric and Hessian at each node.
    width <- if (direct) choose(q + 1L, 2L) else entries
    if (!is.null(base$node.counts) && order == 2L) width <- 3L * q
    if (is.null(max_entries)) {
      # A merge may hold two partials, their stacked copy and the result.
      # Keep the whole rule if that work would offset the storage saved.
      output <- if (direct || order < 2L) p else choose(p + order - 1L, order)
      max_entries <- if (m * width <= 2^22 + 5 * output) Inf else 2^22
    }
    chunk <- max(1L, min(m, floor(max_entries / (min(n, size) * width))))
  }
  if (retain || !is.null(reuse)) signature <- matrix(c(grid$u, grid$logw), nrow = n)
  if (!is.null(reuse)) {
    hits <- .mln_factor_hits(reuse, signature, size)
    if (all(hits) && all(reuse$id == reuse$id[1L])) {
      cached <- reuse$blocks[[reuse$id[1L]]]$l3
      return(list(l3 = cached[reuse$row, , drop = FALSE], reused = n))
    }
  }
  if (!native || size < n) {
    if (order >= 1L) l1 <- matrix(0, n, p)
    if (order >= 2L) l2 <- matrix(0, n, choose(p + 1L, 2L))
    if (order == 3L) l3 <- matrix(0, n, if (direct) p else choose(p + 2L, 3L))
  }
  for (first in seq.int(1L, n, by = size)) {
    ix <- seq.int(first, min(first + size - 1L, n))
    if (!is.null(reuse) && hits[first]) {
      cached <- reuse$blocks[[reuse$id[first]]]$l3
      l3[ix, ] <- cached[reuse$row[ix], , drop = FALSE]
      next
    }
    len <- length(ix)
    if (lazy) {
      points <- .mln_product_points(product, ix)
      u <- points$u
      logw <- points$logw
    } else {
      pos <- rep(ix, m) + rep((seq_len(m) - 1L) * n, each = len)
      u <- grid$u[pos, , drop = FALSE]
      logw <- grid$logw[pos]
    }
    post <- .mln_factor_batch(y, conditional, loading, base, ix, u, logw, order,
                              lm, as.double(wt[ix]), if (direct) metric[ix, , drop = FALSE],
                              native, chunk, scores, rule$signs)
    l0[ix] <- post$logmass
    if (scores) {
      for (i in seq_len(len)) {
        ui <- u[seq.int(i, nrow(u), by = len), , drop = FALSE]
        wi <- post$prob[i, ]
        means[ix[i], ] <- crossprod(wi, ui)
        centered <- sweep(ui, 2L, means[ix[i], ], "-")
        variance[ix[i], , ] <- crossprod(centered, wi * centered)
      }
    }
    if (!order) next
    if (native) {
      block <- post$block
      if (size >= n) {
        l1 <- block[[1L]]
        if (order >= 2L) l2 <- block[[2L]]
        if (order == 3L) l3 <- block[[3L]]
      } else {
        l1[ix, ] <- block[[1L]]
        if (order >= 2L) l2[ix, ] <- block[[2L]]
        if (order == 3L) l3[ix, ] <- block[[3L]]
      }
      next
    }
    z <- post$z
    g <- cbind(z$l1, u[, lm[, 2L], drop = FALSE] * z$l1[, lm[, 1L], drop = FALSE])
    score <- rowsum(as.vector(post$prob) * g, rep(seq_len(len), m), reorder = FALSE)
    l1[ix, ] <- wt[ix] * score
    if (order < 2L) next
    g <- g - score[rep(seq_len(len), m), , drop = FALSE]
    axes <- cbind(1, u)
    powers <- axes[, map$h.axes[, 1L], drop = FALSE] * axes[, map$h.axes[, 2L], drop = FALSE]
    if (order == 3L) {
      cubes <- axes[, map$t.axes[, 1L], drop = FALSE] *
        axes[, map$t.axes[, 2L], drop = FALSE] * axes[, map$t.axes[, 3L], drop = FALSE]
    }
    for (i in seq_len(len)) {
      rows <- seq.int(i, nrow(u), by = len)
      wi <- post$prob[i, ]
      gi <- g[rows, , drop = FALSE]
      hi <- z$l2[rows, , drop = FALSE]
      moments <- powers[rows, , drop = FALSE]
      h2 <- crossprod(gi, wi * gi)[map$pair] +
        crossprod(wi * moments, hi)[map$h]
      l2[ix[i], ] <- wt[ix[i]] * h2
      if (order == 3L) {
        h <- hi[, map$h[, 2L], drop = FALSE] * moments[, map$h[, 1L], drop = FALSE]
        cov <- crossprod(wi * gi, h)
        gg <- gi[, map$pair[, 1L], drop = FALSE] * gi[, map$pair[, 2L], drop = FALSE]
        h3 <- crossprod(wi * cubes[rows, , drop = FALSE], z$l3[rows, , drop = FALSE])[map$t] +
          crossprod(wi * gi, gg + h)[map$kij] + cov[map$ijk] + cov[map$jik]
        l3[ix[i], ] <- wt[ix[i]] * h3
      }
    }
  }
  if (!is.null(reuse)) return(list(l3 = l3, reused = sum(hits)))
  result <- list(l = sum(wt[active] * l0[active]), l0 = l0)
  if (retain) result$grid <- signature
  if (scores) {
    result$scores <- if (family$rank == 1L) {
      cbind(mean = means[, 1L], sd = sqrt(variance[, 1L, 1L]))
    } else list(mean = means, covariance = variance)
  }
  if (order >= 1L) result$l1 <- l1
  if (order >= 2L) result$l2 <- l2
  if (order == 3L) result[[if (direct) "contracted" else "l3"]] <- l3
  result
}
