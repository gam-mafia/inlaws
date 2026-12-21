# Research harness only. Keep the installed family and its namespace intact.
# The proposed rules replace only the adaptive factor integral.
mln_product_rule <- function(rank, order) {
  gh <- getFromNamespace(".logistic_normal_hermite", "inlaws")(order)
  at <- as.matrix(expand.grid(rep(list(seq_len(order)), rank)))
  list(nodes = matrix(gh$nodes[at], ncol = rank),
       weights = exp(rowSums(matrix(log(gh$weights[at]), ncol = rank))))
}

# Sum absolute contributions on the log scale first. Never send absolute
# weights to the derivative calculation when the rule has negative terms.
mln_signed_normalise <- function(logw, n, signs) {
  stopifnot(length(logw) == n * length(signs))
  z <- getFromNamespace(".mln_normalise", "inlaws")(logw, n)
  prob <- sweep(z$prob, 2L, signs, "*")
  s <- rowSums(prob)
  # s is the signed integral divided by the sum of absolute contributions.
  if (any(!is.finite(s) | s <= sqrt(.Machine$double.eps)))
    stop("Non-positive or severely cancelling sparse quadrature mass")
  list(logmass = z$logmass + log(s), prob = prob / s)
}

mln_integrator <- function(rule) {
  internal <- function(name) getFromNamespace(name, "inlaws")
  grid <- internal(".mln_product_grid")
  points <- internal(".mln_product_points")
  loadings <- internal(".mln_loading_array")
  batch <- internal(".mln_factor_batch")
  m <- nrow(rule$nodes)
  r <- ncol(rule$nodes)
  w <- rule$weights
  stopifnot(is.matrix(rule$nodes), is.numeric(rule$nodes), m > 0L,
            all(is.finite(rule$nodes)), length(w) == m, all(is.finite(w)),
            all(w != 0), abs(sum(w) - 1) < 1e-10, internal(".mln_stage")() >= 2L)
  # The production batch function integrates every conditional partial
  # and uses the same normaliser for values and derivatives. Change just
  # that binding on a local copy. Always pass a complete signed rule so
  # there is no requirement that an individual slice have positive mass.
  if (any(w < 0)) {
    local <- new.env(parent = environment(batch))
    signs <- sign(w)
    local$.mln_normalise <- function(logw, n) mln_signed_normalise(logw, n, signs)
    environment(batch) <- local
  }
  adjusted <- log(abs(w)) + rowSums(rule$nodes^2) / 2
  function(y, eta, wt, family, order = 3L, retain = FALSE, metric = NULL) {
    stopifnot(r == family$rank, r %in% 2:3, !retain, order %in% 0:3,
              is.null(metric) || order == 3L)
    if (m == 1L && order > 0L)
      stop("Laplace derivatives require differentiation of mode and curvature")
    n <- nrow(y)
    K <- family$K
    q <- K + family$n.sd
    p <- family$nlp
    eta <- as.matrix(eta)
    wt <- if (is.null(wt)) rep(1, n) else rep_len(wt, n)
    active <- wt > 0
    valid <- rowSums(!is.finite(eta)) == 0
    if (family$n.sd)
      valid <- valid & rowSums(eta[, K + seq_len(family$n.sd), drop = FALSE] >= log(1e4)) == 0
    if (any(!valid & active)) return(list(l = -Inf, l0 = ifelse(valid, 0, -Inf)))
    eta[!valid, ] <- 0
    base <- family
    base$rank <- 0L
    base$nlp <- q
    base$tri <- family$base.tri
    ref <- base$refcat
    if (is.character(ref)) ref <- base$refcat <- match(ref, colnames(y))
    B <- loadings(eta, family, ref)
    loading <- lapply(seq_len(r), function(j) matrix(B[, -ref, j], n, K))
    conditional <- eta[, seq_len(q), drop = FALSE]
    # Reuse the production Newton iterations, replacing the dummy grid
    # only after the posterior modes and their Cholesky factors are known.
    transform <- grid(y, conditional, loading, base, list(x = 0, logw = 0))
    transform$nodes <- rule$nodes
    transform$weights <- adjusted
    direct <- !is.null(metric)
    size <- max(1L, floor(1e6 / (m * max(q, choose(q + order - 1L, order)))))
    out <- list(l0 = numeric(n))
    if (order >= 1L) out$l1 <- matrix(0, n, p)
    if (order >= 2L) out$l2 <- matrix(0, n, choose(p + 1L, 2L))
    if (order >= 3L) {
      if (direct) out$contracted <- matrix(0, n, p)
      else out$l3 <- matrix(0, n, choose(p + 2L, 3L))
    }
    cancellation <- numeric(n)
    for (first in seq.int(1L, n, by = size)) {
      ix <- seq.int(first, min(n, first + size - 1L))
      z <- points(transform, ix)
      post <- batch(y, conditional, loading, base, ix, z$u, z$logw, order,
                    family$loading.map, as.double(wt[ix]),
                    if (direct) metric[ix, , drop = FALSE], order > 0L, m, FALSE)
      out$l0[ix] <- post$logmass
      cancellation[ix] <- rowSums(abs(post$prob))
      for (j in seq_len(order)) out[[j + 1L]][ix, ] <- post$block[[j]]
    }
    out$l <- sum(wt[active] * out$l0[active])
    out$cancellation <- cancellation
    out
  }
}

# Restrict the experimental fit adapter to the REML studies. The
# public prediction, diagnostics, NCV and cache paths assume product rules.
mln_with_rule <- function(family, rule) {
  stopifnot(family$rank == ncol(rule$nodes), nrow(rule$nodes) > 1L)
  e <- new.env(parent = environment(family$ll))
  e$.mln_deriv <- mln_integrator(rule)
  environment(family$ll) <- e
  environment(family$null.deviance) <- e
  family$ncv.block <- Inf
  family$ncv <- function(...) stop("This integration study only supports REML")
  # Compare fitted values with the same fine product rule for all fits.
  family$check.integration <- function(object) {
    fine <- object$family
    fine$factor_nodes <- 11L
    eta <- as.matrix(object$linear.predictors)
    y <- object$y
    test <- e$.mln_deriv(y, eta, NULL, fine, 0L)$l0
    check <- getFromNamespace(".mln_deriv", "inlaws")(y, eta, NULL, fine, 0L)$l0
    if (any(!is.finite(test)) || any(!is.finite(check)) || any(abs(test - check) > 1e-4))
      warning("Candidate differs from the fine product rule by over 1e-4 per sample")
  }
  family
}
