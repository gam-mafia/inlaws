# Link predictors give the means relative to the reference. Random deviations
# also affect the reference logit. Its mean alone is fixed to zero.
.mln_parameters <- function(eta, family) {
  eta <- as.matrix(eta)
  J <- family$K + 1L
  nlp <- family$K + family$n.sd
  if (!is.numeric(eta) || ncol(eta) != family$nlp)
    stop("Expected a matrix of multinomial logistic-normal link predictors", call. = FALSE)
  ref <- family$refcat
  if (is.character(ref)) {
    ref <- match(ref, family$category.names)
    if (is.na(ref)) stop("A named refcat is resolved at fitting time", call. = FALSE)
  }
  location <- matrix(0, nrow(eta), J, dimnames = list(rownames(eta), family$category.names))
  location[, -ref] <- eta[, seq_len(family$K), drop = FALSE]
  # Dispersion groups index the original categories, including the reference.
  sd <- if (family$n.sd) exp(eta[, family$K + family$sd.group, drop = FALSE]) else
    matrix(family$sigma, nrow(eta), J, byrow = TRUE)
  if (any(is.infinite(eta)) || any(sd >= 1e4, na.rm = TRUE))
    stop("Link predictions are outside the numerical range for integration", call. = FALSE)
  loading <- NULL
  if (family$rank > 1L) {
    loading <- .mln_loading_array(eta, family, ref)
  } else if (family$rank == 1L) {
    loading <- matrix(0, nrow(eta), J, dimnames = dimnames(location))
    loading[, -ref] <- eta[, nlp + seq_len(family$K), drop = FALSE]
  }
  list(location = location, sd = sd, ref = ref, loading = loading)
}

# In this raw simulator wt contains requested totals. For fitted diagnostics
# take totals from the observed counts, keeping them separate from case weights.
.mln_rd <- function(mu, wt, scale, family) {
  pars <- .mln_parameters(mu, family)
  z <- pars$location
  if (!is.numeric(wt) || !length(wt) %in% c(1L, nrow(z)) ||
      any(!is.finite(wt) | wt < 0 | wt > 2^53 | wt != floor(wt)))
    stop("Supply nonnegative integer trial totals, one per row or a scalar", call. = FALSE)
  if (any(pars$sd > 0)) z <- z + pars$sd * stats::rnorm(length(z))
  # Sample one vector of shared factors per composition.
  if (!is.null(pars$loading) && any(pars$loading != 0)) {
    if (family$rank == 1L) z <- z + pars$loading * stats::rnorm(nrow(z)) else
      for (j in seq_len(family$rank))
        z <- z + pars$loading[, , j] * stats::rnorm(nrow(z))
  }
  z <- exp(z - z[cbind(seq_len(nrow(z)), max.col(z, ties.method = "first"))])
  .inlaws_multinomial_draw(z / rowSums(z), rep_len(wt, nrow(z)))
}

# Use the same nodes in the original category order for all references.
# For up to four categories integrate Gaussian contrasts to save a dimension.
# Larger problems use antithetic Halton nodes for the independent deviations.
.mln_probability_rule <- function(family) {
  J <- family$K + 1L
  if (family$n.sd == 0L) {
    fixed <- .mln_probability_nodes(rep_len(family$sigma, J))
    return(function(sd, independent = FALSE) fixed)
  }
  # For several fitted dispersions the contrast covariance varies by row.
  if (family$n.sd > 1L && J <= 4L) return(.mln_probability_nodes)
  unit <- .mln_probability_nodes(rep(1, J))
  function(sd, independent = FALSE) {
    noise <- if (family$n.sd == 1L) unit$noise * sd[1L] else
      sweep(unit$noise, 2L, sd, "*")
    list(noise = noise, weights = unit$weights)
  }
}

.mln_probability_nodes <- function(sd, independent = FALSE) {
  J <- length(sd)
  active <- which(sd > 0)
  if (!independent && length(active) == J && J <= 4L) {
    base <- which.min(sd)
    active <- active[-base]
    ratio <- sd[base] / sd[active]
    corr <- chol(diag(length(active)) + tcrossprod(ratio))
    transform <- sweep(corr, 2L, sd[active], "*")
  } else {
    transform <- NULL
  }
  if (length(active) == 1L) {
    # A denser mesh than for continuous proportions resolves the binomial
    # tail transition even when several hundred counts are observed.
    z <- seq(-10, 10, by = 1 / 32)
    weights <- stats::dnorm(z)
    rule <- list(nodes = matrix(z), weights = weights / sum(weights))
  } else rule <- .logistic_normal_rule(length(active))
  noise <- matrix(0, nrow(rule$nodes), J)
  if (length(active)) {
    noise[, active] <- if (is.null(transform))
      sweep(rule$nodes, 2L, sd[active], "*") else rule$nodes %*% transform
  }
  list(noise = noise, weights = rule$weights)
}

.mln_probabilities <- function(location, noise) {
  z <- sweep(noise, 2L, location, "+")
  largest <- cbind(seq_len(nrow(z)), max.col(z, ties.method = "first"))
  z <- exp(z - z[largest])
  z / rowSums(z)
}

.mln_complement <- function(p) {
  # Avoid rounding small failure probabilities to zero when p rounds to 1.
  large <- which(p > 0.5, arr.ind = TRUE)
  rest <- 1 - p
  if (nrow(large)) {
    p[large] <- 0
    rest[large] <- rowSums(p)[large[, 1L]]
  }
  rest
}

# Off-diagonal derivatives with respect to individual log SDs are
# -E[p_j p_k noise_k]. All derivatives sum to zero down each column.
# Add the columns that share a log SD predictor, in group number order.
.mln_sd_gradient <- function(d, group) {
  diag(d) <- 0
  diag(d) <- -colSums(d)
  t(rowsum(t(d), group))
}

# For independent lognormal rates R_j, t = exp(h), S = sum(R_j),
# E[p_j] = integral E[t R_j exp(-t S)] dh. For E[p_j p_k] multiply
# by t R_k inside the same integral. Conditional on h the integrals
# factor across categories. This avoids tensor quadrature in J dimensions.
# Conditional on a factor value the rates move but their log SDs do not.
# For many categories reuse the same one-dimensional normal integrals
# at a fine mesh of log rates, interpolating in the log domain.
.mln_rate_integrals <- function(base, scale, rule, need_sd) {
  noise <- outer(scale, rule$nodes)
  # exp(-exp(6)) is below 1e-175. Cap here to avoid overflow and
  # zero divisions far beyond the effective quadrature support.
  lambda <- exp(pmin(base + noise, 6))
  weight <- exp(-lambda)
  prob <- drop(weight %*% rule$weights)
  avg <- function(t) drop((weight * t) %*% rule$weights) / prob
  out <- list(logprob = log(prob), one = avg(lambda), two = avg(lambda^2))
  if (need_sd) out$z1 <- avg(noise * lambda)
  out
}

.mln_rate_lookup <- function(sd, rule, need_sd) {
  grid <- seq(-80, 20, by = 0.02)
  by_sd <- split(seq_along(sd), match(sd, unique(sd)))
  tables <- lapply(by_sd, function(index) {
    vals <- .mln_rate_integrals(grid, rep(sd[index[1L]], length(grid)), rule, need_sd)
    vals$one <- log(vals$one)
    vals$two <- log(vals$two)
    lapply(vals, function(x) stats::splinefun(grid, x))
  })
  function(base) {
    out <- lapply(tables[[1L]], function(x) matrix(0, nrow(base), ncol(base)))
    for (i in seq_along(by_sd)) {
      index <- by_sd[[i]]
      x <- base[, index]
      for (key in names(out)) out[[key]][, index] <- tables[[i]][[key]](x)
    }
    out$one <- exp(out$one)
    out$two <- exp(out$two)
    out
  }
}

.mln_rate_moments <- function(location, sd, rule, deriv, group) {
  J <- length(location)
  step <- 0.3
  h <- seq(-40 - max(sd)^2 / 2, 6 + 8 * max(sd), by = step)
  base <- outer(h, location - max(location), "+")
  if (!is.null(rule$lookup) && min(base) >= -80) {
    val <- rule$lookup(base)
  } else {
    val <- .mln_rate_integrals(as.vector(base), rep(sd, each = length(h)),
                               rule, deriv && length(group) > 0L)
    val <- lapply(val, matrix, ncol = J)
  }
  mass <- step * exp(rowSums(val$logprob))
  one <- val$one
  two <- val$two
  first <- drop(crossprod(mass, one))
  second <- drop(crossprod(mass, two))
  mean <- first / sum(first)
  variance <- second - mean^2
  j <- which.max(mean)
  if (mean[j] > 0.5) {
    # Use Var(1-p_j) to avoid cancellation for dominant categories.
    other <- one[, -j, drop = FALSE]
    complement <- sum(second[-j]) + sum(mass * (rowSums(other)^2 - rowSums(other^2)))
    variance[j] <- complement - sum(mean[-j])^2
  }
  out <- list(mean = mean, variance = pmax(0, variance))
  if (deriv) {
    # Softmax Jacobian averaged over the Gaussian deviations.
    jac <- -crossprod(mass * one, one)
    diag(jac) <- 0
    diag(jac) <- -rowSums(jac)
    if (length(group)) {
      d <- -crossprod(mass * one, val$z1)
      jac <- cbind(jac, .mln_sd_gradient(d, group))
    }
    out$gradient <- jac
  }
  out
}

# With one factor and no category errors, a single normal integral suffices.
# This also covers any two-category model. In that case the contrast has
# variance sum(sd^2) + loading^2, and the factor score at each node is its
# conditional expectation given the contrast.
.mln_one_normal <- function(sd, loading, ref, total = 0) {
  slope <- loading
  scale <- 1
  if (length(sd) == 2L) {
    values <- c(sd, loading[-ref])
    largest <- max(abs(values))
    slope[-ref] <- largest * sqrt(sum((values / largest)^2))
    scale <- loading[-ref] / slope[-ref]
  }
  width <- diff(range(slope))
  intervals <- min(32768L, max(640L, ceiling(8 * sqrt(total) * width)))
  z <- seq(-10, 10, length.out = intervals + 1L)
  w <- stats::dnorm(z)
  list(noise = outer(z, slope), weights = w / sum(w), factor = scale * z)
}

# Give equivalent rotations and references the same quadrature nodes. At
# each step choose the centred loading with the largest remaining norm.
# Drop a null direction, whose conditional mean score is zero everywhere.
.mln_factor_predict_axes <- function(loading, pivots = FALSE) {
  pivot <- integer()
  b <- sweep(loading, 2L, colMeans(loading), "-")
  axes <- matrix(numeric(), ncol(b), 0L)
  scale <- max(abs(b))
  if (scale > 0) b <- b / scale
  for (j in seq_len(min(ncol(b), nrow(b) - 1L))) {
    size <- sqrt(rowSums(b^2))
    peak <- max(size)
    if (peak <= 1e-12) break
    k <- which(size >= (1 - 1e-12) * peak)[1L]
    if (pivots) pivot <- c(pivot, k)
    a <- b[k, ] / size[k]
    axes <- cbind(axes, a)
    b <- b - tcrossprod(drop(b %*% a), a)
  }
  if (pivots) list(Q = axes, pivot = pivot) else axes
}

# Form the Cartesian product of univariate normal rules. For moment
# calculations only, neglect at most 1e-14 of the total mass.
.mln_product_rule <- function(rules, trim) {
  ix <- do.call(expand.grid, c(lapply(rules, function(r) seq_along(r$nodes)),
                                KEEP.OUT.ATTRS = FALSE))
  z <- vapply(seq_along(rules), function(j) rules[[j]]$nodes[ix[[j]]], numeric(nrow(ix)))
  w <- Reduce(`*`, lapply(seq_along(rules), function(j) rules[[j]]$weights[ix[[j]]]))
  if (trim) {
    keep <- w > 1e-14 / length(w)
    z <- z[keep, , drop = FALSE]
    w <- w[keep]
  }
  list(nodes = z, weights = w / sum(w))
}

# Average over fresh standard normal scores. For marginal probabilities
# the transition in the binomial CDF steepens as the total increases, so
# use a fine normal mesh. Limit the product size for many categories.
.mln_factor_nodes <- function(loading, total = NULL, location = NULL) {
  axes <- .mln_factor_predict_axes(loading)
  slopes <- loading %*% axes
  width <- apply(slopes, 2L, function(x) diff(range(x)))
  limit <- floor((3e6 / nrow(loading))^(1 / ncol(axes)))
  grid <- function(rules) {
    rule <- .mln_product_rule(rules, trim = !is.null(location))
    list(noise = tcrossprod(rule$nodes, slopes), weights = rule$weights,
         factor = tcrossprod(rule$nodes, axes))
  }

  # Check convergence with the independent errors held at zero. At
  # rank three each added node per axis is expensive, particularly for
  # mixtures that need a lognormal rate integration at every grid point.
  # Keep the pilot and final products within the same storage budget.
  if (!is.null(location)) {
    previous <- NULL
    orders <- c(9L, 13L, 19L, 27L, 37L)
    if (ncol(axes) == 3L)
      orders <- unique(pmin(limit, c(5L, 7L, 9L, 11L, 15L, 19L, 27L, 37L)))
    for (n in orders) {
      nodes <- grid(rep(list(.logistic_normal_hermite(n)), ncol(axes)))
      p <- .mln_probabilities(location, nodes$noise)
      probe <- crossprod(nodes$weights * cbind(1, nodes$factor), cbind(p, p^2))
      if (length(previous) && max(abs(probe - previous)) < 1e-9) return(nodes)
      previous <- probe
    }
  }

  rules <- lapply(width, function(s) {
    if (is.null(total) && s <= 2) {
      size <- if (s <= 1) 19L else if (s <= 1.5) 29L else 43L
      return(.logistic_normal_hermite(min(size, limit)))
    }
    intervals <- if (is.null(total)) 2 * ceiling(12 * s) else
      max(if (ncol(axes) == 3L) 50L else 100L, 2 * ceiling(4 * s * sqrt(total)))
    size <- min(limit, 501L, intervals + 1L)
    z <- seq(-9, 9, length.out = size)
    w <- stats::dnorm(z)
    list(nodes = z, weights = w / sum(w))
  })
  grid(rules)
}

# At a fixed score vector the independent-logit integration applies at
# location + loading %*% score. Each loading derivative is the location
# derivative times the corresponding component of the score. Work in
# blocks to limit the size of the node by category by predictor array.
.mln_factor_moments <- function(location, sd, loading, ref, family, rule, deriv, lookup) {
  J <- length(location)
  if (is.matrix(loading)) {
    nodes <- .mln_factor_nodes(loading, location = location)
    shift <- nodes$noise
    z <- nodes$factor
    w <- nodes$weights
    map <- family$loading.map
  } else {
    width <- diff(range(loading))
    if (width <= 1.5) {
      f <- .logistic_normal_hermite(if (width <= 1) 21L else 35L)
      z <- f$nodes
      w <- f$weights
    } else {
      z <- seq(-9, 9, length.out = min(401, 2 * ceiling(12 * width) + 1))
      w <- stats::dnorm(z)
      w <- w / sum(w)
    }
    shift <- outer(z, loading)
    z <- matrix(z)
    map <- cbind(seq_len(family$K), 1L)
  }
  nlp <- family$K + family$n.sd
  size <- if (deriv) max(1L, floor(1e6 / (J * nlp))) else length(w)
  mean <- variance <- matrix(0, length(w), J)
  if (deriv) gradient <- matrix(0, J, nlp + nrow(map))
  for (start in seq.int(1L, length(w), by = size)) {
    ix <- seq.int(start, min(start + size - 1L, length(w)))
    conditional <- list(location = sweep(shift[ix, , drop = FALSE], 2L, location, "+"),
                        sd = matrix(sd, length(ix), J, byrow = TRUE),
                        lookup = lookup, ref = ref)
    moments <- .mln_probability_moments(conditional, family, rule, deriv)
    mean[ix, ] <- moments$mean
    variance[ix, ] <- moments$variance
    if (deriv) {
      grad <- matrix(moments$gradient, nrow = length(ix))
      gradient[, seq_len(nlp)] <- gradient[, seq_len(nlp)] +
        matrix(crossprod(w[ix], grad), J)
      for (j in seq_len(ncol(z))) {
        which_load <- which(map[, 2L] == j)
        load <- crossprod(w[ix] * z[ix, j], grad[, seq_len(J * family$K), drop = FALSE])
        gradient[, nlp + which_load] <- gradient[, nlp + which_load, drop = FALSE] +
          matrix(load, J)[, map[which_load, 1L], drop = FALSE]
      }
    }
  }
  m <- drop(crossprod(w, mean))
  centered <- sweep(mean, 2L, m, "-")
  large <- which.max(m)
  if (m[large] > 0.5) {
    other <- rowSums(mean[, -large, drop = FALSE])
    centered[, large] <- other - sum(w * other)
  }
  out <- list(mean = m / sum(m), variance = drop(crossprod(w, variance + centered^2)))
  if (deriv) out$gradient <- gradient
  out
}

# For a few categories all Gaussian variation lives in at most J-1
# contrasts. Rotate the standard normals to that space. At each node,
# the conditional means of the original scores and independent errors
# suffice for the derivatives, even when some latent variances are zero.
.mln_contrast_rule <- function(sd, loading) {
  J <- length(sd)
  K <- J - 1L
  k <- ncol(loading)
  A <- cbind(loading, diag(sd))
  sv <- svd(sweep(A, 2L, colMeans(A), "-"), nu = K, nv = K)
  slopes <- sweep(sv$u, 2L, sv$d[seq_len(K)], "*")
  width <- apply(slopes, 2L, function(v) diff(range(v)))
  orders <- ceiling(7 + 7 * width^2 + 5 * width)
  if (prod(orders) > 160000 || max(orders) > 60L) return(NULL)
  rule <- .mln_product_rule(lapply(orders, .logistic_normal_hermite), trim = TRUE)
  latent <- tcrossprod(rule$nodes, sv$v)
  list(noise = tcrossprod(rule$nodes, slopes), weights = rule$weights,
       factor = latent[, seq_len(k), drop = FALSE],
       specific = sweep(latent[, k + seq_len(J), drop = FALSE], 2L, sd, "*"))
}

# Preserve the covariance of the independent Gaussian coordinates for
# antithetic integration. Construct once for the prediction call.
.mln_high_normal <- function(dim) {
  raw <- .logistic_normal_halton(dim)
  # Bound the cost of the covariance factorization for large responses.
  if (dim <= 256L) {
    U <- chol(crossprod(raw$nodes) / nrow(raw$nodes))
    raw$nodes <- raw$nodes %*% backsolve(U, diag(dim))
  }
  raw
}

# In four or five dimensions the ordinary pilot and diagnostic products
# become prohibitively large. For small responses use at most six
# contrast dimensions and bound the whole positive rule. For larger
# responses and sharp binomial margins average the independent errors
# jointly with the factors on deterministic antithetic points.
.mln_high_nodes <- function(sd, loading, raw, total = NULL) {
  k <- ncol(loading)
  J <- length(sd)
  if (J <= 7L) {
    A <- cbind(loading, diag(sd))
    axes <- .mln_factor_predict_axes(A, pivots = TRUE)
    slopes <- A %*% axes$Q
    width <- apply(slopes, 2L, function(v) diff(range(v)))
    if (is.null(total) || max(width) * sqrt(total) <= 4) {
      # Use the same order if a specific SD drops to zero.
      order <- min(17L, floor(2e5^(1 / (J - 1L))))
      axis <- .logistic_normal_hermite(order)
      rule <- .mln_product_rule(rep(list(axis), ncol(slopes)), trim = TRUE)
      return(list(noise = tcrossprod(rule$nodes, slopes), weights = rule$weights,
                  axes = axes, z = rule$nodes, joint = TRUE))
    }
  }
  axes <- .mln_factor_predict_axes(loading, pivots = TRUE)
  z <- raw$nodes[, seq_len(ncol(axes$Q)), drop = FALSE]
  specific <- sweep(raw$nodes[, k + seq_len(J), drop = FALSE], 2L, sd, "*")
  list(noise = specific + tcrossprod(z, loading %*% axes$Q),
       weights = raw$weights, axes = axes, z = z, joint = FALSE,
       specific = specific)
}

# Differentiate the finite rule in its moving Gaussian axes.
# If L = (C B Q)[pivot,] is lower triangular for centring matrix C,
# the strictly upper part of Q' dQ is minus the upper part of
# solve(L, (C dB Q)[pivot,]). The lower part follows by skew symmetry.
.mln_oriented_deriv <- function(p, w, loading, sd, nodes, family, ref) {
  map <- family$loading.map
  k <- ncol(loading)
  J <- ncol(p)
  Q <- nodes$axes$Q
  piv <- nodes$axes$pivot
  z <- nodes$z
  if (nodes$joint) loading <- cbind(loading, diag(sd))
  B <- loading %*% Q
  B <- sweep(B, 2L, colMeans(B), "-")
  L <- B[piv, , drop = FALSE]
  jac <- array(0, c(J, J, ncol(Q)))
  for (j in seq_len(ncol(Q))) {
    g <- -crossprod(w * z[, j] * p, p)
    diag(g) <- 0
    diag(g) <- -rowSums(g)
    jac[, , j] <- g
  }
  out <- matrix(0, J, nrow(map))
  if (family$n.sd) d <- matrix(0, J, J)
  for (i in seq_len(J)) {
    g <- matrix(jac[i, , ], J)
    S <- crossprod(B, g)
    adj <- t(S) - S
    adj[lower.tri(adj, diag = TRUE)] <- 0
    delta <- backsolve(t(L), adj)
    g[piv, ] <- g[piv, ] + delta
    g <- sweep(g, 2L, colSums(delta) / J, "-")
    D <- tcrossprod(g, Q)
    out[i, ] <- D[-ref, , drop = FALSE][map]
    if (family$n.sd && nodes$joint)
      d[i, ] <- sd * D[cbind(seq_len(J), k + seq_len(J))]
  }
  if (family$n.sd) {
    if (!nodes$joint) d <- -crossprod(w * p, p * nodes$specific)
    out <- cbind(.mln_sd_gradient(d, family$sd.group), out)
  }
  out
}

.mln_probability_moments <- function(pars, family, rule, deriv = FALSE) {
  mean <- variance <- pars$location
  J <- ncol(mean)
  nlp <- family$K + family$n.sd
  nload <- if (is.null(pars$loading)) 0L else family$nlp - nlp
  gradient <- if (deriv) array(0, c(nrow(mean), J, nlp + nload))
  # Direct integration is cheap for two categories or degenerate rates.
  # For several categories integrate over the common denominator instead.
  gh <- .logistic_normal_hermite(max(40L, family$nodes))
  gh$lookup <- pars$lookup
  previous.sd <- lookup <- raw <- NULL
  last.sd <- last.loading <- contrasts <- NULL
  for (i in seq_len(nrow(mean))) {
    sd <- pars$sd[i, ]
    loading <- if (nload) {
      if (family$rank > 1L) pars$loading[i, , ] else pars$loading[i, ]
    }
    if (anyNA(sd) || anyNA(pars$location[i, ]) || anyNA(loading)) {
      mean[i, ] <- variance[i, ] <- NA_real_
      if (deriv) gradient[i, , ] <- NA_real_
      next
    }
    factor <- any(loading != 0)
    nodes <- NULL
    if (factor && family$rank >= 4L) {
      if (!identical(last.sd, sd) || !identical(last.loading, loading)) {
        if (is.null(raw)) raw <- .mln_high_normal(J + family$rank)
        last.sd <- sd
        last.loading <- loading
        contrasts <- .mln_high_nodes(sd, loading, raw)
      }
      nodes <- contrasts
    } else if (factor && is.matrix(loading) && J <= 5L && any(sd > 0)) {
      if (!identical(last.sd, sd) || !identical(last.loading, loading)) {
        last.sd <- sd
        last.loading <- loading
        contrasts <- .mln_contrast_rule(sd, loading)
      }
      nodes <- contrasts
    }
    if (is.null(nodes) && factor && J > 2L && any(sd > 0)) {
      # SD intercepts are common across prediction rows. Reuse their
      # rate integrals for every conditional mean at every score node.
      if (!identical(previous.sd, sd)) {
        previous.sd <- sd
        lookup <- if (max(sd) <= 1.5 && (is.matrix(loading) ||
                                        (J >= 10L && length(unique(sd)) <= 4L)))
          .mln_rate_lookup(sd, gh, deriv && family$n.sd > 0L)
      }
      row <- .mln_factor_moments(pars$location[i, ], sd, loading, pars$ref,
                                 family, rule, deriv, lookup)
      mean[i, ] <- row$mean
      variance[i, ] <- row$variance
      if (deriv) gradient[i, , ] <- row$gradient
      next
    }
    if (is.null(nodes) && J > 2L && sum(sd > 0) > 1L && max(sd) <= 8) {
      inner <- gh
      if (max(sd) > 1.5) {
        # At high dispersion the lognormal Laplace transform changes
        # sharply between adjacent Hermite nodes. Use a denser normal mesh.
        z <- seq(-10, 10, length.out = ceiling(32 * max(sd)) + 1L)
        weight <- stats::dnorm(z)
        inner <- list(nodes = z, weights = weight / sum(weight))
      }
      row <- .mln_rate_moments(pars$location[i, ], sd, inner, deriv, family$sd.group)
      mean[i, ] <- row$mean
      variance[i, ] <- row$variance
      if (deriv) gradient[i, , seq_len(nlp)] <- row$gradient[, -pars$ref, drop = FALSE]
      next
    }
    # The derivative by group requires errors in the original coordinates.
    if (is.null(nodes)) {
      nodes <- if (factor && is.matrix(loading)) {
        .mln_factor_nodes(loading, location = if (family$rank == 3L) pars$location[i, ])
      } else if (factor) .mln_one_normal(sd, loading, pars$ref) else
        rule(sd, independent = family$n.sd > 1L)
    }
    w <- nodes$weights
    noise <- nodes$noise
    p <- .mln_probabilities(pars$location[i, ], noise)
    m <- drop(crossprod(w, p))
    mean[i, ] <- m / sum(m)
    large <- which.max(m)
    centered <- sweep(p, 2L, m, "-")
    if (m[large] > 0.5) {
      complement <- rowSums(p[, -large, drop = FALSE])
      centered[, large] <- complement - sum(w * complement)
    }
    variance[i, ] <- drop(crossprod(w, centered^2))

    if (deriv) {
      # Differentiate the softmax at each node, then average the Jacobians.
      jac <- -crossprod(w * p, p)
      diag(jac) <- 0
      diag(jac) <- -rowSums(jac)
      gradient[i, , seq_len(family$K)] <- jac[, -pars$ref, drop = FALSE]
      if (!is.null(nodes$axes)) {
        gradient[i, , family$K + seq_len(family$n.sd + nload)] <-
          .mln_oriented_deriv(p, w, loading, sd, nodes, family, pars$ref)
        next
      } else if (factor) {
        map <- if (family$rank > 1L) family$loading.map else cbind(seq_len(family$K), 1L)
        z <- as.matrix(nodes$factor)
        for (j in seq_len(ncol(z))) {
          g <- -crossprod(w * z[, j] * p, p)
          diag(g) <- 0
          diag(g) <- -rowSums(g)
          ix <- which(map[, 2L] == j)
          pos <- seq_len(J)[-pars$ref][map[ix, 1L]]
          gradient[i, , nlp + ix] <- g[, pos, drop = FALSE]
        }
      }
      if (family$n.sd && any(sd > 0)) {
        err <- if (factor) nodes$specific else noise
        d <- -crossprod(w * p, p * err)
        gradient[i, , family$K + seq_len(family$n.sd)] <-
          .mln_sd_gradient(d, family$sd.group)
      }
    }
  }
  list(mean = mean, variance = variance, gradient = gradient)
}

.mln_predict <- function(family, se = FALSE, eta = NULL, y = NULL,
                         X = NULL, beta = NULL, off = NULL, Vb = NULL, ...) {
  if (is.null(eta)) {
    if (is.null(attr(X, "lpi"))) attr(X, "lpi") <- list(seq_len(ncol(X)))
    if (!is.list(off)) off <- list(off)
    eta <- .dirichlet_eta(X, beta, off)
  } else se <- FALSE
  pars <- .mln_parameters(eta, family)
  mom <- .mln_probability_moments(pars, family, .mln_probability_rule(family), se)
  if (!se) return(list(fit = mom$mean))

  # A shared coefficient can affect more than one mean or the scale.
  jj <- attr(X, "lpi")
  se.fit <- mom$mean
  for (k in seq_len(ncol(se.fit))) {
    gradient <- matrix(0, nrow(X), ncol(X))
    for (j in seq_along(jj)) {
      ix <- jj[[j]]
      gradient[, ix] <- gradient[, ix, drop = FALSE] +
        X[, ix, drop = FALSE] * mom$gradient[, k, j]
    }
    se.fit[, k] <- sqrt(pmax(0, rowSums((gradient %*% Vb) * gradient)))
  }
  list(fit = mom$mean, se.fit = se.fit)
}

# Conditional Gaussian rules for the count margins. For a small number of
# categories draw contrasts directly from their covariance. Given differences
# between all the other logits, the remaining Gaussian error in log odds j
# has variance 1/P[j,j], with P the precision matrix on the contrast space.
.mln_factor_margin_nodes <- function(sd, loading, ref, total, raw) {
  J <- length(sd)
  if (is.matrix(loading) && ncol(loading) == J - 1L && any(sd > 0)) {
    # The axes can span every Gaussian contrast. Absorb the independent
    # component without increasing the integration dimension.
    A <- cbind(loading, diag(sd))
    sv <- svd(sweep(A, 2L, A[ref, ], "-"), nu = J - 1L, nv = 0L)
    nodes <- .mln_factor_nodes(sweep(sv$u, 2L, sv$d[seq_len(J - 1L)], "*"), total)
    nodes$collapsed <- TRUE
    return(nodes)
  }
  if (is.matrix(loading) && max(sd) * sqrt(total) < 0.1) {
    nodes <- .mln_factor_nodes(loading, total)
    if (all(sd == 0)) return(nodes)
    # Nearly pure factors require a dense mesh even with many categories.
    # Pair opposite small independent errors at each mesh point to recover
    # the pure factor CDF smoothly as the errors go to zero.
    ix <- rep_len(seq_len(nrow(raw$nodes)), length(nodes$weights))
    noise <- sweep(raw$nodes[ix, -seq_len(ncol(loading)), drop = FALSE], 2L, sd, "*")
    return(list(noise = rbind(nodes$noise + noise, nodes$noise - noise),
                specific = rbind(noise, -noise), weights = rep(nodes$weights / 2, 2L)))
  }
  if (J == 2L || all(sd == 0)) return(.mln_one_normal(sd, loading, ref, total))
  base <- which.min(sd)
  b <- as.matrix(loading)
  b <- sweep(b, 2L, b[base, ], "-")
  k <- ncol(b)
  if (k == 1L) b <- b * sign(b[which.max(abs(b))]) else
    b <- b %*% .mln_factor_predict_axes(b)
  # A coarse Gaussian contrast rule may miss a sharp binomial transition.
  width <- max(apply(b, 2L, function(v) diff(range(v))))
  sharp <- max(sd) < (if (k == 1L) 0.05 else 0.2) * width && width * sqrt(total) > 8
  if (J <= 4L && !sharp && min(sd) > 1e-6 * max(sd, abs(b))) {
    C <- diag(J)[-base, , drop = FALSE]
    C[, base] <- -1
    V <- diag(sd[-base]^2) + sd[base]^2 + tcrossprod(b[-base, , drop = FALSE])
    R <- chol(V)
    P <- crossprod(C, chol2inv(R) %*% C)
    nodes <- .logistic_normal_rule(J - 1L)
    noise <- matrix(0, nrow(nodes$nodes), J)
    noise[, -base] <- nodes$nodes %*% R
    return(list(noise = noise, weights = nodes$weights, precision = P))
  }
  # For larger or singular models condition on the shared factors as well.
  specific <- sweep(raw$nodes[, -seq_len(k), drop = FALSE], 2L, sd, "*")
  list(noise = specific + tcrossprod(raw$nodes[, seq_len(ncol(b)), drop = FALSE], b),
       specific = specific, weights = raw$weights)
}

# Given the differences among the other logits, the log odds for category j
# are Gaussian. The precision-weighted mean of the other errors is independent
# of their differences, and of error j. Integrating their common shift and
# error j on a fine mesh resolves sharp binomial CDFs at large trial totals.
.mln_marginal_rules <- function(location, sd, noise, weight, total,
                                cols = seq_along(sd), precision = NULL, specific = NULL) {
  p <- .mln_probabilities(location, noise)
  logits <- log(p) - log(.mln_complement(p))
  if (!is.null(precision)) {
    center <- logits - sweep(noise %*% precision, 2L, diag(precision), "/")
    spread <- 1 / sqrt(diag(precision))
  } else if (length(sd) > 2L && any(sd > 0)) {
    if (!is.null(specific)) noise <- specific
    # A deterministic competitor fixes the common shift exactly.
    fixed <- sd < .Machine$double.eps
    precision <- ifelse(fixed, 0, 1 / sd^2)
    other <- vapply(seq_along(sd), function(j)
      if (any(fixed[-j])) 0 else 1 / sum(precision[-j]), numeric(1L))
    weighted <- sweep(noise, 2L, precision, "*")
    remaining <- rowSums(weighted) - weighted
    # When one SD is tiny, subtracting its term loses the other errors.
    j <- which.max(precision)
    remaining[, j] <- rowSums(weighted[, -j, drop = FALSE])
    shift <- sweep(remaining, 2L, other, "*")
    center <- logits - noise + shift
    spread <- sqrt(sd^2 + other)
  } else spread <- numeric(length(sd))
  lapply(cols, function(j) {
    x <- logits[, j]
    w <- weight
    s <- spread[j]
    if (s > .Machine$double.eps && all(is.finite(center[, j])) &&
        diff(range(center[, j])) < 20 * s) {
      # Match the first two moments of the conditional means within narrow
      # bins before smoothing them with the remaining Gaussian error.
      m <- center[, j]
      width <- if (length(sd) <= 4L) s / 32 else s / 8
      bin <- floor((m - min(m)) / width)
      group <- match(bin, unique(bin))
      sums <- rowsum(cbind(w, w * m), group)
      mu <- sums[, 2L] / sums[, 1L]
      delta <- sqrt(rowsum(w * (m - mu[group])^2, group)[, 1L] / sums[, 1L])
      nodes <- c(mu - delta, mu + delta)
      step <- max(s / 150, min(s / 2, 1.5 / sqrt(total)))
      x <- seq(min(nodes) - 10 * s, max(nodes) + 10 * s, by = step)
      w <- drop(stats::dnorm(outer(x, nodes, "-"), sd = s) %*% rep(sums[, 1L], 2L))
      w <- w / sum(w)
    } else if (length(w) > 1024L) {
      return(.mln_compact_margin(x, w, total))
    }
    list(reflect = x > 0, rare = stats::plogis(-abs(x)), logw = log(w))
  })
}

# Very different SDs can leave thousands of nodes in a marginal rule.
# In narrow log-odds bins, replace the smaller binomial probabilities by
# a two-node Gaussian rule with the same first three moments. Keep both
# sides of 0.5 separate and shrink bin widths as the trial total increases.
.mln_compact_margin <- function(x, w, total) {
  rare <- stats::plogis(-abs(x))
  bin <- floor(x * (8 * sqrt(total)))
  key <- unique(bin)
  if (!all(is.finite(key)) || length(key) > length(bin) / 4L)
    return(list(reflect = x > 0, rare = rare, logw = log(w)))
  group <- match(bin, key)
  sums <- rowsum(cbind(w, w * rare), group)
  m <- sums[, 2L] / sums[, 1L]
  u <- rare - m[group]
  v <- rowsum((w * u^2) * cbind(1, u), group)
  variance <- v[, 1L] / sums[, 1L]
  offset <- ifelse(variance == 0, 0, 0.5 * (v[, 2L] / v[, 1L]))
  radius <- sqrt(variance + offset^2)
  fraction <- ifelse(radius == 0, 1, (1 + offset / radius) / 2)
  nodes <- m + offset + c(-radius, radius)
  weights <- rep(sums[, 1L], 2L) * c(fraction, 1 - fraction)
  keep <- which(weights > 0)
  list(reflect = rep(key >= 0, 2L)[keep], rare = pmax(0, pmin(0.5, nodes[keep])),
       logw = log(weights[keep]))
}

# Given the latent probabilities, each category count is binomial. Mix its
# discrete tails, keeping log probabilities and reflecting dominant categories.
.mln_count_cdf <- function(pars, family, rule, total, p, rest) {
  # Divide an approximate 96 MiB cache across rows, favouring short rules.
  # Each node contains a logical and two doubles. Long rules can occur when
  # some category SDs are nearly zero. Recompute those only as needed.
  cache <- vector("list", length(total))
  row_budget <- 96 * 1024^2 / length(total)
  raw <- NULL
  function(q, log_p = FALSE, lower_tail = TRUE) {
    value <- pars$location
    value[] <- rep_len(floor(q), length(value))
    below <- which(value < 0)
    above <- which(value >= total)
    for (i in seq_len(nrow(value))) {
      cols <- which(value[i, ] >= 0 & value[i, ] < total[i])
      if (!length(cols)) next
      # With a single trial the margins are Bernoulli with parameter E[p].
      if (total[i] == 1) {
        value[i, cols] <- log(if (lower_tail) rest[i, cols] else p[i, cols])
        next
      }
      margins <- cache[[i]]
      needed <- if (is.null(margins)) seq_len(ncol(value)) else
        cols[vapply(margins[cols], is.null, logical(1L))]
      if (length(needed)) {
        sd <- pars$sd[i, ]
        loading <- if (!is.null(pars$loading)) {
          if (family$rank > 1L) pars$loading[i, , ] else pars$loading[i, ]
        }
        if (family$rank >= 4L && any(loading != 0)) {
          if (is.null(raw)) raw <<- .mln_high_normal(length(sd) + family$rank)
          nodes <- .mln_high_nodes(sd, loading, raw, total[i])
          # For antithetic points, condition on the other specific
          # errors before integrating the remaining Gaussian margin.
          nodes$collapsed <- nodes$joint
        } else if (any(loading != 0)) {
          if (is.null(raw) && any(sd > 0) && length(sd) > 2L)
            raw <<- .logistic_normal_rule(length(sd) + family$rank)
          nodes <- .mln_factor_margin_nodes(sd, loading, pars$ref, total[i], raw)
        } else nodes <- rule(sd)
        # A collapsed rule already integrates all independent errors.
        if (isTRUE(nodes$collapsed)) sd[] <- 0
        margins[needed] <- .mln_marginal_rules(pars$location[i, ], sd,
          nodes$noise, nodes$weights, total[i], needed, nodes$precision, nodes$specific)
        if (is.null(cache[[i]])) {
          bytes <- vapply(margins, function(m) 600 + 20 * length(m$reflect), numeric(1L))
          ranked <- order(bytes)
          omit <- ranked[cumsum(bytes[ranked]) > row_budget]
          cache[[i]] <<- replace(margins, omit, list(NULL))
        }
      }
      for (j in cols) {
        k <- value[i, j]
        margin <- margins[[j]]
        reflect <- margin$reflect
        lp <- numeric(length(reflect))
        lp[!reflect] <- stats::pbinom(k, total[i], margin$rare[!reflect],
          log.p = TRUE, lower.tail = lower_tail)
        lp[reflect] <- stats::pbinom(total[i] - k - 1, total[i], margin$rare[reflect],
          log.p = TRUE, lower.tail = !lower_tail)
        lp <- lp + margin$logw
        peak <- max(lp)
        value[i, j] <- if (peak == -Inf) -Inf else min(0, peak + log(sum(exp(lp - peak))))
      }
    }
    value[below] <- if (lower_tail) -Inf else 0
    value[above] <- if (lower_tail) 0 else -Inf
    if (log_p) value else exp(value)
  }
}

.mln_diagnostics <- function(mu, wt, scale, y, eta = NULL, family) {
  if (is.null(eta)) eta <- mu
  if (is.character(family$refcat)) family$category.names <- colnames(y)
  pars <- .mln_parameters(eta, family)
  if (!is.matrix(y) || !identical(dim(y), dim(pars$location)))
    stop("Multinomial logistic-normal diagnostics require the response count matrix",
      call. = FALSE)
  dimnames(pars$location) <- dimnames(y)
  total <- rowSums(y)
  rule <- .mln_probability_rule(family)
  mom <- .mln_probability_moments(pars, family, rule)
  p <- mom$mean
  rest <- .mln_complement(p)
  # Total variance includes both the multinomial sampling and latent variation.
  variance <- total * (p * rest + (total - 1) * mom$variance)
  cdf <- .mln_count_cdf(pars, family, rule, total, p, rest)
  list(mean = total * p, variance = variance, continuous = FALSE,
    cdf = cdf, cdf_left = function(q, log_p = FALSE, lower_tail = TRUE)
      cdf(ceiling(q) - 1, log_p, lower_tail),
    qf = NULL, independent = FALSE, joint_available = TRUE,
    approximation = "Numerically integrated binomial margins",
    dependence_reason = "Response columns share a fixed row sum.",
    rd = function() {
      draw <- .mln_rd(eta, total, scale, family)
      dimnames(draw) <- dimnames(y)
      draw
    },
    diagnostic_residuals = function(y, type) {
      residual <- y * rest - (total - y) * p
      if (type == "response") return(residual)
      if (type != "pearson")
        stop("Use PIT, quantile, response or Pearson residuals for individual categories",
          call. = FALSE)
      weights <- if (is.null(wt)) rep(1, nrow(y)) else rep_len(wt, nrow(y))
      r <- sqrt(weights) * residual / sqrt(variance)
      r[residual == 0] <- 0
      r[weights == 0, ] <- 0
      r
    })
}

.mln_residuals <- function(object, type = c("deviance", "pearson", "response")) {
  type <- match.arg(type)
  # The NCV jackknife updates only fitted.values. All links are identity.
  eta <- as.matrix(object$fitted.values)
  wt <- object$prior.weights
  y <- object$y
  if (type == "deviance") return(sqrt(.mln_deviance(y, eta, wt, object$family)))
  d <- .mln_diagnostics(eta, wt, 1, y, eta, object$family)
  d$diagnostic_residuals(y, type)
}
