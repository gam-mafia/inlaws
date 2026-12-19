# log(1 + exp(x)) and its Taylor coefficients. The two logistic tails
# are computed independently so that derivatives survive when one rounds to 1.
.xb_softplus <- function(x, j, order) {
  v <- x[, 1L]
  e <- exp(-abs(v))
  d <- list(pmax(v, 0) + log1p(e))
  if (order) {
    p <- ifelse(v < 0, e, 1)/(1+e)
    q <- ifelse(v < 0, 1, e)/(1+e)
    pq <- p*q
    d <- c(d, list(p, pq/2, pq*(q-p)/6, pq*(1-6*pq)/24))
  }
  j$compose(x, d)
}

.xb_lgamma <- function(x, log_x, j) {
  # Shift small shapes by one to differentiate the Gamma pole in log space.
  shifted <- x[, 1L] < 1
  x[, 1L] <- x[, 1L] + shifted
  ans <- j$lgamma(x)
  ans[shifted, ] <- ans[shifted, , drop = FALSE] -
    log_x[shifted, , drop = FALSE]
  ans
}

.xb_log_beta <- function(a, b, log_a, log_b, phi, log_phi, j) {
  ans <- .xb_lgamma(a, log_a, j) + .xb_lgamma(b, log_b, j) -
    .xb_lgamma(phi, log_phi, j)
  ans[, 1L] <- lbeta(a[, 1L], b[, 1L])
  ans
}

.xb_interior <- function(y, v, a, b, normalizer, j, order) {
  log_y <- log(y)
  log_q <- log1p(-y)
  c0 <- j$constant
  # For positive v, dividing by u first preserves the difference when u
  # dominates y and 1-y. Otherwise the log-sum-exp form handles small y or u.
  large <- v[, 1L] > 0
  odds <- c0(numeric(length(y)))
  if (any(large)) {
    z <- v[large, , drop = FALSE]
    odds[large, ] <- .xb_softplus(c0(log_y[large]) - z, j, order) -
      .xb_softplus(c0(log_q[large]) - z, j, order)
  }
  if (any(!large)) {
    z <- v[!large, , drop = FALSE]
    log_sum <- function(x) {
      value <- .xb_softplus(z - c0(x), j, order)
      # Avoid subtracting two large, nearly equal numbers in the value.
      value[, 1L] <- pmax(x, z[, 1L]) + log1p(exp(-abs(z[, 1L] - x)))
      value
    }
    odds[!large, ] <- log_sum(log_y[!large]) - log_sum(log_q[!large])
  }
  log_x <- -.xb_softplus(-odds, j, order)
  log_1_x <- -.xb_softplus(odds, j, order)
  log_width <- .xb_softplus(v + c0(rep(log(2), length(y))), j, order)
  one <- c0(rep(1, length(y)))
  ans <- j$multiply(a - one, log_x) + j$multiply(b - one, log_1_x) -
    normalizer - log_width
  # dbeta's deviance formula is more accurate than subtracting the log
  # normalizer at high precision. Evaluate from the nearer boundary.
  reflect <- odds[, 1L] > 0
  x <- exp(ifelse(reflect, log_1_x[, 1L], log_x[, 1L]))
  use <- x > 0
  ans[use, 1L] <- stats::dbeta(x[use], ifelse(reflect, b[, 1L], a[, 1L])[use],
    ifelse(reflect, a[, 1L], b[, 1L])[use], log = TRUE) - log_width[use, 1L]
  ans
}

# Integrate in latent logit coordinates, where the beta kernel has its mode
# at log(a/b), even when either shape is below one. The moving boundary is
# included in the integrand via a translation. Panel geometry and scaling
# are held fixed during differentiation.
.xb_tail_integral <- function(a, b, log_a, log_b, normalizer, bound, j, order) {
  n <- nrow(a)
  c0 <- j$constant
  mode <- log_a[, 1L] - log_b[, 1L]
  peak <- pmin(mode, bound[, 1L])
  span <- bound[, 1L] - peak
  ref <- bound - c0(span)
  log_x <- -.xb_softplus(-ref, j, order)
  log_1_x <- -.xb_softplus(ref, j, order)
  a0 <- a[, 1L]
  b0 <- b[, 1L]
  # When the mode is far right, use a finite panel over the nearly flat
  # part of the kernel. Start the infinite panel near the logistic transition.
  edge <- pmin(peak, pmax(0, log_a[, 1L]))
  shift <- peak - edge
  panel <- span + shift
  px <- stats::plogis(edge)
  pc <- stats::plogis(-edge)
  slope <- pmax(0, a0*pc - b0*px)
  curvature <- sqrt(a0 + b0)*sqrt(px)*sqrt(pc)
  width <- 1/pmin(a0, pmax(slope, curvature))
  reference <- j$multiply(a, log_x) + j$multiply(b, log_1_x) - normalizer

  answer <- c0(rep(NaN, n))
  remaining <- which(is.finite(width) & width > 0 & is.finite(reference[, 1L]))
  for (size in c(16L, 32L, 64L, 128L, 256L)) {
    if (!length(remaining)) break
    rule <- .gauss_legendre(size)
    node <- (rule$nodes + 1)/2
    idx <- rep(remaining, each = size)
    u <- rep(node, length(remaining))
    at <- -shift[idx] - width[idx]*u/(1-u)
    log_weight <- log(width[idx]) - 2*log1p(-u) +
      rep(log(rule$weights/2), length(remaining))
    above <- remaining[panel[remaining] > 0]
    if (length(above)) {
      kk <- rep(above, each = size)
      idx <- c(idx, kk)
      at <- c(at, -shift[kk] + panel[kk]*rep(node, length(above)))
      log_weight <- c(log_weight, log(panel[kk]) +
        rep(log(rule$weights/2), length(above)))
    }
    ref_i <- ref[idx, , drop = FALSE]
    z <- ref_i + c0(at)
    lx <- -.xb_softplus(-z, j, order) - log_x[idx, , drop = FALSE]
    lc <- -.xb_softplus(z, j, order) - log_1_x[idx, , drop = FALSE]
    # For narrow beta kernels, adjacent log probabilities agree to many
    # digits. A large shape amplifies rounding in their difference and
    # prevents quadrature convergence. For p = plogis(ref) and step h,
    # (1 - plogis(ref + h)) / (1 - p) = 1 / (1 + p * expm1(h)).
    # Reflect for the other ratio. The direct form avoids overflow for
    # distant nodes. Only the constant terms enter the exponential scale.
    near <- abs(at) < 0.1
    if (any(near)) {
      r <- ref_i[near, 1L]
      lx[near, 1L] <- -log1p(stats::plogis(-r) * expm1(-at[near]))
      lc[near, 1L] <- -log1p(stats::plogis(r) * expm1(at[near]))
    }
    log_f <- j$multiply(a[idx, , drop = FALSE], lx) +
      j$multiply(b[idx, , drop = FALSE], lc)
    log_f[, 1L] <- log_f[, 1L] + log_weight
    # Very distant nodes can overflow their log derivatives. Their
    # unscaled probability and every representable contribution are zero.
    active <- is.finite(log_f[, 1L])
    reference_weight <- stats::ave(ifelse(active, log_f[, 1L], -Inf), idx, FUN = max)
    active <- active & log_f[, 1L] - reference_weight > -650
    log_f[, 1L] <- log_f[, 1L] - reference_weight
    log_f[!active, ] <- 0
    f <- j$exp(log_f)
    f[!active, ] <- 0
    value <- j$log(rowsum(f, idx, reorder = FALSE))
    value[, 1L] <- value[, 1L] + reference_weight[seq.int(1L,
      length(remaining)*size, by = size)]
    value <- value + reference[remaining, , drop = FALSE]
    error <- abs(value - answer[remaining, , drop = FALSE])/(1 + abs(value))
    answer[remaining, ] <- value
    tolerance <- if (size == 256L) 1e-7 else 2e-10
    converged <- rowSums(error <= tolerance, na.rm = TRUE) == ncol(error)
    remaining <- remaining[!converged]
  }
  answer[remaining, ] <- NaN
  answer
}

.xb_endpoints <- function(a, b, log_a, log_b, normalizer, v, j, order) {
  bound <- -.xb_softplus(-v, j, order)
  log_x <- -.xb_softplus(-bound, j, order)
  x <- exp(log_x[, 1L])
  value <- suppressWarnings(stats::pbeta(x, a[, 1L], b[, 1L], log.p = TRUE))
  exact <- is.finite(value) & x >= .Machine$double.xmin
  if (!order && all(exact)) return(j$constant(value))

  # Differentiate the smaller tail and complement its Taylor coefficients
  # when the requested mass is larger than one half.
  reflect <- value > -log(2)
  reflect[is.na(reflect)] <- FALSE
  ar <- a
  br <- b
  lar <- log_a
  lbr <- log_b
  ar[reflect, ] <- b[reflect, , drop = FALSE]
  br[reflect, ] <- a[reflect, , drop = FALSE]
  lar[reflect, ] <- log_b[reflect, , drop = FALSE]
  lbr[reflect, ] <- log_a[reflect, , drop = FALSE]
  bound[reflect, ] <- -bound[reflect, , drop = FALSE]

  # I_x(a,b) = x^a/[a B(a,b)] * (1 + O((b+1)x)); the correction and
  # its first four derivatives are below roundoff in this region.
  if (any(reflect)) log_x[reflect, ] <-
    -.xb_softplus(-bound[reflect, , drop = FALSE], j, order)
  tiny <- log_x[, 1L] + log1p(br[, 1L]) < -42
  small <- j$constant(numeric(length(x)))
  if (any(tiny)) small[tiny, ] <- (j$multiply(ar, log_x) - lar - normalizer)[tiny, , drop = FALSE]
  if (any(!tiny)) {
    i <- which(!tiny)
    small[i, ] <- .xb_tail_integral(ar[i, , drop = FALSE], br[i, , drop = FALSE],
      lar[i, , drop = FALSE], lbr[i, , drop = FALSE], normalizer[i, , drop = FALSE],
      bound[i, , drop = FALSE], j, order)
  }
  if (any(reflect)) {
    z <- small[reflect, , drop = FALSE]
    complement <- -j$expm1(z)
    small[reflect, ] <- j$log(complement)
  }
  small[exact, 1L] <- value[exact]
  small
}

.xb_log_likelihood <- function(y, eta, wt = NULL, order = 0L) {
  n <- length(y)
  j <- .gen_gamma_jets(order)
  c0 <- j$constant
  wt <- rep_len(if (is.null(wt)) 1 else wt, n)
  active <- wt > 0
  ell <- c0(numeric(n))
  bad <- function() {
    ell[active, 1L] <- -Inf
    list(ell = ell, powers = j$powers)
  }
  eta <- eta[active, , drop = FALSE]
  if (!nrow(eta)) return(list(ell = ell, powers = j$powers))
  if (any(!is.finite(eta))) return(bad())
  exceedance <- exp(eta[, 3L])
  if (any(!is.finite(exceedance) | exceedance <= 0)) return(bad())

  y <- y[active]
  z <- lapply(1:3, function(k) {
    x <- c0(eta[, k])
    if (order) x[, which(j$powers[, k] == 1L & rowSums(j$powers) == 1L)] <- 1
    x
  })
  log_phi <- z[[2L]]
  log_a <- log_phi - .xb_softplus(-z[[1L]], j, order)
  log_b <- log_phi - .xb_softplus(z[[1L]], j, order)
  a <- j$exp(log_a)
  b <- j$exp(log_b)
  phi <- j$exp(log_phi)
  if (any(!is.finite(phi[, 1L]) | a[, 1L] <= 0 | b[, 1L] <= 0)) return(bad())
  normalizer <- .xb_log_beta(a, b, log_a, log_b, phi, log_phi, j)
  mid <- y > 0 & y < 1
  ans <- c0(numeric(length(y)))
  if (any(mid)) {
    ans[mid, ] <- .xb_interior(y[mid], z[[3L]][mid, , drop = FALSE],
      a[mid, , drop = FALSE], b[mid, , drop = FALSE],
      normalizer[mid, , drop = FALSE], j, order)
  }
  for (endpoint in c(0, 1)) {
    i <- which(y == endpoint)
    if (!length(i)) next
    shapes <- if (endpoint == 0) list(a, b, log_a, log_b) else list(b, a, log_b, log_a)
    ans[i, ] <- .xb_endpoints(shapes[[1L]][i, , drop = FALSE],
      shapes[[2L]][i, , drop = FALSE], shapes[[3L]][i, , drop = FALSE],
      shapes[[4L]][i, , drop = FALSE], normalizer[i, , drop = FALSE],
      z[[3L]][i, , drop = FALSE], j, order)
  }
  if (any(!is.finite(ans))) return(bad())
  ell[active, ] <- ans*wt[active]
  list(ell = ell, powers = j$powers)
}

.xb_derivatives <- function(y, eta, wt = NULL, order = 0L) {
  result <- .xb_log_likelihood(y, eta, wt, order)
  ans <- list(l = sum(result$ell[, 1L]), l0 = result$ell[, 1L])
  if (!is.finite(ans$l) || !order) return(ans)
  degree <- rowSums(result$powers)
  for (d in seq_len(order)) {
    i <- which(degree == d)
    p <- result$powers[i, , drop = FALSE]
    index <- base::order(-p[, 1L], -p[, 2L])
    fact <- apply(factorial(p[index, , drop = FALSE]), 1L, prod)
    ans[[paste0("l", d)]] <- sweep(result$ell[, i[index], drop = FALSE], 2L, fact, `*`)
  }
  ans
}
