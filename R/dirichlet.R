#' Dirichlet mean and concentration additive models
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' A general family for strictly positive compositional responses, fitted by
#' [mgcv::gam()] with REML smoothing parameter estimation.
#'
#' @param K Number of non-reference components: the response has `K + 1`
#'   columns and the model has `K + 1` linear predictors.
#' @return An object inheriting from `general.family`, `extended.family`, and
#'   `family`.
#' @details
#' Supply a list of `K + 1` formulas. The first formula specifies a matrix
#' response. The first `K` predictors model log mean ratios relative to the
#' first response column; the final predictor models log concentration, phi.
#' With `mu = softmax(c(0, eta[1:K]))`, the Dirichlet shapes are `phi * mu`.
#' The concentration formula can be intercept-only or contain smooths.
#'
#' Responses must be finite, strictly between zero and one, and sum to one
#' within `sqrt(.Machine$double.eps)`. Only rounding-level discrepancies are
#' normalized. Missing observations follow `gam()`'s `na.action`. Nonnegative
#' weights multiply each observation's log likelihood; they are not trial
#' counts or inverse variances. At least one weight must be positive.
#'
#' Response predictions are matrices of mean proportions, in response-column
#' order. mgcv currently drops prediction column names; component names are
#' retained in `colnames(fit$y)` and in simulated responses. Standard errors
#' use the full coefficient covariance. Link predictions contain `K` log
#' ratios followed by log concentration. Exponentiate the final column to
#' obtain concentration. `fitted()` retains these link-scale predictors.
#'
#' The family's `rd(mu, wt, scale)` callback takes link-scale predictors in
#' `mu` and returns a response matrix. The compatibility arguments `wt` and
#' `scale` do not change the distribution. For each coefficient draw,
#' `gratia::posterior_samples()` uses the full set of predictors to simulate
#' the components jointly. Mean proportions alone omit the concentration.
#' Very small shape parameters can yield simulated zeros through floating-point
#' underflow. Such draws cannot be used directly as fitting responses.
#'
#' Response residuals are componentwise differences. Pearson residuals are
#' nonnegative distances, one per observation, whose square is
#' `weight * (phi + 1) * sum((y - mu)^2 / mu)`. They account for the simplex
#' covariance, but are not normally distributed. Use simulation-based checks
#' via `mgcv::qq.gam(fit, type = "pearson", rep = 100)`. `gam.check()` and
#' `k.check()` request deviance residuals internally and are not supported.
#' Deviance residuals are not
#' defined here: an unrestricted saturated Dirichlet likelihood is unbounded.
#' Deviance and null deviance are `NA`, so no deviance explained is reported.
#'
#' This family supports REML, NCV, and QNCV in `gam()`.
#' `bam()` and `gamm()` are unavailable.
#' Fourth-order derivative storage grows as `choose(K + 4, 4)` per observation
#' for the highest order alone, so modest component counts are recommended.
#' Changing the reference by reordering columns can change penalized fits.
#'
#' The mean/concentration parameterization agrees with `brms::dirichlet()`
#' using its default logit mean link, log concentration link, and first-column
#' reference. The fitting criteria and uncertainty calculations differ:
#' this family uses penalized likelihood with smoothing parameter selection.
#' Use explicit namespaces when both packages are attached.
#' @template quantile-appraisal
#' @template likelihood-scale
#' @template list-offsets
#' @template ncv-neighbourhoods
#' @template ncv-jackknife-without-deviance
#'
#' @examples
#' set.seed(12)
#' n <- 150
#' dat <- data.frame(x = runif(n))
#' eta <- cbind(0, sin(2 * pi * dat$x), -dat$x)
#' mu <- exp(eta) / rowSums(exp(eta))
#' y <- matrix(rgamma(n * 3, shape = 12 * mu), n, 3)
#' y <- y / rowSums(y)
#' dat$y <- y
#' b <- mgcv::gam(list(y ~ s(x, k = 5), ~ s(x, k = 5), ~ 1),
#'                family = dirichlet(K = 2), data = dat, method = "REML")
#' head(predict(b, type = "response"))
#' head(exp(predict(b, type = "link")[, 3]))
#' @export
dirichlet <- function(K = 1) {
  if (length(K) != 1L || !is.numeric(K) || !is.finite(K) ||
      K < 1 || K != floor(K)) stop("K must be a positive integer")
  q <- K + 1L
  jets <- .dirichlet_jets(q)
  tri <- mgcv::trind.generator(q)

  ll <- function(y, X, coef, wt, family, offset = NULL, deriv = 0,
                 d1b = 0, d2b = 0, Hp = NULL, rank = 0, fh = NULL,
                 D = NULL, eta = NULL, ncv = FALSE, sandwich = FALSE) {
    supplied <- !is.null(eta)
    if (!supplied) eta <- .dirichlet_eta(X, coef, offset)
    order <- if (deriv == 0) 0L else if (deriv == 1) 2L else
      if (deriv < 4) 3L else 4L
    z <- .dirichlet_derivatives(y, eta, wt, jets, order)
    out <- list(l = z$l, l0 = z$l0)
    if (!deriv || (supplied && !is.finite(z$l))) return(out)
    if (!is.finite(z$l)) stop("non-finite Dirichlet derivatives at current coefficients")
    jj <- attr(X, "lpi")
    if (!is.null(jj)) out <- c(out, .inlaws_gamlss_gh(X, jj, z$l1, z$l2, tri$i2,
                          l3 = z$l3, i3 = tri$i3, l4 = z$l4, i4 = tri$i4,
                          d1b = d1b, d2b = d2b, deriv = deriv - 1,
                          fh = fh, D = D, sandwich = sandwich))
    if (ncv) out[c("l1", "l2", "l3")] <- z[c("l1", "l2", "l3")]
    out
  }

  preinitialize <- function(G) {
    y <- G$y
    if (!is.matrix(y) || !is.numeric(y) || ncol(y) != q)
      stop("Dirichlet response must be a numeric matrix with K + 1 columns")
    if (any(!is.finite(y)) || any(y <= 0 | y >= 1))
      stop("Dirichlet response entries must be finite and strictly between zero and one")
    if (any(abs(rowSums(y) - 1) > sqrt(.Machine$double.eps)))
      stop("Dirichlet response rows must sum to one")
    if (any(!is.finite(G$w)) || any(G$w < 0) || !any(G$w > 0))
      stop("Dirichlet weights must be finite, nonnegative, and include a positive weight")
    fam <- G$family
    fam$data <- list(component.names = colnames(y))
    fam$rd <- .dirichlet_rng(colnames(y))
    fam <- .inlaws_diagnostic_family(fam, "dirichlet")
    list(y = y / rowSums(y), family = fam)
  }

  initialize <- expression({
    nobs <- nrow(y)
    n <- rep(1, nobs)
    if (is.null(start)) start <- family$initial(y, x, weights, offset, E)
  })

  predict <- function(family, se = FALSE, eta = NULL, y = NULL, X = NULL,
                      beta = NULL, off = NULL, Vb = NULL) {
    # gratia passes the direct-eta result to rd(). The mean proportions
    # returned by predict.gam() have the same width but omit concentration.
    if (!is.null(eta)) return(list(fit = eta))
    eta <- .dirichlet_eta(X, beta, off)
    mu <- .dirichlet_parameters(eta)$mu
    colnames(mu) <- family$data$component.names
    if (!se) return(list(fit = mu))
    jj <- attr(X, "lpi")
    ans <- mu * 0
    for (j in seq_len(ncol(mu))) {
      gradient <- matrix(0, nrow(X), ncol(X))
      for (k in seq_len(ncol(mu) - 1L)) {
        d <- mu[, j] * ((j == k + 1L) - mu[, k + 1L])
        gradient[, jj[[k]]] <- gradient[, jj[[k]], drop = FALSE] +
          d * X[, jj[[k]], drop = FALSE]
      }
      ans[, j] <- sqrt(pmax(0, rowSums((gradient %*% Vb) * gradient)))
    }
    list(fit = mu, se.fit = ans)
  }

  residuals <- function(object, type = c("deviance", "pearson", "response")) {
    type <- match.arg(type)
    if (type == "deviance")
      stop("Dirichlet deviance residuals are undefined; use type = 'pearson' or 'response'")
    p <- .dirichlet_parameters(object$linear.predictors)
    r <- object$y - p$mu
    if (type == "response") return(r)
    sqrt(object$prior.weights * (p$phi + 1) * rowSums(r^2 / p$mu))
  }

  family <- structure(list(family = "dirichlet", link = NULL, nlp = q, ll = ll,
                 linfo = replicate(q, stats::make.link("identity"), simplify = FALSE),
                 tri = tri, initialize = initialize, initial = .dirichlet_initial,
                 ncv = .inlaws_gamlss_ncv, no.deviance.residuals = TRUE,
                 preinitialize = preinitialize,
                 postproc = expression({
                   attr(object, "gratia.default_residual_type") <- "quantile"
                   object$deviance <- object$null.deviance <- NA_real_
                 }),
                 predict = predict, residuals = residuals, rd = .dirichlet_rng(),
                 sandwich = function(y, X, coef, wt, family, offset = NULL)
                   ll(y, X, coef, wt, family, offset, deriv = 1, sandwich = TRUE)$lbb,
                 d2link = 1, d3link = 1, d4link = 1, ls = 1,
                 available.derivs = 2, discrete.ok = FALSE),
            class = c("general.family", "extended.family", "family"))
  .inlaws_general_family(.inlaws_diagnostic_family(family, "dirichlet"))
}

.dirichlet_eta <- function(X, beta, offset) {
  jj <- attr(X, "lpi")
  eta <- matrix(0, nrow(X), length(jj))
  for (j in seq_along(jj)) {
    eta[, j] <- drop(X[, jj[[j]], drop = FALSE] %*% beta[jj[[j]]])
    if (length(offset) >= j && !is.null(offset[[j]]))
      eta[, j] <- eta[, j] + offset[[j]]
  }
  eta
}

# Bind names to each fit without retaining the setup or its response.
.dirichlet_rng <- function(component_names = NULL) {
  force(component_names)
  function(mu, wt, scale) {
    p <- .dirichlet_parameters(mu)
    draw <- .inlaws_dirichlet_draw(p$mu * p$phi, p$logmu)
    colnames(draw) <- component_names
    draw
  }
}

.dirichlet_parameters <- function(eta) {
  q <- ncol(eta)
  z <- cbind(0, eta[, seq_len(q - 1L), drop = FALSE])
  z <- z - apply(z, 1L, max)
  logmu <- z - log(rowSums(exp(z)))
  list(mu = exp(logmu), logmu = logmu, phi = exp(eta[, q]))
}

# Taylor coefficients use multi-index factorial scaling. Ordered tuples match
# mgcv's symmetric derivative packing exactly. Cache convolution indices once.
.dirichlet_jets <- function(q) {
  tuples <- list(integer())
  extend <- function(prefix, lo, left) {
    if (!left) { tuples[[length(tuples) + 1L]] <<- prefix; return(invisible(NULL)) }
    for (j in seq.int(lo, q)) extend(c(prefix, j), j, left - 1L)
  }
  for (r in 1:4) extend(integer(), 1L, r)
  powers <- matrix(vapply(tuples, tabulate, integer(q), nbins = q),
                   nrow = length(tuples), ncol = q, byrow = TRUE)
  degree <- rowSums(powers)
  # For a left term of degree d, only the packed prefix through degree
  # 4 - d can contribute. Enumerating these products visits each valid
  # decomposition once (at most 2^4 per output), in left-index order.
  counts <- cumsum(tabulate(degree + 1L, nbins = 5L))[5L - degree]
  left <- rep.int(seq_along(tuples), counts)
  right <- sequence(counts)
  # Every exponent is one digit, so concatenation gives an exact key
  # even when q is too large to pack the powers in an integer.
  key <- function(x) do.call(paste0, as.data.frame(x))
  target <- powers[left, , drop = FALSE] + powers[right, , drop = FALSE]
  column <- match(key(target), key(powers))
  groups <- split(seq_along(left), column)
  pairs <- unname(lapply(groups, function(j) list(left = left[j], right = right[j])))
  list(powers = powers, degree = degree, pairs = pairs,
       factorial = apply(powers, 1L, function(a) prod(factorial(a))))
}

.dirichlet_multiply <- function(a, b, jets) {
  ans <- a * 0
  for (j in seq_len(ncol(a))) {
    ix <- jets$pairs[[j]]
    ans[, j] <- rowSums(a[, ix$left, drop = FALSE] * b[, ix$right, drop = FALSE])
  }
  ans
}

.dirichlet_compose <- function(a, derivatives, jets, order) {
  delta <- a
  delta[, 1L] <- 0
  ans <- a * 0
  ans[, 1L] <- derivatives[[1L]]
  power <- delta
  for (r in seq_len(order)) {
    ans <- ans + power * (derivatives[[r + 1L]] / factorial(r))
    if (r < order) power <- .dirichlet_multiply(power, delta, jets)
  }
  ans
}

.dirichlet_derivatives <- function(y, eta, wt, jets, order = 4L) {
  n <- nrow(y); q <- ncol(y)
  if (is.null(wt)) wt <- rep(1, n)
  p <- .dirichlet_parameters(eta)
  log_alpha <- p$logmu + eta[, q]
  active <- wt > 0
  log_alpha[!active, ] <- 0
  alpha <- exp(log_alpha)
  if (any(!is.finite(alpha[active, , drop = FALSE])) ||
      any(alpha[active, , drop = FALSE] <= 0)) return(list(l = -Inf))
  # Zero-weight observations must not create 0 * Inf in the likelihood.
  phi <- rowSums(alpha)
  if (any(!is.finite(phi))) return(list(l = -Inf))
  logy <- log(y)
  logy[!active, ] <- 0
  l0 <- wt * (lgamma(phi) - rowSums(lgamma(alpha)) + rowSums((alpha - 1) * logy))
  if (!order) return(list(l = sum(l0), l0 = l0))
  cols <- which(jets$degree <= order)
  powers <- jets$powers[cols, , drop = FALSE]
  m <- length(cols)
  # Scale exponentials by their row maxima, held constant in differentiation.
  z <- cbind(0, eta[, seq_len(q - 1L), drop = FALSE])
  z[!active, ] <- 0
  z <- exp(z - apply(z, 1L, max))
  ej <- lapply(seq_len(q), function(j) {
    a <- matrix(0, n, m); a[, 1L] <- z[, j]
    if (j > 1L) {
      ix <- which(powers[, j - 1L] == jets$degree[cols])
      a[, ix] <- outer(z[, j], 1 / jets$factorial[ix])
    }
    a
  })
  den <- Reduce(`+`, ej)
  log_den <- .dirichlet_compose(den, c(list(log(den[, 1L])),
    lapply(seq_len(order), function(r) (-1)^(r - 1L) * factorial(r - 1L) /
      den[, 1L]^r)), jets, order)
  linear <- which(jets$degree[cols] == 1L)
  log_phi <- matrix(0, n, m)
  log_phi[, 1L] <- log(phi)
  log_phi[, linear[q]] <- 1
  lg <- function(a, log_a) {
    # Move the pole into the log-shape jet. Differentiating lgamma(a)
    # directly can overflow the polygammas even when the chain rule is finite.
    shift <- a[, 1L] < 1
    a[, 1L] <- a[, 1L] + shift
    .dirichlet_compose(a, c(list(lgamma(a[, 1L])),
      lapply(seq_len(order), function(r) psigamma(a[, 1L], deriv = r - 1L))),
      jets, order) - shift * log_a
  }
  phi_jet <- .dirichlet_compose(log_phi, rep(list(phi), order + 1L), jets, order)
  ans <- lg(phi_jet, log_phi)
  log_base <- log_phi - log_den
  for (j in seq_len(q)) {
    log_a <- log_base
    log_a[, 1L] <- log_alpha[, j]
    if (j > 1L) log_a[, linear[j - 1L]] <- log_a[, linear[j - 1L]] + 1
    a <- .dirichlet_compose(log_a, rep(list(alpha[, j]), order + 1L), jets, order)
    ans <- ans - lg(a, log_a) + a * logy[, j]
  }
  ans <- ans * wt
  ans[!active, ] <- 0
  if (any(!is.finite(ans))) return(list(l = -Inf))
  out <- list(l = sum(l0), l0 = l0, l3 = 0, l4 = 0)
  for (r in seq_len(order)) {
    ix <- which(jets$degree[cols] == r)
    out[[paste0("l", r)]] <- sweep(ans[, ix, drop = FALSE], 2L, jets$factorial[ix], `*`)
  }
  out
}

.dirichlet_initial <- function(y, X, wt, offset, E) {
  n <- nrow(y); q <- ncol(y)
  if (is.null(wt)) wt <- rep(1, n)
  mu <- colSums(y * wt) / sum(wt)
  v <- colSums(sweep(y, 2L, mu)^2 * wt) / sum(wt)
  phi <- stats::median(mu * (1 - mu) / pmax(v, .Machine$double.eps) - 1)
  phi <- min(1e4, max(0.1, phi))
  par <- log(mu * phi)
  logy <- colSums(log(y) * wt) / sum(wt)
  objective <- function(b) {
    a <- exp(b)
    val <- -(lgamma(sum(a)) - sum(lgamma(a)) + sum((a - 1) * logy))
    if (is.finite(val)) val else .Machine$double.xmax / 100
  }
  gradient <- function(b) {
    a <- exp(b)
    -a * (digamma(sum(a)) - digamma(a) + logy)
  }
  fit <- stats::optim(par, objective, gradient, method = "L-BFGS-B",
                      lower = -20, upper = 20)
  if (fit$convergence == 0 && all(is.finite(fit$par))) par <- fit$par
  target <- c(par[-1L] - par[1L], log(sum(exp(par))))
  jj <- attr(X, "lpi")
  design <- matrix(0, n * q, ncol(X))
  rhs <- numeric(n * q)
  for (j in seq_len(q)) {
    rows <- (j - 1L) * n + seq_len(n)
    design[rows, jj[[j]]] <- X[, jj[[j]], drop = FALSE] * sqrt(wt)
    off <- if (length(offset) >= j && !is.null(offset[[j]])) offset[[j]] else 0
    rhs[rows] <- (target[j] - off) * sqrt(wt)
  }
  if (nrow(E)) {
    design <- rbind(design, E)
    rhs <- c(rhs, rep(0, nrow(E)))
  }
  start <- qr.coef(qr(design), rhs)
  start[!is.finite(start)] <- 0
  start
}
