#' Multinomial family for grouped category counts
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Use this family with [mgcv::gam()] to model how the mix of categories
#' changes from group to group. For example, if a survey records 6 sparrows,
#' 3 finches and 1 robin, enter `c(6, 3, 1)` as one row of the response matrix.
#' The model treats the total of 10 as given. Other surveys can have different
#' totals.
#'
#' @param K Number of categories minus one. For three count columns, use
#'   `K = 2`.
#' @return A `general.family` object to pass to the `family` argument of
#'   [mgcv::gam()].
#' @section Data and formulae:
#' Give the response as a numeric matrix, with one column per category and one
#' row per group. Counts must be non-negative whole numbers. A category can
#' have a count of zero in any row, but each row must have a positive total
#' and each category must occur in at least one row with a positive weight.
#' Missing values are handled by the `na.action` argument to `gam()`.
#'
#' Put the category you want to use as the reference in the first count column.
#' Give `gam()` a list of formulae for the other categories, in column order.
#' Put the count matrix on the left of the first formula. For example, in
#' `list(cbind(sparrow, finch, robin) ~ s(x), ~ z)`, `s(x)` models how the
#' probability of a finch relative to a sparrow changes with `x`. The second
#' formula models how the probability of a robin relative to a sparrow changes
#' with `z`. With two categories, you can also use a single formula such as
#' `cbind(sparrow, finch) ~ s(x)`.
#'
#' Use `method = "REML"` to let `gam()` choose how much to smooth the curves.
#' Each formula can include its own `offset()` term. See [mgcv::formula.gam()]
#' for how to share terms across formulae.
#'
#' @section Predictions:
#' `predict(fit, type = "response")` returns the fitted probabilities for all
#' categories in the original column order. To get expected counts, multiply
#' the probabilities for each row by the total you want to use for that row.
#' For example, probabilities of 0.6, 0.3 and 0.1 give expected counts of 12,
#' 6 and 2 for a group of 20.
#'
#' For response predictions, `se.fit = TRUE` also gives standard errors for
#' the fitted probabilities. These use the delta method and the full
#' covariance matrix of the coefficients.
#' `predict(fit, type = "link")` and `fitted(fit)` give the log probability
#' ratios relative to the reference category. mgcv may leave the prediction
#' columns unnamed. If you change `block.size`, also supply `newdata`.
#'
#' @section Checking the fit:
#' Use [gratia::appraise()] to see how well the model fits. When it simulates
#' counts for a row, it draws the category counts together so they add up to
#' the observed total. For randomised quantile residuals, use
#' `gratia::appraise(fit, type = "quantile")`.
#'
#' For an observed count `y`, the randomised probability integral transform
#' (PIT) draws uniformly between the fitted probabilities `Pr(Y < y)` and
#' `Pr(Y <= y)`. For any one category, the count follows a binomial distribution
#' given the row total. This gives its expected count, variance and cumulative
#' probabilities. The category counts within a row are dependent because they
#' share a total.
#'
#' `residuals(fit, type = "response")` gives the observed minus expected counts
#' for each category. Pearson residuals divide these differences by the
#' category's binomial standard deviation and multiply by the square root of
#' the row weight. By default, `residuals(fit)` gives one unsigned deviance
#' residual per row. It is the square root of the weighted deviance relative
#' to a saturated model, which fits the observed proportions in that row.
#' The default `appraise()` plots use signed binomial deviance residuals for
#' each category. Null deviance is based on a model with intercepts only,
#' using the same offsets and weights.
#'
#' @section Statistical model:
#' If `p[j]` is the probability of category `j`, the linear predictor for
#' category `j` is `log(p[j] / p[1])`. The reference category has a predictor
#' fixed at zero. Exponentiate all the predictors, then divide each result
#' by the sum of those results to get a category probability. This is the
#' softmax used in the
#' [Stan multinomial-logit parameterisation](https://mc-stan.org/docs/functions-reference/multivariate_discrete_distributions.html#multinomial-distribution-logit-parameterization).
#' The internal links are identity links because the likelihood uses the
#' predictors directly.
#'
#' `logLik()` includes the multinomial coefficient, `N! / prod(y[j]!)`, where
#' `N` is the row total and `y[j]` is the count in category `j`. Each weight
#' supplied to `gam()` multiplies its row's full log likelihood.
#' A row with weight zero contributes nothing to the fit. Weights leave the
#' observed totals intact.
#'
#' @section Choosing how much to smooth:
#' As alternatives to REML, you can use neighbourhood cross-validation
#' (`method = "NCV"`) or its quadratic approximation (`method = "QNCV"`).
#' Both leave out whole rows.
#'
#' REML uses the Newton optimiser by default and also supports BFGS
#' (`optimizer = c("outer", "bfgs")`) and extended Fellner-Schall
#' (`optimizer = "efs"`). With extended Fellner-Schall, either estimate all
#' smoothing parameters separately or fix all of them. NCV and QNCV use BFGS.
#' For NCV or QNCV with no smoothness penalties on mgcv 1.9-3 or 1.9-4, use
#' `nei = list(jackknife = FALSE)` or set `jackknife = FALSE` in your own `nei`.
#'
#' If you provide your own neighbourhoods with `nei`, first leave out rows
#' with missing counts, explanatory variables, offsets or weights and apply
#' any subset selection. Then number the rows for `nei` using the remaining
#' data. If mgcv leaves out rows after you supply `nei`, it can leave the row
#' indices inconsistent, including in REML fits that supply `nei`. For the
#' default leave-one-out NCV or QNCV, `gam()` uses the remaining rows directly.
#' See `vignette("family-compatibility", package = "inlaws")` for details.
#' @seealso [dirmult()], [mgcv::multinom()], [family_diagnostics]
#' @template list-offsets
#' @template ncv-jackknife
#' @export
#' @examples
#' set.seed(21)
#' n <- 150L
#' dat <- data.frame(x = runif(n), z = runif(n))
#' eta <- cbind(0, sin(2 * pi * dat$x), dat$z)
#' totals <- sample(8:20, n, replace = TRUE)
#' counts <- t(vapply(seq_len(n), function(i) {
#'   drop(rmultinom(1, totals[i], exp(eta[i, ])))
#' }, integer(3)))
#' dat[c("sparrow", "finch", "robin")] <- as.data.frame(counts)
#'
#' fit <- mgcv::gam(
#'   list(cbind(sparrow, finch, robin) ~ s(x, k = 6), ~ z),
#'   family = multinomial(K = 2), data = dat, method = "REML"
#' )
#' probabilities <- predict(fit, type = "response")
#' expected_counts <- totals * probabilities
#' head(expected_counts)
multinomial <- function(K = 1) {
  if (length(K) != 1L || !is.numeric(K) || !is.finite(K) || K < 1 || K != floor(K))
    stop("K must be a positive integer", call. = FALSE)

  preinitialize <- function(G) {
    y <- G$y
    if (!is.matrix(y) || !is.numeric(y) || ncol(y) != K + 1L)
      stop("multinomial requires a numeric count matrix with K + 1 columns", call. = FALSE)
    if (any(!is.finite(y) | y < 0 | y != floor(y)))
      stop("multinomial counts must be finite non-negative integers", call. = FALSE)
    totals <- rowSums(y)
    if (any(!is.finite(totals) | totals <= 0))
      stop("multinomial row totals must be finite and positive", call. = FALSE)
    wt <- G$w
    if (any(!is.finite(wt) | wt < 0) || !any(wt > 0))
      stop("multinomial weights must be finite, non-negative and not all zero", call. = FALSE)
    if (any(colSums(y[wt > 0, , drop = FALSE]) == 0))
      stop("multinomial categories must occur in positive-weight observations", call. = FALSE)

    X <- G$X
    off <- G$offset
    if (K == 1L && is.null(attr(X, "lpi"))) {
      attr(X, "lpi") <- list(seq_len(ncol(X)))
      off <- list(off)
    }
    if (length(attr(X, "lpi")) != K)
      stop("multinomial requires one formula per non-reference category", call. = FALSE)

    optimizer <- get0("optimizer", envir = parent.frame(), inherits = FALSE)
    if (length(optimizer) && optimizer[1L] == "efs" && length(G$sp) &&
        ((!is.null(G$L) && !isTRUE(all.equal(unname(G$L), diag(length(G$sp)),
                                            check.attributes = FALSE))) || any(G$lsp0 != 0)))
      stop("multinomial EFS requires all smoothing parameters free and unlinked, or all fixed; use an outer optimizer", call. = FALSE)
    family <- G$family
    family$training.offset <- off
    family$category.names <- colnames(y)
    if (is.null(family$category.names)) family$category.names <- paste0("p", seq_len(K + 1L))
    list(X = X, offset = off, family = family)
  }

  initialize <- expression({
    nobs <- nrow(y)
    n <- rep(1, nobs)
    if (exists("penalized", inherits = FALSE) && !penalized &&
        identical(scoreType, "NCV") && nei$jackknife > 2 &&
        utils::packageVersion("mgcv") < "1.9.5")
      stop("multinomial NCV/QNCV jackknife covariance for an unpenalized model requires mgcv 1.9-5 or nei with jackknife = FALSE", call. = FALSE)
    # mgcv 1.9-3 does not pass offsets to gam.fit5() when using EFS.
    if (is.null(offset)) offset <- family$training.offset
    if (is.null(start)) start <- family$initial(y, x, weights, offset, E)
  })

  postproc <- expression({
    object$deviance <- sum(object$family$deviance.rows(
      object$y, object$linear.predictors, object$prior.weights))
    object$null.deviance <- object$family$null.deviance(
      object$y, object$prior.weights, G$offset)
    object$family$training.offset <- NULL
  })

  identity_link <- stats::make.link("identity")
  family <- structure(c(list(
    family = "multinomial", nlp = K, linfo = rep(list(identity_link), K),
    ll = .multinomial_ll, tri = .dirmult_tri(K), available.derivs = 2L,
    ncv = .inlaws_gamlss_ncv, preinitialize = preinitialize,
    initialize = initialize, initial = .multinomial_initial, postproc = postproc,
    predict = .multinomial_predict, residuals = .multinomial_residuals,
    deviance.rows = .multinomial_deviance, null.deviance = .multinomial_null,
    gratia_diagnostics = .multinomial_diagnostics,
    d2link = 1, d3link = 1, d4link = 1, ls = 1, discrete.ok = FALSE
  ), identity_link), class = c("general.family", "extended.family", "family"))
  .inlaws_general_family(family)
}

.multinomial_ll <- function(y, X, coef, wt, family, offset = NULL, deriv = 0,
                            d1b = 0, d2b = 0, Hp = NULL, rank = 0, fh = NULL,
                            D = NULL, eta = NULL, ncv = FALSE, sandwich = FALSE) {
  supplied <- !is.null(eta)
  if (!supplied) eta <- .dirichlet_eta(X, coef, offset)
  if (is.null(wt)) wt <- rep(1, nrow(y))
  order <- c(0L, 2L, 3L, 3L, 4L)[deriv + 1L]
  z <- .multinomial_deriv(y, eta, wt, order)
  l0 <- numeric(length(wt))
  active <- wt > 0
  l0[active] <- wt[active] * z$l0[active]
  out <- list(l = z$l, l0 = l0)
  if (!is.finite(z$l) || !deriv) return(out)

  if (!supplied) {
    tri <- family$tri
    out <- c(out, .inlaws_gamlss_gh(X, attr(X, "lpi"), z$l1, z$l2, tri$i2,
      l3 = z$l3, i3 = tri$i3, l4 = z$l4, i4 = tri$i4, d1b = d1b, d2b = d2b,
      deriv = deriv - 1L, fh = fh, D = D, sandwich = sandwich))
  }
  if (ncv) out[c("l1", "l2", "l3")] <- z[c("l1", "l2", "l3")]
  out
}

.multinomial_initial <- function(y, X, wt, off, E) {
  jj <- attr(X, "lpi")
  log_counts <- log(y + 0.5)
  target <- log_counts[, -1L, drop = FALSE] - log_counts[, 1L]
  if (is.null(wt)) wt <- rep(1, nrow(y))
  H <- if (is.null(E)) matrix(0, ncol(X), ncol(X)) else crossprod(E)
  rhs <- numeric(ncol(X))
  for (j in seq_along(jj)) {
    ix <- jj[[j]]
    part <- X[, ix, drop = FALSE]
    response <- target[, j]
    if (length(off) >= j && !is.null(off[[j]])) response <- response - off[[j]]
    H[ix, ix] <- H[ix, ix] + crossprod(part, wt * part)
    rhs[ix] <- rhs[ix] + drop(crossprod(part, wt * response))
  }
  eig <- eigen(H, symmetric = TRUE)
  keep <- eig$values > max(eig$values) * .Machine$double.eps^0.75
  basis <- eig$vectors[, keep, drop = FALSE]
  drop(basis %*% (crossprod(basis, rhs) / eig$values[keep]))
}

.multinomial_predict <- function(family, se = FALSE, eta = NULL, y = NULL,
                                 X = NULL, beta = NULL, off = NULL, Vb = NULL) {
  if (is.null(eta)) {
    if (is.null(attr(X, "lpi"))) attr(X, "lpi") <- list(seq_len(ncol(X)))
    if (!is.list(off)) off <- list(off)
    eta <- .dirichlet_eta(X, beta, off)
  } else se <- FALSE

  pr <- .multinomial_prob(eta)
  p <- pr$p
  colnames(p) <- family$category.names
  if (!se) return(list(fit = p))

  jj <- attr(X, "lpi")
  se.fit <- p
  for (k in seq_len(ncol(p))) {
    gradient <- matrix(0, nrow(X), ncol(X))
    for (j in seq_along(jj)) {
      ix <- jj[[j]]
      d <- p[, k] * if (k == j + 1L) -expm1(pr$logp[, k]) else -p[, j + 1L]
      gradient[, ix] <- gradient[, ix, drop = FALSE] + X[, ix, drop = FALSE] * d
    }
    se.fit[, k] <- sqrt(pmax(0, rowSums((gradient %*% Vb) * gradient)))
  }
  list(fit = p, se.fit = se.fit)
}

.multinomial_residuals <- function(object, type = c("deviance", "pearson", "response")) {
  type <- match.arg(type)
  y <- object$y
  # Identity links. The NCV jackknife updates only fitted.values.
  eta <- object$fitted.values
  wt <- object$prior.weights
  if (type == "deviance") return(sqrt(.multinomial_deviance(y, eta, wt)))
  .multinomial_margin_residuals(y, .multinomial_prob(eta), rowSums(y), wt, type)
}

.multinomial_deviance <- function(y, eta, wt) {
  active <- wt > 0
  counts <- y[active, , drop = FALSE]
  logp <- .multinomial_prob(eta[active, , drop = FALSE])$logp
  contribution <- counts * (log(counts / rowSums(counts)) - logp)
  contribution[counts == 0] <- 0
  dev <- numeric(length(wt))
  dev[active] <- 2 * wt[active] * pmax(0, rowSums(contribution))
  dev
}

.multinomial_null <- function(y, wt, offset) {
  pooled <- colSums(y * wt)
  intercept <- log(pooled[-1L]) - log(pooled[1L])
  X <- matrix(0, nrow(y), 0L)
  attr(X, "lpi") <- rep(list(integer()), ncol(y) - 1L)
  off <- .dirichlet_eta(X, numeric(), offset)
  if (any(off[wt > 0, , drop = FALSE] != 0)) {
    objective <- function(b) sum(.multinomial_deviance(y, sweep(off, 2L, b, "+"), wt))
    gradient <- function(b) -2 * colSums(.multinomial_deriv(y, sweep(off, 2L, b, "+"),
      wt, order = 1L)$l1)
    fit <- stats::optim(intercept, objective, gradient, method = "BFGS",
                        control = list(maxit = 200, reltol = 1e-10))
    if (fit$convergence != 0) {
      warning("multinomial intercept-only model did not converge", call. = FALSE)
      return(NA_real_)
    }
    return(fit$value)
  }
  sum(.multinomial_deviance(y, sweep(off, 2L, intercept, "+"), wt))
}
