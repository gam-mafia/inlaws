#' Adjacent-category logit family for ordered responses
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Model ordered grades using the odds of each category relative to the one
#' immediately below it. Use [mgcv::gam()] with a location predictor and, for
#' more than two categories, separate predictors for threshold contrasts.
#'
#' @param R Integer number of ordered categories, at least two.
#' @param link Adjacent-category link. Use `"logit"`.
#' @param formula Two-sided formula for the response and location predictor.
#' @param family A family returned by `adjacent_category()`.
#' @param thresholds One-sided formula to use for each of the `R - 2`
#'   free thresholds, or a list of `R - 2` one-sided formulas in order.
#'   The default estimates a constant for each free threshold.
#' @return `adjacent_category()` returns a `general.family` for `gam()`.
#'   `adjacent_category_formula()` returns its formula list, or a single
#'   formula for two categories.
#'
#' @section Category labels and formulas:
#' Encode the response as integers from 1 (lowest) to `R` (highest). For an
#' ordered factor, check the order of the levels and use `as.integer()`.
#' Give `gam()` a list of `R - 1` formulas. The first formula has the
#' response on the left and describes location. The first threshold is
#' fixed at zero, so it needs no formula. The remaining one-sided formulas
#' describe thresholds 2 through `R - 1`, in that order. For a
#' common location effect across all adjacent comparisons, use `~ 1` for
#' each free threshold. For a covariate effect specific to a comparison,
#' include the covariate in that threshold's formula. For `R = 2`, use an
#' ordinary two-sided formula. Each formula needs at least one coefficient.
#'
#' Missing observations follow `gam()`'s `na.action`. Use `offset()` in
#' the corresponding formula to include an offset in predictions as well as
#' in the fit. Combine multiple offsets in a formula inside one `offset()`
#' term. The `gam(offset = ...)` argument applies to location during
#' fitting only. Prior weights multiply each row's log likelihood. They must
#' be finite, nonnegative, and include at least one positive weight.
#'
#' @section Likelihood and identification:
#' Write \eqn{p_j = P(Y=j)} and let \eqn{\eta} be the location predictor.
#' For \eqn{j = 1, \ldots, R-1}, the model is
#' \deqn{\log(p_{j+1}/p_j) = \eta - \tau_j.}
#' Category 1 has log score zero. Each successive category's log score adds
#' the corresponding log odds to the preceding score. Normalizing the
#' exponentiated scores gives all `R` probabilities. With fixed thresholds,
#' increasing location shifts probability toward higher grades. A threshold
#' effect enters its comparison with a minus sign.
#'
#' Fixing \eqn{\tau_1 = 0} allows the location formula to keep its intercept
#' and gives \eqn{\eta = \log(p_2/p_1)}, the log odds of category 2 versus
#' category 1. With two categories this gives ordinary logistic regression.
#' [mgcv::ocat()], [cumulative_link()], [continuation_ratio()] and
#' [stopping_ratio()] fix their first threshold at -1.
#'
#' The free thresholds are unconstrained real-valued contrasts and need
#' not be ordered. Smooth terms use mgcv's usual identifiability constraints.
#' Location terms are shared across all comparisons. Terms in any free
#' threshold describe departures from the first comparison.
#' A category absent among positive-weight observations can give a boundary
#' estimate when all intercepts are free.
#'
#' With unit discrimination the likelihood agrees with `brms::acat(link =
#' "logit")`. In brms an intercept is assigned to each threshold and omitted
#' from location. To convert, subtract the first brms threshold from its
#' location and from each threshold. This preserves all adjacent odds and
#' fits the common location and threshold contrasts using standard GAM
#' formulas. Discrimination is fixed at one. With freely estimated thresholds
#' and effects, a free constant discrimination would be confounded with
#' their common scale. This family has no discrimination predictor.
#'
#' @section Predictions and diagnostics:
#' `predict(fit, type = "response")` gives one probability column per
#' category in order. `se.fit = TRUE` uses the delta method with the full
#' coefficient covariance. `fitted(fit)` and `predict(fit, type = "link")`
#' give the location and free thresholds on their predictor scales. With two
#' categories they give the location alone as a vector.
#'
#' The family's `cdf`, `qf` and `rd` functions take those predictors as
#' `mu`. Use a matrix with one row per observation and `R - 1` columns, or a
#' vector of locations for two categories. The CDF includes the category at
#' its argument and the quantile returns the first category to reach the
#' requested probability. Weights do not change the response distribution.
#' Response residuals are observed minus expected grade. Pearson residuals
#' standardize this difference and multiply by the square root of the prior
#' weight. Deviance residuals are signed square roots of minus twice the
#' weighted log probability of the observed grade. The null deviance uses
#' constant category odds with the fitting offsets retained.
#'
#' Native [response diagnostics][family_diagnostics] use the entire grade
#' distribution and supply CDF left limits. In gratia, use
#' `gratia::appraise(fit, type = "quantile")` for randomized quantile
#' residuals or `gratia::appraise(fit, method = "simulate")` for a simulated
#' reference.
#'
#' @section Smoothing and scope:
#' `gam()` supports REML, NCV and QNCV. NCV and QNCV use BFGS.
#' On mgcv 1.9-3 and 1.9-4, NCV and QNCV fits without penalized terms need an
#' explicit `nei` with `jackknife = FALSE` because mgcv's jackknife covariance
#' calculation fails for these models.
#' `bam()` and `gamm()` are unavailable. Analytic likelihood derivatives are
#' provided through fourth order. The number of distinct fourth derivatives
#' per observation grows as `choose(R + 2, 4)`, so use modest category counts.
#' @template ncv-neighbourhoods
#' @references Paul-Christian Bürkner, [Parameterization of Response
#'   Distributions in brms](https://paulbuerkner.com/brms/articles/brms_families.html#ordinal-and-categorical-models).
#' @seealso [cumulative_link()], [family_diagnostics]
#' @export
#' @examples
#' set.seed(23)
#' dat <- data.frame(x = runif(300))
#' fam <- adjacent_category(R = 4)
#' dat$grade <- fam$rd(cbind(sin(2 * pi * dat$x), 0.8, -0.3))
#' fit <- mgcv::gam(adjacent_category_formula(grade ~ s(x, k = 7), fam),
#'                  family = fam, data = dat, method = "REML")
#' head(predict(fit, type = "response"))
adjacent_category <- function(R, link = "logit") {
  if (missing(R) || length(R) != 1L || !is.numeric(R) || !is.finite(R) ||
      R < 2 || R > .Machine$integer.max || R != floor(R))
    stop("R must be an integer of at least two", call. = FALSE)
  if (!identical(link, "logit"))
    stop('adjacent_category requires the "logit" link', call. = FALSE)
  R <- as.integer(R)
  design <- .acat_design(R)
  q <- R - 1L
  identity <- stats::make.link("identity")
  family <- structure(c(list(
    family = "adjacent_category", link = link, categories = R,
    nlp = q, linfo = rep(list(identity), q), linkinv = identity$linkinv,
    tri = mgcv::trind.generator(q), category.design = design,
    ll = .acat_ll, ncv = .inlaws_gamlss_ncv,
    presetup = expression({
      n_formula <- if (is.list(formula)) gp$nlp else 1L
      if (n_formula != family$nlp)
        stop("adjacent_category requires R - 1 formulas", call. = FALSE)
      for (j in seq_len(n_formula)) {
        terms_j <- if (is.list(formula)) pterms[[j]] else pterms
        spec_j <- if (is.list(formula)) gp[[j]] else gp
        intercept <- attr(terms_j, "intercept") == 1L && !isTRUE(drop.intercept[j])
        if (!intercept && !length(attr(terms_j, "term.labels")) && !length(spec_j$smooth.spec))
          stop("each adjacent_category formula needs at least one coefficient", call. = FALSE)
      }
    }),
    preinitialize = .acat_preinitialize, initial = .acat_initial,
    initialize = expression({
      n <- rep.int(1, nobs)
      if (is.null(start)) start <- family$initial(y, x, weights, offset, E, family)
    }),
    null_deviance = .acat_null_deviance,
    postproc = expression({
      if (object$family$nlp == 1L) {
        object$fitted.values <- drop(object$fitted.values)
        object$linear.predictors <- drop(object$linear.predictors)
      } else {
        thresholds <- seq.int(2L, object$family$nlp)
        colnames(object$fitted.values) <- c("location", paste0("threshold", thresholds))
      }
      object$deviance <- -2 * object$l
      object$null.deviance <- object$family$null_deviance(object, G$offset)
    }),
    sandwich = function(y, X, coef, wt, family, offset = NULL)
      family$ll(y, X, coef, wt, family, offset, deriv = 1L, sandwich = TRUE)$lbb,
    d2link = 1, d3link = 1, d4link = 1, ls = 1, scale = 1,
    no.r.sq = TRUE, available.derivs = 2L, discrete.ok = FALSE
  ), .acat_response_functions(design)),
    class = c("general.family", "extended.family", "family"))
  .inlaws_ncv_family(family)
}

#' @rdname adjacent_category
#' @export
adjacent_category_formula <- function(formula, family, thresholds = ~ 1) {
  if (!inherits(formula, "formula") || length(formula) != 3L)
    stop("formula must be a two-sided formula with the ordinal response", call. = FALSE)
  if (!inherits(family, "general.family") || !identical(family$family, "adjacent_category"))
    stop("family must be an adjacent_category family", call. = FALSE)
  n <- family$nlp - 1L
  one_sided <- function(x) inherits(x, "formula") && length(x) == 2L
  if (one_sided(thresholds)) thresholds <- rep(list(thresholds), n)
  if (!is.list(thresholds) || length(thresholds) != n ||
      !all(vapply(thresholds, one_sided, logical(1))))
    stop("thresholds must be a one-sided formula or a list of R - 2 such formulas", call. = FALSE)
  if (n == 0L) formula else c(list(formula), thresholds)
}

.acat_lpi <- function(X) {
  jj <- attr(X, "lpi")
  if (is.null(jj)) list(seq_len(ncol(X))) else jj
}

.acat_offset_list <- function(offset) {
  if (is.null(offset) || is.list(offset)) offset else list(offset)
}

.acat_offsets <- function(offset, n, q) {
  offset <- .acat_offset_list(offset)
  off <- matrix(0, n, q)
  for (j in seq_len(q)) {
    if (j <= length(offset) && !is.null(offset[[j]])) off[, j] <- offset[[j]]
  }
  off
}

.acat_eta <- function(X, beta, offset) {
  jj <- .acat_lpi(X)
  eta <- .acat_offsets(offset, nrow(X), length(jj))
  for (j in seq_along(jj)) {
    index <- jj[[j]]
    eta[, j] <- eta[, j] + drop(X[, index, drop = FALSE] %*% beta[index])
  }
  eta
}

.acat_preinitialize <- function(G) {
  y <- G$y
  R <- G$family$categories
  if (!is.numeric(y) || !is.null(dim(y)) || any(!is.finite(y)) ||
      any(y < 1 | y > R | y != floor(y)))
    stop("response must be integer category labels from 1 to R", call. = FALSE)
  if (any(!is.finite(G$w)) || any(G$w < 0) || !any(G$w > 0))
    stop("prior weights must be finite, nonnegative, and include a positive weight", call. = FALSE)

  X <- G$X
  jj <- .acat_lpi(X)
  if (length(jj) != R - 1L) stop("adjacent_category requires R - 1 formulas", call. = FALSE)
  # The general-family deletion fitter also needs predictor blocks for a
  # binary model specified by a single formula.
  attr(X, "lpi") <- jj
  offset <- .acat_offset_list(G$offset)
  # With a formula list, mgcv uses formula offsets when setting up each block.
  # A separate offset supplied to gam() belongs to the first predictor.
  if (is.list(G$formula) && "(offset)" %in% names(G$mf)) {
    first <- offset[[1L]]
    offset[[1L]] <- G$mf[["(offset)"]] + if (is.null(first)) 0 else first
  }
  if (any(!is.finite(unlist(offset, use.names = FALSE))))
    stop("offsets must be finite", call. = FALSE)
  list(X = X, offset = offset, offxset = offset)
}

.acat_ll <- function(y, X, coef, wt, family, offset = NULL, deriv = 0,
                     d1b = 0, d2b = 0, Hp = NULL, rank = 0, fh = NULL,
                     D = NULL, eta = NULL, ncv = FALSE, sandwich = FALSE) {
  supplied <- !is.null(eta)
  if (!supplied) eta <- .acat_eta(X, coef, offset)
  if (is.null(dim(eta))) eta <- matrix(eta, ncol = family$nlp)
  wt <- rep_len(if (is.null(wt)) 1 else wt, length(y))
  order <- if (deriv == 0) 0L else if (deriv == 1) 2L else if (deriv < 4) 3L else 4L
  tri <- family$tri
  z <- .acat_derivatives(y, eta, wt, family$category.design, tri, order)
  out <- z[c("l", "l0")]
  if (deriv && !supplied) {
    out <- c(out, .inlaws_gamlss_gh(X, .acat_lpi(X), z$l1, z$l2, tri$i2,
      l3 = z$l3, i3 = tri$i3, l4 = z$l4, i4 = tri$i4, d1b = d1b, d2b = d2b,
      deriv = deriv - 1L, fh = fh, D = D, sandwich = sandwich))
  }
  if (deriv && ncv) out <- c(out, z[paste0("l", seq_len(order))])
  out
}

.acat_counts <- function(y, wt, R) {
  counts <- numeric(R)
  observed <- sort(unique(y))
  counts[observed] <- drop(rowsum(wt, y))
  counts
}

.acat_initial <- function(y, X, wt, offset, E, family) {
  jj <- .acat_lpi(X)
  if (is.null(wt)) wt <- rep.int(1, length(y))
  log_ratios <- diff(log(.acat_counts(y, wt, family$categories) + 0.5))
  target <- c(log_ratios[1L], log_ratios[1L] - log_ratios[-1L])
  keep <- wt > 0
  w <- sqrt(wt[keep])
  n <- length(w)
  off <- .acat_offsets(offset, nrow(X), length(jj))[keep, , drop = FALSE]
  design <- matrix(0, n * length(jj), ncol(X))
  for (j in seq_along(jj)) {
    rows <- (j - 1L) * n + seq_len(n)
    design[rows, jj[[j]]] <- X[keep, jj[[j]], drop = FALSE] * w
  }
  rhs <- sweep(-off, 2L, target, `+`) * w
  start <- qr.coef(qr(rbind(design, E)), c(rhs, numeric(nrow(E))))
  start[is.na(start)] <- 0
  start
}

.acat_null_deviance <- function(object, offset) {
  family <- object$family
  keep <- object$prior.weights > 0
  y <- object$y[keep]
  wt <- object$prior.weights[keep]
  counts <- .acat_counts(y, wt, family$categories)
  present <- which(counts > 0)
  if (length(present) == 1L) return(0)
  off <- .acat_offsets(offset, length(keep), family$nlp)[keep, , drop = FALSE]
  if (all(off == 0)) return(-2 * sum(counts[present] * log(counts[present] / sum(wt))))

  # Fit a constant score for each observed category, with one reference.
  # An unobserved category has zero probability at the null-model supremum.
  scores <- off %*% t(family$category.design[present, , drop = FALSE])
  index <- cbind(seq_along(y), match(y, present))
  baseline <- log(counts[present]) - colSums(scores * (wt / sum(wt)))
  evaluate <- function(par) {
    z <- sweep(scores, 2L, c(0, par), `+`)
    z <- z - z[cbind(seq_along(y), max.col(z, ties.method = "first"))]
    lp <- z - log(rowSums(exp(z)))
    list(value = -sum(lp[index] * wt),
         gradient = (colSums(exp(lp) * wt) - counts[present])[-1L])
  }
  fitted <- stats::optim((baseline - baseline[1L])[-1L], function(p) evaluate(p)$value,
    function(p) evaluate(p)$gradient, method = "BFGS", control = list(reltol = 1e-10))
  2 * fitted$value
}
