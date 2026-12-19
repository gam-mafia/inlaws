#' Sequential ratio families for ordered categorical responses
#'
#' Fit an additive location predictor to the chance of advancing through
#' successive ordinal categories or stopping at each category reached.
#'
#' @param R Integer number of ordered categories, at least two.
#' @param link One of the stage links `"logit"`, `"probit"`, `"cloglog"`, `"loglog"`,
#'   or `"cauchit"`.
#' @param discrimination Logical. If `FALSE` (the default), discrimination
#'   is fixed at one. If `TRUE`, supply a final formula for log discrimination.
#' @details
#' The response is coded as integers from 1 to `R`. Convert ordered factors
#' explicitly with `as.integer()`. Every category must occur among observations
#' with positive prior weight. At stage `j`, for `j = 1, ..., R - 1`, an
#' observation can advance only if it has reached category `j`.
#'
#' Let `F` be the inverse stage link, `eta` the location predictor, `tau[j]`
#' the stage threshold, and `d` the positive discrimination. The continuation
#' ratio specifies `P(Y > j | Y >= j) = F(d * (eta - tau[j]))`. The stopping
#' ratio specifies `P(Y = j | Y >= j) = F(d * (tau[j] - eta))`. The probability
#' of category `j` is the product of the chances of advancing at all earlier
#' stages, multiplied by the chance of stopping at `j` if `j < R`. Increasing
#' location shifts probability towards higher categories in both models. The
#' models agree for symmetric inverse links such as logit and probit. With
#' complementary log-log they are distinct.
#'
#' Supply a list of formulas to [mgcv::gam()]. The first is the location
#' formula with an intercept. Follow it with one `~ 1` formula for each of
#' `tau[2], ..., tau[R - 1]`, in order. These stage thresholds are unrestricted
#' real numbers. The first threshold is fixed at -1, matching the identifying
#' convention in [cumulative_link()]. To convert to the brms convention,
#' subtract the location intercept from all thresholds and from the location
#' predictor. For a binary response with fixed discrimination, a single
#' ordinary formula also works.
#'
#' With `discrimination = TRUE`, append a formula such as `~ 0 + z` for log
#' discrimination. Its design must exclude a constant to fix the otherwise
#' unidentified common scale. Multiplying every location-to-threshold
#' difference by a common factor and dividing discrimination by the same
#' factor leaves the probabilities unchanged. Discrimination is one where
#' its predictor equals zero. Include known offsets with `offset()` in the
#' location or log-discrimination formula. Prior weights multiply the
#' observation log likelihood and leave the conditional response distribution
#' unchanged.
#'
#' `gam()` supports REML, NCV and QNCV. Cauchit and varying-discrimination
#' likelihoods can be nonconcave. The family is intended for a modest number
#' of categories because derivative storage grows with the number of stages.
#'
#' `predict(fit, type = "response")` returns a matrix of `R` category
#' probabilities. With `se.fit = TRUE` it returns delta-method standard
#' errors. The fitted values and link predictions hold the identity-scale
#' predictors, including log discrimination if fitted. Use these predictors
#' as `mu` in the family's `probabilities(mu, log.p = FALSE)`,
#' `cdf(q, mu, wt = 1, scale = 1, lower.tail = TRUE, log.p = FALSE)`,
#' `qf(p, mu, wt = 1, scale = 1, lower.tail = TRUE, log.p = FALSE)`, and
#' `rd(mu, wt = 1, scale = 1)` callbacks. The CDF uses the floor of noninteger
#' `q`, the quantile is the smallest category with CDF at least `p`, and
#' simulation draws one category per predictor row. The family provides
#' native gratia diagnostics, including the CDF left limits used for
#' randomized quantile and PIT residuals.
#'
#' @return A `general.family` object for [mgcv::gam()].
#' @seealso [cumulative_link()],
#'   [brms ordinal parameterizations](https://paulbuerkner.com/brms/articles/brms_families.html#ordinal-and-categorical-models)
#' @template likelihood-scale
#' @template list-offsets
#' @template ncv-neighbourhoods
#' @template ncv-jackknife
#' @export
#' @examples
#' set.seed(16)
#' x <- runif(250, -2, 2)
#' family <- continuation_ratio(3)
#' y <- family$rd(cbind(sin(2 * x), 0.5))
#' fit <- mgcv::gam(list(y ~ s(x, k = 8), ~ 1), family = family, method = "REML")
#' head(predict(fit, type = "response"))
#' head(fit$family$cdf(2, fitted(fit)))
continuation_ratio <- function(R,
                               link = c("logit", "probit", "cloglog", "loglog", "cauchit"),
                               discrimination = FALSE) {
  .ordinal_ratio(R, match.arg(link), discrimination, "continuation")
}

#' @rdname continuation_ratio
#' @export
stopping_ratio <- function(R,
                           link = c("logit", "probit", "cloglog", "loglog", "cauchit"),
                           discrimination = FALSE) {
  .ordinal_ratio(R, match.arg(link), discrimination, "stopping")
}

.ordinal_ratio <- function(R, link, discrimination, ratio) {
  if (length(R) != 1L || !is.numeric(R) || !is.finite(R) ||
      R < 2 || R > .Machine$integer.max || R != floor(R))
    stop("R must be an integer of at least two", call. = FALSE)
  if (!is.logical(discrimination) || length(discrimination) != 1L || is.na(discrimination))
    stop("discrimination must be TRUE or FALSE", call. = FALSE)
  R <- as.integer(R)
  nlp <- R - 1L + discrimination
  identity <- stats::make.link("identity")
  family <- structure(list(
    family = paste0(ratio, "_ratio (", link, ")"),
    R = R, ordinal.link = link, ratio = ratio, discrimination = discrimination,
    nlp = nlp, link = rep("identity", nlp),
    linkinv = identity$linkinv, linkfun = identity$linkfun, mu.eta = identity$mu.eta,
    linfo = rep(list(identity), nlp), tri = .dirmult_tri(nlp),
    ll = .ordinal_ratio_ll, ncv = .ordinal_ratio_ncv,
    preinitialize = .ordinal_ratio_preinitialize, initial = .ordinal_ratio_initial,
    null.deviance = .ordinal_ratio_null,
    initialize = expression({
      n <- rep.int(1, length(y))
      if (is.null(offset)) offset <- family$training.offset
      if (is.null(start)) start <- family$initial(y, x, weights, offset, family)
      if (exists("scoreType", inherits = FALSE) && identical(scoreType, "NCV") &&
          !is.null(nei) && nei$jackknife > 2 && !length(Sl) &&
          utils::packageVersion("mgcv") < "1.9.5")
        stop("unpenalized ordinal ratio NCV/QNCV on mgcv 1.9-3 and 1.9-4 requires nei with jackknife = FALSE", call. = FALSE)
    }),
    postproc = expression({
      object$deviance <- -2 * object$l
      object$null.deviance <- object$family$null.deviance(
        object$y, object$prior.weights, object$family$training.offset, object$family)
      object$family$training.offset <- NULL
      attr(object, "gratia.default_residual_type") <- "quantile"
    }),
    available.derivs = 2L, d2link = 1, d3link = 1, d4link = 1, ls = 1,
    scale = 1, discrete.ok = FALSE, no.r.sq = TRUE),
    class = c("general.family", "extended.family", "family"))
  .inlaws_general_family(.ordinal_ratio_diagnostics(family))
}

.ordinal_ratio_design <- function(X) {
  if (is.null(attr(X, "lpi"))) attr(X, "lpi") <- list(seq_len(ncol(X)))
  X
}

.ordinal_ratio_offsets <- function(offset) {
  if (is.list(offset) || is.null(offset)) offset else list(offset)
}

.ordinal_ratio_eta <- function(X, beta, offset) {
  .dirichlet_eta(.ordinal_ratio_design(X), beta, .ordinal_ratio_offsets(offset))
}

.ordinal_ratio_weight <- function(wt, n) {
  rep_len(if (is.null(wt)) 1 else wt, n)
}

.ordinal_ratio_preinitialize <- function(G) {
  family <- G$family
  y <- G$y
  wt <- G$w
  R <- family$R
  if (!is.numeric(y) || !is.null(dim(y)) || any(!is.finite(y)) ||
      any(y != floor(y) | y < 1 | y > R))
    stop("response must be integer category labels from 1 to R", call. = FALSE)
  if (length(wt) != length(y) || any(!is.finite(wt) | wt < 0) || !any(wt > 0))
    stop("prior weights must be finite, non-negative and not all zero", call. = FALSE)
  if (length(unique(y[wt > 0])) != R)
    stop("every ordinal category must occur with positive prior weight", call. = FALSE)
  jj <- attr(.ordinal_ratio_design(G$X), "lpi")
  terms <- if (inherits(G$pterms, "terms")) list(G$pterms) else G$pterms
  if (length(jj) != family$nlp || length(terms) != family$nlp ||
      anyDuplicated(unlist(jj, use.names = FALSE)))
    stop("supply separate formulas for location, stage thresholds and any log discrimination", call. = FALSE)
  if (attr(terms[[1L]], "intercept") != 1L ||
      !length(jj[[1L]]) || any(G$X[, jj[[1L]][1L]] != 1))
    stop("the location formula must have an intercept", call. = FALSE)
  for (j in seq_len(R - 1L)[-1L]) {
    if (length(jj[[j]]) != 1L || attr(terms[[j]], "intercept") != 1L ||
        length(attr(terms[[j]], "term.labels")) || length(attr(terms[[j]], "offset")) ||
        any(G$X[, jj[[j]]] != 1))
      stop("each stage threshold formula must be ~ 1", call. = FALSE)
  }
  if (family$discrimination) {
    j <- family$nlp
    X <- G$X[wt > 0, jj[[j]], drop = FALSE]
    if (attr(terms[[j]], "intercept") != 0L ||
        (ncol(X) > 0L && max(abs(qr.resid(qr(X), rep(1, nrow(X))))) < 1e-7))
      stop("the log discrimination formula must exclude a constant", call. = FALSE)
  }
  family$training.offset <- G$offset
  list(family = family)
}

.ordinal_ratio_initial <- function(y, X, wt, offset, family) {
  jj <- attr(.ordinal_ratio_design(X), "lpi")
  wt <- .ordinal_ratio_weight(wt, length(y))
  offset <- .ordinal_ratio_offsets(offset)
  offset_mean <- function(j) {
    if (length(offset) < j || is.null(offset[[j]])) return(0)
    stats::weighted.mean(rep_len(offset[[j]], length(y))[wt > 0], wt[wt > 0])
  }
  stages <- seq_len(family$R - 1L)
  mass <- drop(rowsum(wt, y, reorder = TRUE))
  reached <- rev(cumsum(rev(mass)))
  stop_prob <- (mass[stages] + 0.5) / (reached[stages] + 1)
  advance_prob <- (reached[stages + 1L] + 0.5) / (reached[stages] + 1)
  continuation <- family$ratio == "continuation"
  lower <- if (continuation) advance_prob else stop_prob
  upper <- if (continuation) stop_prob else advance_prob
  link <- family$ordinal.link
  reflected <- switch(link, cloglog = "loglog", loglog = "cloglog", link)
  # Evaluate the inverse link on the smaller tail, without subtracting
  # a probability close to one from one.
  separation <- ifelse(lower <= upper, .ocat_distribution(link)$q(lower),
    -.ocat_distribution(reflected)$q(upper))
  if (!continuation) separation <- -separation
  if (family$discrimination)
    separation <- separation / exp(offset_mean(family$nlp))
  location <- separation[1L] - 1
  start <- numeric(ncol(X))
  start[jj[[1L]][1L]] <- location - offset_mean(1L)
  for (j in stages[-1L]) start[jj[[j]]] <- location - separation[j]
  start
}

.ordinal_ratio_scale <- function(eta, family) {
  d <- if (family$discrimination) exp(eta[, family$nlp]) else 1
  if (family$ratio == "continuation") d else -d
}

.ordinal_ratio_argument <- function(eta, stage, family) {
  tau <- if (stage == 1L) -1 else eta[, stage]
  .ordinal_ratio_scale(eta, family) * (eta[, 1L] - tau)
}

# A mixed derivative with m location/threshold factors first differentiates
# the linear part of z, contributing scale^m * f^(m)(z). Each log-scale
# derivative then applies (m + z * d/dz) to f^(m)(z).
.ordinal_ratio_logscale_derivative <- function(f, z, m, d) {
  if (d == 0L) return(f[, m + 1L])
  coef <- 1
  for (j in seq_len(d)) {
    coef <- c(coef * (m + seq_along(coef) - 1L), 0) + c(0, coef)
  }
  value <- numeric(length(z))
  for (r in which(coef != 0) - 1L) {
    term <- f[, m + r + 1L]
    nz <- term != 0
    value[nz] <- value[nz] + coef[r + 1L] * z[nz]^r * term[nz]
  }
  value
}

.ordinal_ratio_derivatives <- function(y, eta, wt, family, order) {
  eta <- as.matrix(eta)
  n <- length(y)
  wt <- .ordinal_ratio_weight(wt, n)
  active <- which(wt > 0)
  q <- family$nlp
  tri <- family$tri
  index <- list(seq_len(q))
  if (order >= 2L) index[[2L]] <- tri$i2
  if (order >= 3L) index[[3L]] <- tri$i3
  if (order >= 4L) index[[4L]] <- tri$i4
  out <- c(list(l0 = numeric(n)), setNames(
    lapply(seq_len(order), function(k) matrix(0, n, choose(q + k - 1L, k))),
    paste0("l", seq_len(order))[seq_len(order)]))
  scale <- rep_len(.ordinal_ratio_scale(eta, family), n)
  for (j in seq_len(family$R - 1L)) {
    rows <- active[y[active] >= j]
    z <- .ordinal_ratio_argument(eta[rows, , drop = FALSE], j, family)
    finite <- is.finite(z)
    out$l0[rows[!finite]] <- -Inf
    rows <- rows[finite]
    if (!length(rows)) next
    z <- z[finite]
    stop_here <- y[rows] == j
    upper <- if (family$ratio == "continuation") stop_here else !stop_here
    f <- .ordinal_ratio_stage(z, upper, family$ordinal.link, order)
    out$l0[rows] <- out$l0[rows] + wt[rows] * f[, 1L]
    for (k in seq_len(order)) {
      for (t in if (j == 1L) 0L else 0:k) {
        for (d in if (family$discrimination) 0:(k - t) else 0L) {
          m <- k - d
          parameters <- c(rep.int(1L, m - t), rep.int(j, t), rep.int(q, d))
          col <- index[[k]][matrix(parameters, 1L)]
          deriv <- .ordinal_ratio_logscale_derivative(f, z, m, d)
          val <- (-1)^t * scale[rows]^m * wt[rows] * deriv
          out[[k + 1L]][rows, col] <- out[[k + 1L]][rows, col] + val
        }
      }
    }
  }
  out
}

.ordinal_ratio_ll <- function(y, X, coef, wt, family, offset = NULL, deriv = 0,
                              d1b = 0, d2b = 0, Hp = NULL, rank = 0, fh = NULL,
                              D = NULL, eta = NULL, ncv = FALSE, sandwich = FALSE) {
  supplied <- !is.null(eta)
  if (!supplied) {
    X <- .ordinal_ratio_design(X)
    eta <- .ordinal_ratio_eta(X, coef, offset)
  }
  order <- if (!deriv) 0L else if (deriv == 1L) 2L else if (deriv < 4L) 3L else 4L
  z <- .ordinal_ratio_derivatives(y, eta, wt, family, order)
  out <- list(l = sum(z$l0), l0 = z$l0)
  if (!deriv || !is.finite(out$l)) return(out)
  if (!supplied) {
    tri <- family$tri
    out <- c(out, .inlaws_gamlss_gh(X, attr(X, "lpi"), z$l1, z$l2, tri$i2,
      l3 = if (order >= 3L) z$l3 else 0, i3 = if (order >= 3L) tri$i3 else 0,
      l4 = if (order >= 4L) z$l4 else 0, i4 = if (order >= 4L) tri$i4 else 0,
      d1b = d1b, d2b = d2b, deriv = deriv - 1L, fh = fh, D = D, sandwich = sandwich))
  }
  if (ncv) out[c("l1", "l2", "l3")] <- list(z$l1, z$l2, if (order >= 3L) z$l3 else 0)
  out
}

.ordinal_ratio_ncv <- function(X, y, wt, nei, beta, family, llf, H = NULL,
                               Hi = NULL, R = NULL, offset = NULL, dH = NULL,
                               db = NULL, deriv = FALSE, nt = 1) {
  .inlaws_gamlss_ncv(.ordinal_ratio_design(X), y, wt, nei, beta, family, llf,
    H = H, Hi = Hi, R = R, offset = .ordinal_ratio_offsets(offset), dH = dH,
    db = db, deriv = deriv, nt = nt)
}

.ordinal_ratio_null <- function(y, wt, offset, family) {
  offset <- .ordinal_ratio_offsets(offset)
  stages <- seq_len(family$R - 1L)
  if (!any(vapply(offset, function(x) length(unique(x)) > 1L, logical(1)))) {
    mass <- drop(rowsum(wt, y, reorder = TRUE))
    return(-2 * sum(mass * log(mass / sum(mass))))
  }
  eta <- matrix(0, length(y), family$nlp)
  for (j in seq_along(offset)) if (!is.null(offset[[j]])) eta[, j] <- offset[[j]]
  objective <- function(b, order) {
    pars <- eta
    pars[, stages] <- sweep(pars[, stages, drop = FALSE], 2L, b, "+")
    z <- .ordinal_ratio_derivatives(y, pars, wt, family, order)
    if (order) -colSums(z$l1[, stages, drop = FALSE]) else -sum(z$l0)
  }
  X <- matrix(1, length(y), family$nlp)
  attr(X, "lpi") <- as.list(seq_len(family$nlp))
  start <- .ordinal_ratio_initial(y, X, wt, offset, family)[stages]
  if (!all(is.finite(start)) || !is.finite(objective(start, 0L))) return(NA_real_)
  fit <- stats::optim(start, objective, function(b, order) objective(b, 1L),
    order = 0L, method = "BFGS", control = list(maxit = 200, reltol = 1e-10))
  if (fit$convergence != 0L) return(NA_real_)
  2 * fit$value
}
