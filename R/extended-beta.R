#' Extended-support beta regression for values from zero to one
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Use `extended_beta()` with [mgcv::gam()] for proportions or other
#' measurements on a continuous scale from zero to one. The model estimates
#' the chances of observing an exact zero or one and describes how values
#' between those endpoints are distributed.
#'
#' @return An mgcv `general.family` object to pass to the `family` argument of
#'   `gam()`.
#' @section Fitting a model:
#' Give `gam()` a list of three formulae in this order.
#'
#' 1. `mu` is the mean of the underlying beta distribution before extending
#'    its range. It uses a logit link.
#' 2. `phi` is the precision of the underlying beta distribution. For the
#'    same `mu`, larger values mean less spread. It uses a log link.
#' 3. `kappa` is the exceedance, the amount by which the range extends below
#'    zero and above one. The model records values below zero as zero and
#'    values above one as one. It uses a log link.
#'
#' Put the response on the left of the first formula. Each formula can
#' include smooth terms and offsets. Use `~ 1` for a parameter that is
#' constant across observations. Each formula has its own coefficients,
#' and `gam()` applies the links.
#'
#' Use a numeric response vector with finite values from zero to one. At
#' least two different values strictly between zero and one must have
#' positive weights. Your data can contain both endpoints, one of them,
#' or neither. Weights multiply each observation's contribution to the
#' log likelihood.
#'
#' When few observations are zero or one, `kappa` can be hard to estimate.
#' The likelihood may be highest in the limit as `kappa` approaches zero,
#' and the fitting routine may report that it did not converge.
#' Use [betals()] when an ordinary beta model is appropriate for your data.
#'
#' A second limit can arise even with many observations at both endpoints.
#' Write `W = 1 + 2 * kappa`. If `logit(mu) = v / W` and `phi = p * W^2`,
#' the latent distribution approaches a normal distribution with mean
#' `0.5 + v / 4` and variance `1 / (4 * p)` as `W` grows. The recorded
#' response is censored at zero and one. Precision and extension can then
#' increase together with almost no change in predicted responses. Check
#' convergence and inspect both parameters before interpreting the fit.
#' A step failure or very large estimates can indicate a boundary optimum.
#'
#' @section Predictions and diagnostics:
#' `fitted(fit)` gives `mu`, `phi` and `kappa` on their original scales.
#' `predict(fit, type = "link")` gives the linear predictors on the logit,
#' log and log scales, respectively. `predict(fit, type = "response")`
#' returns eight columns in the following order.
#'
#' - `mu`, `phi` and `kappa`, the fitted model parameters.
#' - `p0`, `pI` and `p1`, the probabilities of zero, a value strictly between
#'   zero and one, and one, respectively.
#' - `mean` and `variance`, the mean and variance of the response, including
#'   the chances of zero and one.
#'
#' Use `se.fit = TRUE` for standard errors of the predictions.
#' These use the delta method with the full covariance matrix of the fitted
#' coefficients. Derivatives of the response probabilities, mean and
#' variance are evaluated numerically.
#'
#' `gratia::appraise(fit)` uses randomised quantile residuals by default.
#' For an observation `y` at zero or one, it samples a probability between
#' `Pr(Y < y)` and `Pr(Y <= y)` before converting it to a residual. The
#' family's `gratia_diagnostics()` method supplies both probabilities,
#' response simulations, and the predicted mean and variance.
#'
#' Response residuals subtract the predicted mean from the observed value.
#' Pearson residuals also divide by the predicted standard deviation and
#' multiply by the square root of the observation weight. Deviance residuals
#' are undefined because a model with separate beta parameters for each
#' observation could make the likelihood arbitrarily large.
#'
#' The family functions `rd()`, `cdf()` and `qf()` simulate responses,
#' calculate cumulative probabilities and find quantiles, respectively.
#' Pass the three-column matrix from `fitted(fit)` as their `mu` argument.
#' For `cdf()` and `qf()`, supply a single value shared across all rows or a
#' value for each row. Use `lower.tail = FALSE` for upper-tail calculations.
#' Use `logp = TRUE` to return log probabilities from `cdf()`, and
#' `log.p = TRUE` to pass log probabilities to `qf()`.
#' These functions accept `kappa = 0` for the ordinary beta distribution.
#'
#' @section Choosing smoothness:
#' In `gam()`, `method = "REML"` selects smoothness by restricted maximum
#' likelihood. `method = "NCV"` uses neighbourhood cross-validation, which
#' assesses predictions for observations left out of the fit. NCV
#' approximates each refit with a single update. `method = "QNCV"` also uses
#' a quadratic approximation to the log likelihood of the omitted observations.
#' For REML, set `optimizer = c("outer", "newton")` or
#' `optimizer = c("outer", "bfgs")` to choose the optimiser in `gam()`.
#' NCV and QNCV use BFGS.
#'
#' By default, NCV and QNCV leave out one observation at a time. To specify
#' your own groups with `nei`, first apply any subset and remove rows with
#' missing response, predictor, offset or weight values. Build `nei` using
#' the row numbers of the data you will fit. This avoids a known problem
#' with how mgcv 1.9-4 updates `nei` after removing incomplete rows. See
#' `vignette("family-compatibility", package = "inlaws")` for details.
#' With mgcv 1.9-3 or 1.9-4, NCV and QNCV for a model with no penalties
#' require an explicit `nei` with `jackknife = FALSE`.
#'
#' @section Model details:
#' This is the XB distribution of Kosmidis and Zeileis (2026), with the same
#' parameterisation as brms `xbeta()`. The paper uses `u` for `kappa`.
#'
#' Let `B` have a beta distribution with shape parameters `a = mu * phi`
#' and `b = (1 - mu) * phi`. Stretch its range to
#' `Z = (1 + 2 * kappa) * B - kappa` and record
#' `Y = min(1, max(0, Z))`. With `t = kappa / (1 + 2 * kappa)`, the
#' probabilities of an exact zero and one are `Pr(B <= t)` and
#' `Pr(B >= 1 - t)`. For `0 < y < 1`, the density is the beta density
#' evaluated at `(y + kappa) / (1 + 2 * kappa)` and divided by
#' `1 + 2 * kappa`.
#'
#' For values strictly between zero and one, the fitting routine uses
#' analytic log likelihood derivatives through fourth order. At zero and
#' one, it typically uses adaptive numerical integration to evaluate
#' derivatives of the log tail probabilities. At high exceedance and
#' precision, the model can approach a censored normal distribution and
#' the two parameters can be hard to estimate separately.
#'
#' @references
#' Kosmidis, I. and Zeileis, A. (2026). Extended-support beta regression for
#' \[0, 1\] responses. *Journal of the Royal Statistical Society Series C*,
#' 75(1), 139–157. \doi{10.1093/jrsssc/qlaf039}
#'
#' \url{https://github.com/paul-buerkner/brms/blob/master/inst/chunks/fun_xbeta.stan}
#' @seealso [betals()], [ordbeta()], [zoibetals()], [family_diagnostics]
#' @template likelihood-scale
#' @template list-offsets
#' @template ncv-jackknife-without-deviance
#' @export
#' @examples
#' set.seed(981)
#' dat <- data.frame(x = runif(250))
#' fam <- extended_beta()
#' # Simulate responses with a varying mean, constant precision and exceedance.
#' dat$y <- fam$rd(cbind(plogis(0.95 * sin(2 * pi * dat$x)), 3.7, 0.06))
#' # Fit a curve for mu as x changes. Estimate one value each for phi and kappa.
#' fit <- mgcv::gam(list(y ~ s(x, k = 5), ~ 1, ~ 1), data = dat,
#'                  family = fam, method = "REML")
#' pred <- predict(fit, type = "response")
#' head(pred[, c(4L, 6L)]) # Probabilities of exactly zero and one
#' head(pred[, 7L]) # Predicted response mean
#' head(fit$family$qf(0.9, fitted(fit))) # Predicted 90th percentiles
extended_beta <- function() {
  logit <- stats::make.link("logit")
  logit$linkinv <- stats::plogis
  logit$mu.eta <- function(eta) stats::plogis(eta) * stats::plogis(-eta)
  log_link <- stats::make.link("log")
  log_link$linkinv <- log_link$mu.eta <- exp
  family <- structure(list(
    family = "extended_beta", nlp = 3L, link = c("logit", "log", "log"),
    linfo = list(logit, log_link, log_link), tri = mgcv::trind.generator(3),
    ll = .xb_ll, ncv = .inlaws_gamlss_ncv, init = .xb_initial,
    no.deviance.residuals = TRUE,
    preinitialize = .xb_preinitialize,
    presetup = expression({
      if (method %in% c("NCV", "QNCV") || !is.null(nei))
        optimizer <- c("outer", "bfgs")
    }),
    initialize = expression({
      if (exists("penalized", inherits = FALSE) && !penalized &&
          scoreType == "NCV" && nei$jackknife > 2 && utils::packageVersion("mgcv") < "1.9.5")
        stop("unpenalized extended_beta NCV/QNCV with mgcv 1.9-3 or 1.9-4 requires explicit nei with jackknife = FALSE",
             call. = FALSE)
      n <- rep.int(1, nobs)
      if (is.null(start)) start <- family$init(y, x, E, weights, offset)
    }),
    postproc = expression({
      object$deviance <- object$null.deviance <- NA_real_
      colnames(object$fitted.values) <- c("mu", "phi", "kappa")
      attr(object, "gratia.default_residual_type") <- "quantile"
    }),
    predict = .xb_predict, residuals = .xb_residuals,
    rd = function(mu, wt = 1, scale = 1) .xb_rd(mu),
    cdf = function(q, mu, wt = 1, scale = 1, logp = FALSE, lower.tail = TRUE)
      .xb_cdf(q, mu, log_p = logp, lower_tail = lower.tail),
    qf = function(p, mu, wt = 1, scale = 1, lower.tail = TRUE, log.p = FALSE)
      .xb_qf(p, mu, log_p = log.p, lower_tail = lower.tail),
    gratia_diagnostics = .xb_diagnostics,
    sandwich = function(y, X, coef, wt, family, offset = NULL)
      family$ll(y, X, coef, wt, family, offset, deriv = 1, sandwich = TRUE)$lbb,
    d2link = 1, d3link = 1, d4link = 1, ls = 1, scale = 1,
    no.r.sq = TRUE, available.derivs = 2L, discrete.ok = FALSE
  ), class = c("general.family", "extended.family", "family"))
  .inlaws_general_family(family)
}

.xb_preinitialize <- function(G) {
  if (!is.numeric(G$y) || !is.null(dim(G$y)) ||
      any(!is.finite(G$y) | G$y < 0 | G$y > 1))
    stop("extended_beta requires a finite numeric response vector in [0, 1]")
  if (any(!is.finite(G$w) | G$w < 0) || !is.finite(sum(G$w)) || !any(G$w > 0))
    stop("extended_beta requires finite nonnegative weights with positive total")
  interior <- G$y[G$w > 0 & G$y > 0 & G$y < 1]
  if (length(unique(interior)) < 2L)
    stop("extended_beta requires at least two distinct positive-weight interior responses")
  jj <- attr(G$X, "lpi")
  if (length(jj) != 3L) stop("extended_beta requires three formulae")
  if (anyDuplicated(unlist(jj)))
    stop("extended_beta does not support shared predictor coefficients")
  list()
}

.xb_ll <- function(y, X, coef, wt, family, offset = NULL, deriv = 0,
                   d1b = 0, d2b = 0, Hp = NULL, rank = 0, fh = NULL,
                   D = NULL, eta = NULL, ncv = FALSE, sandwich = FALSE) {
  supplied <- !is.null(eta)
  if (!supplied) eta <- .inlaws_gamlss3_eta(X, coef, offset, "extended_beta")
  order <- if (deriv == 0L) 0L else if (deriv == 1L) 2L else if (deriv < 4L) 3L else 4L
  de <- .xb_derivatives(y, eta, wt, order)
  result <- de[c("l", "l0")]
  if (!deriv || !is.finite(de$l)) return(result)
  if (!supplied) {
    tri <- family$tri
    result <- c(result, .inlaws_gamlss_gh(X, attr(X, "lpi"), de$l1, de$l2,
      tri$i2, l3 = de$l3, i3 = tri$i3, l4 = de$l4, i4 = tri$i4,
      d1b = d1b, d2b = d2b, deriv = deriv - 1L, fh = fh, D = D,
      sandwich = sandwich))
  }
  if (ncv) result <- c(result, de[intersect(c("l1", "l2", "l3", "l4"), names(de))])
  result
}

.xb_initial <- function(y, X, E, wt, offset) {
  if (is.null(wt)) wt <- rep.int(1, length(y))
  jj <- attr(X, "lpi")
  keep <- wt > 0
  y <- y[keep]
  w <- wt[keep]
  sw <- sqrt(w)
  off <- lapply(seq_along(jj), function(j) {
    if (length(offset) >= j && !is.null(offset[[j]]))
      rep_len(offset[[j]], length(wt))[keep]
    else numeric(length(y))
  })
  xx <- lapply(jj, function(j) X[keep, j, drop = FALSE])
  bases <- lapply(seq_along(jj), function(j) {
    xw <- xx[[j]] * sw
    penalty <- E[, jj[[j]], drop = FALSE]
    if (sum(penalty^2) > 0)
      penalty <- penalty * (0.01 * sqrt(sum(xw^2) / sum(penalty^2)))
    qr(rbind(xw, penalty))
  })
  project <- function(j, target) {
    b <- qr.coef(bases[[j]], c((target - off[[j]]) * sw, numeric(nrow(E))))
    b[!is.finite(b)] <- 0
    list(coef = b, eta = drop(xx[[j]] %*% b) + off[[j]])
  }
  # Compare finite moment-based starts across the beta and censoring regimes.
  # The grid only selects initial coefficients; the fit estimates kappa freely.
  best <- -Inf
  for (kappa in c(0.001, 0.01, 0.05, 0.15, 0.4, 1)) {
    excess <- project(3L, log(kappa))
    u <- exp(excess$eta)
    loc <- project(1L, log(y + u) - log(1 - y + u))
    mu <- stats::plogis(loc$eta)
    v <- stats::weighted.mean(((y + u) / (1 + 2 * u) - mu)^2, w)
    phi <- stats::weighted.mean(mu * (1 - mu), w) / max(v, 1e-8) - 1
    precision <- project(2L, log(max(0.1, min(1e4, phi))))
    eta <- cbind(loc$eta, precision$eta, excess$eta)
    l <- .xb_derivatives(y, eta, w, 0L)$l
    if (is.finite(l) && l > best) {
      best <- l
      start <- numeric(ncol(X))
      start[unlist(jj)] <- c(loc$coef, precision$coef, excess$coef)
    }
  }
  if (!is.finite(best))
    stop("could not initialize extended_beta with these offsets; supply starting coefficients")
  start
}

.xb_residuals <- function(object, type = c("deviance", "pearson", "response", "scaled.pearson")) {
  type <- match.arg(type)
  distribution <- .xb_diagnostics(object$fitted.values, object$prior.weights,
                                  eta = object$linear.predictors)
  distribution$diagnostic_residuals(object$y, type)
}
