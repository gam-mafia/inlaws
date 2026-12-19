#' Hurdle gamma and hurdle lognormal families
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Model a point mass at zero and a continuous positive response in
#' [mgcv::gam()]. The positive component is gamma for `hurdle_gamma()`
#' and lognormal for `hurdle_lognormal()`.
#'
#' @param link The three fixed links, `list("log", "log", "logit")`.
#' @return A `general.family` object for [mgcv::gam()].
#' @details
#' Supply a list of three formulas. The first specifies the response and the
#' arithmetic mean `mu` given a positive response. The second specifies the
#' positive-response dispersion, and the third specifies the probability
#' `p0` of an exact zero. Use `~ 1` for a constant parameter. Each predictor
#' can include an offset and has its own coefficients.
#'
#' For gamma responses, dispersion `phi` gives shape `1/phi`, scale
#' `mu*phi`, and positive-response variance `mu^2*phi`, as in [cgammals()].
#' For lognormal responses, `sigma` is the log-response standard deviation
#' and the log location is `log(mu) - sigma^2/2`, as in [clognormalls()].
#' In both families, the complete response mean is `(1 - p0)*mu`.
#'
#' Supply a finite nonnegative numeric vector with both zeros and positives
#' among rows with positive weight. These families model observed exact
#' zeros. Use [cgamma()], [cgammals()], [clognormal()], or [clognormalls()]
#' for censoring at detection limits. Missing values follow `gam()`'s
#' `na.action`. Finite nonnegative case weights multiply the log likelihood
#' and leave the individual predictive distributions unchanged. Separation
#' in the binary component can lead to boundary estimates.
#'
#' Fitted values and response predictions contain four columns, in order:
#' `mu`, `phi` or `sigma`, `p0`, and `mean`. Link predictions contain
#' the three linear predictors. mgcv can drop response column names.
#' Response standard errors use the delta method with the coefficient
#' covariance supplied by [mgcv::predict.gam()].
#' Predictions condition on the fitted coefficients.
#'
#' The distribution callbacks accept the fitted or predicted response
#' matrix as `mu`. They also accept its first three columns. Use
#' `rd(mu, wt = 1, scale = 1)`,
#' `cdf(q, mu, wt = 1, scale = 1, logp = FALSE, lower.tail = TRUE)`, and
#' `qf(p, mu, wt = 1, scale = 1, lower.tail = TRUE, log.p = FALSE)`.
#' They describe the complete response and ignore `wt` and external `scale`.
#' Supply a scalar or one probability or quantile per row, or a vector for
#' a single parameter row. The CDF jumps at zero. Native gratia diagnostics
#' supply the CDF left limit for randomized PIT and quantile residuals.
#' Positive draws and quantiles below floating-point range are returned as
#' the smallest positive double.
#'
#' Response and Pearson residuals use the complete response mean and
#' variance. Deviance uses a saturated mean and zero probability at each
#' fitted positive-component dispersion. Null deviance holds dispersion
#' and offsets fixed while fitting intercept-only mean and zero predictors.
#'
#' Fits use REML, NCV, or QNCV in `gam()`. Newton and BFGS are tested for
#' REML, and NCV and QNCV use BFGS.
#' @template likelihood-scale
#' @template list-offsets
#' @template ncv-neighbourhoods
#' @template ncv-jackknife
#' @seealso [cgammals()], [clognormalls()], [family_diagnostics]
#' @export
#' @examples
#' set.seed(12)
#' d <- data.frame(x = runif(200))
#' d$y <- rgamma(200, shape = 4, scale = exp(sin(2*pi*d$x))/4)
#' d$y[runif(200) < plogis(d$x - 1)] <- 0
#' g <- mgcv::gam(list(y ~ s(x, k = 6), ~ 1, ~ x), data = d,
#'                family = hurdle_gamma(), method = "REML")
#' head(predict(g, type = "response"))
#' head(g$family$qf(0.9, fitted(g)))
hurdle_gamma <- function(link = list("log", "log", "logit")) {
  .hurdle_positive_family(link, "gamma", "phi", cgammals())
}

#' @rdname hurdle_gamma
#' @export
hurdle_lognormal <- function(link = list("log", "log", "logit")) {
  .hurdle_positive_family(link, "lognormal", "sigma", clognormalls())
}

.hurdle_positive_family <- function(link, distribution, dispersion, positive) {
  if (!identical(unname(unlist(link)), c("log", "log", "logit")))
    stop('links must be list("log", "log", "logit")', call. = FALSE)
  force(distribution)
  force(dispersion)
  force(positive)
  gate <- stats::make.link("logit")
  gate$linkinv <- stats::plogis
  gate$mu.eta <- function(x) stats::plogis(x) * stats::plogis(-x)
  nm <- paste0("hurdle_", distribution)

  family <- structure(list(
    family = nm, link = c("log", "log", "logit"), nlp = 3L,
    distribution = distribution, dispersion = dispersion,
    linfo = c(positive$linfo, list(gate)), tri = mgcv::trind.generator(3L),
    ll = .hurdle_positive_ll, ncv = .inlaws_gamlss_ncv,
    presetup = expression({
      if (exists("method", inherits = FALSE)) {
        if (missing(method)) method <- "REML"
        if (!method %in% c("REML", "NCV", "QNCV"))
          stop(family$family, " supports REML, NCV and QNCV", call. = FALSE)
        if (method %in% c("NCV", "QNCV") || !is.null(nei))
          optimizer <- c("outer", "bfgs")
      }
    }),
    preinitialize = function(G) {
      .hurdle_positive_response(G$y)
      list(offxset = G$offset)
    },
    initialize = expression({
      n <- rep.int(1, nobs)
      start <- family$init(y, x, E, weights, offset, start)
    }),
    init = function(y, x, E, wt, offset, start)
      .hurdle_positive_init(y, x, E, wt, offset, start, nm, positive),
    postproc = expression({
      object$fitted.values <- object$family$predict(
        object$family, eta = object$linear.predictors)$fit
      object$deviance <- sum(object$family$residuals(object, "deviance")^2)
      object$null.deviance <- object$family$null.deviance(object, G$offset)
    }),
    predict = .hurdle_positive_predict,
    residuals = function(object, type = c("deviance", "pearson", "response",
                                           "scaled.pearson"), ...) {
      # The jackknife runs before postproc adds the marginal mean.
      mu <- object$fitted.values
      eta <- if (ncol(mu) == 3L) .inlaws_residual_eta(object) else object$linear.predictors
      .hurdle_positive_residuals(object$y, mu, eta, object$prior.weights,
                                 distribution, match.arg(type))
    },
    null.deviance = .hurdle_positive_null,
    sandwich = function(y, X, coef, wt, family, offset = NULL)
      family$ll(y, X, coef, wt, family, offset, deriv = 1L, sandwich = TRUE)$lbb,
    rd = function(mu, wt = 1, scale = 1) .hurdle_positive_random(mu, positive),
    cdf = function(q, mu, wt = 1, scale = 1, logp = FALSE, lower.tail = TRUE)
      .hurdle_positive_cdf(q, mu, positive, logp, lower.tail),
    qf = function(p, mu, wt = 1, scale = 1, lower.tail = TRUE, log.p = FALSE)
      .hurdle_positive_quantile(p, mu, positive, log.p, lower.tail),
    gratia_diagnostics = function(mu, wt, scale, y, eta)
      .hurdle_positive_diagnostics(mu, wt, eta, positive, distribution),
    d2link = 1, d3link = 1, d4link = 1, ls = 1, scale = 1,
    no.r.sq = TRUE, available.derivs = 2L, discrete.ok = FALSE
  ), class = c("general.family", "extended.family", "family"))
  .inlaws_general_family(family)
}

.hurdle_positive_response <- function(y) {
  if (!is.numeric(y) || !is.null(dim(y)) || !is.null(attr(y, "censor")) ||
      any(!is.finite(y) | y < 0))
    stop("hurdle families require a finite nonnegative numeric response vector",
         call. = FALSE)
}

.hurdle_positive_offsets <- function(offset, n) {
  lapply(seq_len(3L), function(j) {
    if (length(offset) >= j && !is.null(offset[[j]])) rep_len(offset[[j]], n) else
      numeric(n)
  })
}

.hurdle_positive_init <- function(y, X, E, wt, offset, start, name, family) {
  if (!is.matrix(X)) stop(name, " requires ordinary model matrices")
  jj <- attr(X, "lpi")
  if (length(jj) != 3L) stop(name, " requires three formulas")
  if (anyDuplicated(unlist(jj))) stop(name, " requires separate predictor coefficients")
  if (any(!is.finite(wt) | wt < 0))
    stop(name, " requires finite nonnegative weights")
  keep <- wt > 0
  pos <- keep & y > 0
  if (!any(pos) || !any(keep & y == 0))
    stop(name, " requires both zeros and positives with positive weight", call. = FALSE)
  if (!is.null(start)) return(start)

  off <- .hurdle_positive_offsets(offset, length(y))
  X_pos <- X[pos, , drop = FALSE]
  attr(X_pos, "lpi") <- jj[1:2]
  off_pos <- lapply(off[1:2], function(a) a[pos])
  start <- family$init(family$prepare.response(y[pos]), X_pos, E, wt[pos],
                       off_pos, NULL)

  ix <- jj[[3L]]
  sw <- sqrt(wt[keep])
  x <- X[keep, ix, drop = FALSE] * sw
  e <- E[, ix, drop = FALSE]
  if (length(e) && sum(e^2) > 0)
    e <- e * (0.01 * sqrt(sum(x^2) / sum(e^2)))
  target <- (ifelse(y[keep] == 0, log(3), -log(3)) - off[[3L]][keep]) * sw
  gate <- qr.coef(qr(rbind(x, e)), c(target, numeric(nrow(e))))
  gate[!is.finite(gate)] <- 0
  start[ix] <- gate
  start
}

.hurdle_positive_ll <- function(y, X, coef, wt, family, offset = NULL, deriv = 0,
                                d1b = 0, d2b = 0, Hp = NULL, rank = 0, fh = NULL,
                                D = NULL, eta = NULL, ncv = FALSE, sandwich = FALSE) {
  jj <- attr(X, "lpi")
  if (is.null(eta)) eta <- .inlaws_gamlss3_eta(X, coef, offset, family$family)
  order <- if (deriv == 0L) 0L else if (deriv == 1L) 2L else if (deriv < 4L) 3L else 4L
  ll <- .hurdle_positive_derivatives(y, eta, wt, family$distribution, order)
  value <- sum(ll$l0)
  if (!is.finite(value) || any(!vapply(ll, function(x) all(is.finite(x)), logical(1))))
    return(list(l = -Inf, l0 = ll$l0))
  ret <- list(l = value, l0 = ll$l0)
  if (deriv && !is.null(jj)) {
    gh <- .inlaws_gamlss_gh(X, jj, ll$l1, ll$l2, family$tri$i2,
      l3 = if (order >= 3L) ll$l3 else 0, i3 = family$tri$i3,
      l4 = if (order >= 4L) ll$l4 else 0, i4 = family$tri$i4,
      d1b = d1b, d2b = d2b, deriv = deriv - 1L, fh = fh, D = D,
      sandwich = sandwich)
    ret <- c(ret, gh)
  }
  if (ncv && deriv) ret <- c(ret, ll[-1L])
  ret
}

.hurdle_positive_predict <- function(family, se = FALSE, eta = NULL, y = NULL,
                                     X = NULL, beta = NULL, off = NULL, Vb = NULL) {
  if (is.null(eta)) eta <- .inlaws_gamlss3_eta(X, beta, off, family$family) else se <- FALSE
  p0 <- stats::plogis(eta[, 3L])
  log_pos <- stats::plogis(-eta[, 3L], log.p = TRUE)
  fit <- cbind(mu = exp(eta[, 1L]), dispersion = exp(eta[, 2L]),
               p0 = p0, mean = exp(eta[, 1L] + log_pos))
  colnames(fit)[2L] <- family$dispersion
  if (!se) return(list(fit = fit))

  jj <- attr(X, "lpi")
  J <- matrix(0, nrow(X), ncol(X))
  se_fit <- fit
  slope <- cbind(fit[, 1:2, drop = FALSE], p0 * exp(log_pos))
  for (j in seq_len(3L)) {
    ix <- jj[[j]]
    x <- X[, ix, drop = FALSE]
    se_fit[, j] <- slope[, j] * sqrt(pmax(0,
      rowSums((x %*% Vb[ix, ix, drop = FALSE]) * x)))
  }
  J[, jj[[1L]]] <- X[, jj[[1L]], drop = FALSE] * fit[, "mean"]
  J[, jj[[3L]]] <- X[, jj[[3L]], drop = FALSE] * (-p0 * fit[, "mean"])
  se_fit[, "mean"] <- sqrt(pmax(0, rowSums((J %*% Vb) * J)))
  list(fit = fit, se.fit = se_fit)
}

.hurdle_positive_deviance <- function(y, eta, wt, distribution) {
  wt <- rep_len(wt, length(y))
  active <- which(wt > 0)
  pos <- active[y[active] > 0]
  gate <- ifelse(y[active] == 0, eta[active, 3L], -eta[active, 3L])
  d <- numeric(length(y))
  d[active] <- -2 * stats::plogis(gate, log.p = TRUE)
  delta <- log(y[pos]) - eta[pos, 1L]
  log_disp <- eta[pos, 2L]
  d[pos] <- d[pos] + if (distribution == "gamma") {
    2 * .hurdle_gamma_loss(delta, -log_disp)
  } else {
    (delta / exp(log_disp) + exp(log_disp) / 2)^2
  }
  d[active] <- d[active] * wt[active]
  d
}

.hurdle_positive_null <- function(object, offset) {
  wt <- object$prior.weights
  keep <- wt > 0
  y <- object$y[keep]
  w <- wt[keep]
  eta <- object$linear.predictors[keep, , drop = FALSE]
  off <- lapply(.hurdle_positive_offsets(offset, length(wt)), function(a) a[keep])
  pos <- y > 0
  eta[, 1L] <- off[[1L]]
  eta[, 3L] <- off[[3L]]
  log_disp <- eta[pos, 2L]
  log_y <- log(y[pos]) - off[[1L]][pos]
  dispersion <- object$family$distribution
  if (dispersion == "gamma") {
    lw <- log(w[pos]) - log_disp
    top <- max(lw + log_y)
    den <- max(lw)
    a <- top - den + log(sum(exp(lw + log_y - top))) - log(sum(exp(lw - den)))
  } else {
    lw <- log(w[pos]) - 2 * log_disp
    a <- stats::weighted.mean(log_y + exp(2 * log_disp)/2, exp(lw - max(lw)))
  }
  eta[, 1L] <- a + eta[, 1L]

  # Solve the weighted Bernoulli score with the zero-predictor offset retained.
  score <- function(b) {
    z <- b + off[[3L]]
    sum(w * ifelse(pos, -stats::plogis(z), stats::plogis(-z)))
  }
  b <- stats::uniroot(score, c(-max(off[[3L]]) - 40, -min(off[[3L]]) + 40),
                      extendInt = "downX", tol = 1e-10)$root
  eta[, 3L] <- b + eta[, 3L]
  sum(.hurdle_positive_deviance(y, eta, w, dispersion))
}
