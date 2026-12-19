#' Hurdle cumulative family for ordered categorical responses
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Model the lowest category separately from the ordering of the remaining
#' grades. A logit predictor controls the probability of grade zero and a
#' cumulative-link predictor controls severity among the positive grades.
#'
#' @param R Number of categories, including grade zero. Supply an integer of
#'   at least three. If omitted, `R` is inferred from `theta`.
#' @param link Link for the cumulative positive-grade probabilities. One of
#'   `"logit"` (the default), `"probit"`, `"cloglog"`, `"loglog"`, or
#'   `"cauchit"`.
#' @param theta Optional vector of `R - 3` gaps between consecutive finite
#'   thresholds. Positive entries throughout fix the gaps. If any entry is
#'   negative, all gaps are estimated using the absolute values as starting
#'   gaps. Each entry must be finite and nonzero, and the resulting thresholds
#'   must be finite and strictly increasing. Omitting `theta` estimates the
#'   gaps, if there are any.
#' @return A `general.family` object for [mgcv::gam()].
#' @details
#' Use `list(y ~ severity_terms, ~ hurdle_terms)` in [mgcv::gam()], with
#' `~ 1` for a constant hurdle probability. Use distinct coefficient sets
#' for the two predictors. Supply each offset with `offset()` in its
#' predictor formula.
#' Larger severity values shift positive-grade probability towards higher
#' grades, and larger hurdle predictor values increase the probability of
#' zero. The response must be a numeric vector with integer codes
#' `0, 1, ..., R - 1`. For an ordered factor whose first level denotes the
#' hurdle grade, use `as.integer(grade) - 1L`.
#'
#' Write \eqn{h = \mathrm{logit}^{-1}(\eta_h)}{h = plogis(eta_h)} for the
#' probability of zero and
#' \eqn{F} for the inverse cumulative link. For positive grade \eqn{j},
#' \eqn{P(Y = j) = (1 - h)\{F(\alpha_j - \eta_s) -
#' F(\alpha_{j-1} - \eta_s)\}}{P(Y = j) = (1 - h) [F(alpha_j - eta_s) -
#' F(alpha_{j-1} - eta_s)]}, where \eqn{\eta_s}{eta_s} is the severity predictor,
#' \eqn{\alpha_0 = -\infty}{alpha_0 = -Inf}, and
#' \eqn{\alpha_{R-1} = \infty}{alpha_{R-1} = Inf}. There are
#' `R - 2` finite conditional thresholds. The first is fixed at -1, as in
#' [cumulative_link()], which lets the severity formula retain its intercept.
#' Each remaining threshold is -1 plus the cumulative sum of the preceding
#' gaps. When gaps are estimated, the family adds independent intercept-only
#' predictors for their logarithms. When `R = 3`, the sole finite threshold
#' is -1 and there are no gap parameters.
#'
#' This is the brms hurdle cumulative likelihood with logit hurdle probability,
#' common flexible thresholds, and discrimination fixed at one, the brms
#' default. Fixing discrimination identifies the latent scale. To express
#' a brms model with unit discrimination on this scale, subtract its first
#' threshold plus one from every threshold and from the severity predictor.
#' For constant brms discrimination other than one, first multiply both
#' by that discrimination, then apply the common shift. The supported
#' cumulative links follow [cumulative_link()].
#'
#' Prior weights must be finite and nonnegative. They multiply each row's log
#' likelihood and leave individual predictions unchanged. Retain grade zero
#' and positive grades among rows with positive weight. If estimating gaps,
#' every grade needs positive weight. With three grades both positive grades
#' need positive weight to estimate severity. Missing values follow
#' `gam()`'s `na.action`. Separation may produce boundary estimates.
#'
#' Fitted values and `predict(..., type = "response")` give full category
#' probabilities in order from zero through `R - 1`. Response prediction
#' standard errors use the delta method with the coefficient covariance.
#' Link predictions contain severity and hurdle log odds in that order,
#' followed by the log gaps when estimated.
#'
#' The family callbacks `rd(mu, wt = 1, scale = 1)`,
#' `cdf(q, mu, wt = 1, scale = 1, logp = FALSE, lower.tail = TRUE)`, and
#' `qf(p, mu, wt = 1, scale = 1, lower.tail = TRUE, log.p = FALSE)` take
#' the full category-probability matrix as `mu` and ignore `wt` and
#' `scale`. Supply one probability or quantile per row, or recycle a scalar
#' or a one-row probability matrix. The CDF gives \eqn{P(Y \le q)}{P(Y <= q)}
#' and also accepts `log.p` as an alias for `logp`. At interior probabilities,
#' the quantile gives the smallest grade whose cumulative probability reaches
#' `p`. Lower-tail probabilities zero and one give grade zero and `R - 1`,
#' respectively. The native gratia callbacks use the CDF and its left limit
#' for randomized PIT and quantile residuals. At grade zero the limits are
#' zero and the hurdle probability. In gratia 0.12.1, the predictive check
#' in `appraise(ppcheck = TRUE)` displays a density overlay of the simulated
#' integer grades. See [family_diagnostics].
#'
#' Response and Pearson residuals use the full distribution's mean and
#' variance on the integer grade scale. Deviance residuals are the signed
#' square root of minus twice the weighted log probability of the observed
#' grade. The sign follows the difference between the observed and expected
#' grade, with a positive sign for ties. The null deviance fits any intercepts
#' present in the two formulas, holding offsets and conditional thresholds
#' fixed.
#'
#' Fits support REML, NCV, and QNCV in `gam()`. NCV and QNCV use outer BFGS.
#' The family is intended for modest numbers of categories. When estimating
#' gaps, the number of higher-order likelihood derivatives grows rapidly.
#' @template likelihood-scale
#' @template list-offsets
#' @template ncv-neighbourhoods
#' @template ncv-jackknife
#' @references
#' [brms family reference](https://paulbuerkner.com/brms/reference/brmsfamily.html)
#' and [brms log likelihood](https://github.com/paul-buerkner/brms/blob/master/R/log_lik.R).
#' @seealso [cumulative_link()], [family_diagnostics]
#' @export
#' @examples
#' set.seed(42)
#' d <- data.frame(x = runif(300), z = runif(300))
#' severity <- sin(2 * pi * d$x)
#' d$y <- as.integer(cut(severity + rlogis(nrow(d)),
#'                      breaks = c(-Inf, -1, 0.75, Inf)))
#' d$y[runif(nrow(d)) < plogis(2 * d$z - 1)] <- 0L
#' fit <- mgcv::gam(list(y ~ s(x, k = 6), ~ z), data = d,
#'                  family = hurdle_cumulative(R = 4), method = "REML")
#' head(predict(fit, type = "response"))
#' head(fit$family$cdf(0, fitted(fit)))
hurdle_cumulative <- function(R = NULL,
                              link = c("logit", "probit", "cloglog", "loglog", "cauchit"),
                              theta = NULL) {
  link <- match.arg(link)
  if (!is.null(theta)) {
    if (!is.numeric(theta) || is.complex(theta) || !is.null(dim(theta)) ||
        any(!is.finite(theta) | theta == 0))
      stop("theta must contain finite nonzero gaps", call. = FALSE)
    if (is.null(R)) R <- length(theta) + 3L
  }
  if (!is.numeric(R) || is.complex(R) || length(R) != 1L || !is.finite(R) ||
      R < 3L || R > .Machine$integer.max || R != floor(R))
    stop("R must be an integer of at least three", call. = FALSE)
  R <- as.integer(R)
  if (!is.null(theta)) {
    if (length(theta) != R - 3L) stop("theta must have length R - 3", call. = FALSE)
    cuts <- Reduce(`+`, abs(theta), init = -1, accumulate = TRUE)
    if (any(!is.finite(cuts)) || any(diff(cuts) <= 0))
      stop("theta must produce finite, strictly increasing thresholds", call. = FALSE)
  }
  initial <- if (any(theta < 0)) abs(theta) else NULL
  if (!is.null(initial)) theta <- NULL
  nlp <- if (is.null(theta)) R - 1L else 2L
  dist <- .ocat_distribution(link)
  config <- list(R = R, dist = dist, theta = theta, cumulative.link = link, nlp = nlp)
  gate <- stats::make.link("logit")
  gate$linkinv <- stats::plogis
  gate$mu.eta <- function(x) stats::plogis(x) * stats::plogis(-x)
  tri <- mgcv::trind.generator(nlp)
  jets <- .dirichlet_jets(nlp - 1L)
  family <- structure(c(config, list(
    family = "hurdle_cumulative", link = c("identity", "logit", rep("log", nlp - 2L)),
    linfo = c(list(stats::make.link("identity"), gate),
              replicate(nlp - 2L, stats::make.link("log"), simplify = FALSE)),
    initial = initial, tri = tri, jets = jets,
    packing = .hurdle_cumulative_packing(jets, tri),
    ll = .hurdle_cumulative_ll, ncv = .inlaws_gamlss_ncv,
    presetup = expression({
      if (!is.list(formula) || length(formula) != 2L || gp$nlp != 2L ||
          length(formula[[2L]]) != 2L)
        stop("hurdle_cumulative requires list(y ~ severity, ~ hurdle)", call. = FALSE)
      if (missing(method)) method <- "REML"
      if (!method %in% c("REML", "NCV", "QNCV"))
        stop("hurdle_cumulative supports REML, NCV and QNCV", call. = FALSE)
      if (method %in% c("NCV", "QNCV") || !is.null(nei))
        optimizer <- c("outer", "bfgs")
      if (family$nlp > 2L) {
        # mgcv has built the model frame from the two user formulas. The
        # constant gap predictors require no additional model-frame columns.
        gap_formula <- stats::as.formula("~ 1", env = environment(formula[[1L]]))
        gap_formulas <- rep(list(gap_formula), family$nlp - 2L)
        formula <- c(formula, gap_formulas)
        gp <- utils::getFromNamespace("interpret.gam", "mgcv")(formula)
        pterms <- structure(c(pterms, lapply(gap_formulas, stats::terms)),
                            term.labels = attr(pterms, "term.labels"))
        drop.intercept <- c(drop.intercept, rep(FALSE, family$nlp - 2L))
        if (!is.null(family$drop.intercept)) family$drop.intercept <- drop.intercept
      }
    }),
    preinitialize = .hurdle_cumulative_preinitialize,
    initialize = expression({
      n <- rep.int(1, nobs)
      if (is.null(start)) start <- family$init(y, x, E, weights, offset, family)
    }),
    init = .hurdle_cumulative_init,
    postproc = expression({
      object$fitted.values <- object$family$predict(
        object$family, eta = object$linear.predictors)$fit
      object$deviance <- sum(object$family$deviance(
        object$y, object$linear.predictors, object$prior.weights, object$family))
      object$null.deviance <- object$family$null.deviance(object, G$offset)
    }),
    predict = .hurdle_cumulative_predict,
    residuals = .hurdle_cumulative_residuals,
    deviance = .hurdle_cumulative_deviance,
    null.deviance = .hurdle_cumulative_null,
    rd = function(mu, wt = 1, scale = 1)
      .hurdle_cumulative_random(mu, wt, scale, config),
    cdf = .hurdle_cumulative_cdf,
    qf = .hurdle_cumulative_quantile,
    gratia_diagnostics = function(mu, wt, scale, y, eta)
      .hurdle_cumulative_diagnostics(mu, wt, scale, y, eta, config),
    sandwich = function(y, X, coef, wt, family, offset = NULL)
      family$ll(y, X, coef, wt, family, offset, deriv = 1L, sandwich = TRUE)$lbb,
    scale = 1, ls = 1, d2link = 1, d3link = 1, d4link = 1,
    available.derivs = 2L, discrete.ok = FALSE, no.r.sq = TRUE
  )), class = c("general.family", "extended.family", "family"))
  .inlaws_general_family(family)
}

.hurdle_cumulative_preinitialize <- function(G) {
  y <- G$y
  family <- G$family
  if (!is.numeric(y) || is.complex(y) || !is.null(dim(y)) ||
      !is.null(attr(y, "censor")) ||
      any(!is.finite(y) | y < 0L | y >= family$R | y != floor(y)))
    stop("response must be an integer vector with category codes 0 to R - 1",
         call. = FALSE)
  w <- G$w
  if (any(!is.finite(w) | w < 0))
    stop("hurdle_cumulative requires finite nonnegative weights", call. = FALSE)
  positive_weight <- y[w > 0]
  if (!any(positive_weight == 0L) || !any(positive_weight > 0L))
    stop("hurdle_cumulative requires zero and positive grades with positive weight",
         call. = FALSE)
  if ((is.null(family$theta) || family$R == 3L) &&
      any(tabulate(positive_weight + 1L, nbins = family$R) == 0L))
    stop("hurdle_cumulative requires all grades with positive weight when estimating thresholds or using R = 3",
         call. = FALSE)
  family$intercept <- as.logical(vapply(G$pterms[1:2], attr, integer(1),
                                       which = "intercept"))
  if (!is.null(family$drop.intercept))
    family$intercept <- family$intercept & !family$drop.intercept[1:2]
  list(family = family, offxset = G$offset)
}

.hurdle_cumulative_gaps <- function(eta, family) {
  if (is.null(family$theta))
    return(exp(eta[, -(1:2), drop = FALSE]))
  matrix(rep(family$theta, each = nrow(eta)), nrow(eta), family$R - 3L)
}

.hurdle_cumulative_eta <- function(X, beta, offset, family) {
  if (!is.matrix(X)) stop("hurdle_cumulative requires ordinary model matrices")
  .dirichlet_eta(X, beta, offset)
}

.hurdle_cumulative_init <- function(y, X, E, wt, offset, family) {
  jj <- attr(X, "lpi")
  keep <- wt > 0
  pos <- keep & y > 0
  n <- length(y)
  masses <- vapply(seq_len(family$R - 1L), function(j) sum(wt[y == j]), numeric(1))
  masses <- masses / mean(wt[pos]) + 0.5
  p <- cumsum(masses)[-length(masses)] / sum(masses)
  cuts <- family$dist$q(p)

  start <- numeric(ncol(X))
  if (length(jj) > 2L) {
    gaps <- if (is.null(family$initial)) pmax(diff(cuts), 0.01) else family$initial
    start[unlist(jj[-(1:2)])] <- log(gaps)
  }

  severity <- if (any(p > 0 & p < 1)) -1 - cuts[1L] else 0
  gate <- stats::qlogis((sum(wt[keep & y == 0]) + mean(wt[keep])/2) /
                        (sum(wt[keep]) + mean(wt[keep])))
  targets <- c(severity, gate)
  for (j in 1:2) {
    ix <- jj[[j]]
    if (!length(ix)) next
    rows <- if (j == 1L) pos else keep
    off <- if (length(offset) < j || is.null(offset[[j]])) numeric(n) else
      rep_len(offset[[j]], n)
    sw <- sqrt(wt[rows])
    x <- X[rows, ix, drop = FALSE] * sw
    e <- E[, ix, drop = FALSE]
    if (length(e) && sum(e^2) > 0)
      e <- e * (0.01 * sqrt(sum(x^2) / sum(e^2)))
    b <- qr.coef(qr(rbind(x, e)), c((targets[j] - off[rows]) * sw, numeric(nrow(e))))
    start[ix] <- replace(b, !is.finite(b), 0)
  }
  start
}

.hurdle_cumulative_ll <- function(y, X, coef, wt, family, offset = NULL, deriv = 0,
                                  d1b = 0, d2b = 0, Hp = NULL, rank = 0, fh = NULL,
                                  D = NULL, eta = NULL, ncv = FALSE, sandwich = FALSE) {
  jj <- attr(X, "lpi")
  if (is.null(eta)) eta <- .hurdle_cumulative_eta(X, coef, offset, family)
  order <- if (deriv == 0L) 0L else if (deriv == 1L) 2L else if (deriv < 4L) 3L else 4L
  z <- .hurdle_cumulative_derivatives(y, eta, wt, family, order)
  ret <- list(l = sum(z$l0), l0 = z$l0)
  if (any(!vapply(z, function(x) all(is.finite(x)), logical(1)))) {
    ret$l <- -Inf
    return(ret)
  }
  if (deriv && !is.null(jj)) {
    tri <- family$tri
    ret <- c(ret, .inlaws_gamlss_gh(X, jj, z$l1, z$l2, tri$i2,
      l3 = if (order >= 3L) z$l3 else 0, i3 = tri$i3,
      l4 = if (order >= 4L) z$l4 else 0, i4 = tri$i4,
      d1b = d1b, d2b = d2b, deriv = deriv - 1L, fh = fh, D = D,
      sandwich = sandwich))
  }
  if (ncv && deriv) ret <- c(ret, z[-1L])
  ret
}

.hurdle_cumulative_null <- function(object, offset) {
  family <- object$family
  y <- object$y
  w <- object$prior.weights
  eta <- object$linear.predictors
  n <- length(y)
  intercept <- which(family$intercept)
  off <- vapply(1:2, function(j) {
    if (length(offset) < j || is.null(offset[[j]])) return(numeric(n))
    rep_len(offset[[j]], n)
  }, numeric(n))
  eta[, 1:2] <- off
  if (length(intercept)) {
    # Start from the weighted average offset-free fitted predictor.
    start <- colSums(w * (object$linear.predictors[, 1:2, drop = FALSE] - off)) / sum(w)
    objective <- function(b) {
      eta[, intercept] <- sweep(off[, intercept, drop = FALSE], 2L, b, `+`)
      -sum(.hurdle_cumulative_derivatives(y, eta, w, family, 0L)$l0)
    }
    gradient <- function(b) {
      eta[, intercept] <- sweep(off[, intercept, drop = FALSE], 2L, b, `+`)
      -colSums(.hurdle_cumulative_derivatives(y, eta, w, family, 1L)$l1)[intercept]
    }
    fit <- stats::optim(start[intercept], objective, gradient, method = "BFGS")
    return(2 * fit$value)
  }
  sum(family$deviance(y, eta, w, family))
}
