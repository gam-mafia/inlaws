#' Von Mises models for directions and times of day
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Use `von_mises()` with [mgcv::gam()] for data measured on a circle,
#' such as wind direction or time of day. The model estimates a mean direction
#' (`mu`) and a concentration (`kappa`). A larger concentration means the
#' observations tend to lie closer to the mean direction.
#' @param link Two link names, one for each formula. Use `"tan_half"` (the
#'   default) or `"identity"` for mean direction and `"log"` for concentration.
#' @param period Size of one full turn in the units of your data. Use `360`
#'   for degrees or `24` for decimal hours on a 24-hour clock (for example,
#'   use `6.5` for 06:30). `NULL` means radians, where a full turn is `2 * pi`.
#'   For other units, supply a single positive, finite number.
#' @return A `general.family` object for the `family` argument of [mgcv::gam()].
#' @details
#' Supply two formulae in a list, for example `list(direction ~ s(x), ~ 1)`.
#' The first formula gives the response and describes how its mean direction
#' varies with `x`. The second formula models concentration. Use `~ 1` for a
#' constant concentration or `~ s(z)` to let it vary smoothly with `z`.
#' Each formula has its own coefficients and accepts offsets on its link scale.
#'
#' Give the response as finite numbers in the units specified by `period`.
#' Values a full turn apart represent the same direction. For example, `0`
#' and `360` both represent north if north is zero degrees. For fitting,
#' the family converts the response to radians and places each angle in
#' `[-pi, pi)`, from `-pi` up to but excluding `pi`. Zero in your data maps to
#' zero radians. The model frame keeps the original values.
#'
#' @section Choosing the direction link:
#' The point halfway round the circle from zero has two labels, `-pi` and
#' `pi`. For clock times with midnight at zero, that point is noon. The
#' default tan-half link works best when the fitted mean directions lie away
#' from that point. If the mean direction needs to move smoothly across it,
#' use `link = list("identity", "log")` or choose a different point as zero.
#'
#' If `eta` is the linear predictor for direction, the tan-half link gives
#' `mu = 2 * atan(eta)`. With the identity link, `eta` is already an angle in
#' radians and whole turns are removed to bring it into `[-pi, pi)`.
#' Intercepts a full turn apart give the same likelihood with the identity link.
#'
#' @section Predictions and response residuals:
#' `fitted(fit)` has columns `mu` and `kappa`. `predict(fit, type = "response")`
#' returns those quantities in the same order. The direction `mu` is always
#' in radians, even if you fit the model to degrees or hours. For example,
#' `(fitted(fit)[, "mu"] * 180 / pi) %% 360` gives fitted directions in degrees
#' from 0 to just below 360. `predict(fit, type = "link")` gives the linear
#' predictors for both formulae.
#'
#' `residuals(fit, type = "response")` gives the shortest signed angle from
#' the fitted direction to the observation, in radians. An observation exactly
#' half a turn from the fitted direction has residual `-pi`.
#'
#' `predict(fit, type = "response", se.fit = TRUE)` also gives standard
#' errors for `mu` and `kappa` using the delta method. Interpret an interval
#' for `mu` on the circle, where `-pi` and `pi` meet.
#'
#' @section Simulation and model checks:
#' Use `gratia::appraise(fit, method = "simulate")` to compare the observed
#' residuals with residuals from simulated observations. The family supplies
#' these simulations and probability calculations through [family_diagnostics].
#'
#' For direct use, pass a two-column matrix of `mu` and `kappa`, such as
#' `fitted(fit)`, as the argument `mu` to these functions on `fit$family`.
#'
#' - `rd(mu)` simulates one angle per row in `[-pi, pi)`.
#' - `cdf(q, mu, logp = FALSE, lower.tail = TRUE)` gives the cumulative
#'   probability up to angle `q` in radians.
#' - `qf(p, mu, lower.tail = TRUE, log.p = FALSE)` gives the angle in radians
#'   for probability `p`.
#'
#' These functions describe the distribution at the supplied parameters and
#' accept `wt` and `scale` for compatibility. Use `kappa = 0` for a uniform
#' distribution around the circle. At very high concentrations, different
#' quantiles or simulated angles can round to the same number.
#'
#' To define a cumulative probability on a circle, start at `-pi` and go
#' once round to `pi`. The cumulative probability is 0 at `-pi` and 1 at `pi`.
#' The probability integral transform (PIT) is the cumulative probability at
#' the observed angle in this interval. The fit represents an observation
#' exactly at `pi` as `-pi`, giving it a PIT of 0. Moving the starting point
#' can change PIT values.
#'
#' @section Likelihood and residual definitions:
#' The density for an angle `y` in radians is
#' `exp(kappa * cos(y - mu)) / (2 * pi * I0(kappa))` on one full turn.
#' Here `I0` is the modified Bessel function of the first kind, of order zero.
#' The model uses the same parameterisation as Stan and brms. The second
#' formula models `log(kappa)`. The likelihood uses the density per radian,
#' with a scaled Bessel normalising constant, series expansions at low and
#' high concentration, and analytic derivatives through fourth order. Each
#' observation's weight multiplies its log likelihood. Weights must be finite
#' and non-negative, with at least one positive weight. For each coefficient
#' draw, `gratia::log_lik()` returns the weighted log density per radian for
#' each observation. A zero-weight observation contributes zero.
#'
#' At `kappa = 0` all directions are equally likely, so there is no unique
#' mean direction. If observations are spread nearly evenly around the circle,
#' the mean direction can be poorly determined and the fit can be singular.
#' The likelihood can also have several peaks. If the fit is sensitive to its
#' starting values, try changing the zero direction or use `start` to supply
#' starting coefficients to [mgcv::gam()].
#'
#' Write `delta` for the response residual, and `A = I1(kappa) / I0(kappa)`
#' for the mean resultant length. `I1` is the modified Bessel function of the
#' first kind, of order one. The circular variance is `1 - A`. Pearson
#' residuals divide `sin(delta)` by the square root of its variance, `A / kappa`,
#' and multiply by the square root of the observation's weight. The variance
#' of the sine tends to `1 / 2` as `kappa` tends to zero.
#'
#' For deviance, compare the fitted likelihood with the likelihood obtained
#' by setting the mean direction to the observation and keeping concentration
#' fixed. The contribution of an observation is
#' `2 * wt * kappa * (1 - cos(delta))`. The residual is its square root with
#' the sign of `delta`. Null deviance uses the fitted concentrations and a
#' constant direction predictor plus any direction offsets. For a direction
#' formula without an intercept, it uses the offsets alone.
#'
#' @section Smoothing and cross-validation:
#' The default is restricted maximum likelihood (`method = "REML"`), with
#' Newton or BFGS for choosing smoothness. Neighbourhood cross-validation
#' (`method = "NCV"`) leaves out observations temporarily and checks how well
#' the model predicts them. It uses a single Newton step to approximate each
#' refit. `method = "QNCV"` also uses a quadratic approximation to the log
#' likelihood of the omitted observations. Both use BFGS to choose smoothness.
#'
#' With `nei = NULL`, each observation is left out in turn. For custom
#' neighbourhoods, remove rows with missing values in any variable used in
#' the fit, apply any subset, then build `nei` from the row numbers in the
#' resulting data. In mgcv 1.9-4, automatically dropping incomplete rows
#' can leave invalid neighbourhood indices or group boundaries. The family
#' checks the adjusted neighbourhoods when `nei` is supplied, including with
#' REML. See [mgcv's neighbourhood cross-validation help][mgcv::NCV].
#'
#' If your model has no penalised terms and you are using mgcv 1.9-3 or 1.9-4,
#' set `jackknife = FALSE` in `nei` for NCV or QNCV. This keeps the
#' cross-validation score and uses mgcv's standard covariance estimate for
#' standard errors. For leave-one-out, use `nei = list(jackknife = FALSE)`.
#' @references
#' [Stan Functions Reference, Von Mises distribution](https://mc-stan.org/docs/functions-reference/circular_distributions.html#von-mises-distribution)
#' and [brms response distributions, Circular models](https://paulbuerkner.com/brms/articles/brms_families.html#circular-models).
#' @template likelihood-scale
#' @template list-offsets
#' @template ncv-jackknife
#' @export
#' @examples
#' set.seed(41)
#' wind <- data.frame(speed = runif(240, 1, 12))
#' # Simulate wind bearings and record them in degrees.
#' angle <- von_mises()$rd(cbind(sin(wind$speed / 2), 5))
#' wind$bearing <- (angle * 180 / pi) %% 360
#' fit <- mgcv::gam(list(bearing ~ s(speed, k = 7), ~ 1), data = wind,
#'                  family = von_mises(period = 360))
#' # Convert the fitted mean directions to compass bearings in degrees.
#' head((fitted(fit)[, "mu"] * 180 / pi) %% 360)
#' head(residuals(fit, type = "response"))
von_mises <- function(link = list("tan_half", "log"), period = NULL) {
  link <- unname(unlist(link))
  if (length(link) != 2L || !link[1L] %in% c("tan_half", "identity") ||
      !identical(link[2L], "log"))
    stop('von_mises requires a "tan_half" or "identity" location link and a "log" concentration link',
         call. = FALSE)
  if (is.null(period)) period <- 2 * pi
  if (!is.numeric(period) || is.complex(period) || !is.null(dim(period)) ||
      length(period) != 1L || !is.finite(period) || period <= 0)
    stop("period must be NULL or a positive finite number", call. = FALSE)

  location <- stats::make.link("identity")
  location$linkinv <- .von_mises_wrap
  if (link[1L] == "tan_half") {
    location$name <- "tan_half"
    location$linkfun <- function(mu) tan(mu / 2)
    location$linkinv <- function(eta) .von_mises_location(eta, "tan_half")
    location$mu.eta <- function(eta) {
      # Rescale 2 / (1 + eta^2) before squaring large predictors.
      inverse <- 1 / pmax(1, abs(eta))
      (2 * inverse) * inverse / (1 + pmin(1, abs(eta))^2 * inverse^2)
    }
  }
  concentration <- stats::make.link("log")
  concentration$linkinv <- concentration$mu.eta <- exp

  family <- structure(list(family = "von_mises", link = link, nlp = 2L,
    period = period,
    linfo = list(location, concentration), tri = mgcv::trind.generator(2L),
    ll = .von_mises_ll, ncv = .inlaws_gamlss_ncv,
    presetup = expression({
      if (!is.list(formula) || length(formula) < 2L)
        stop("von_mises requires two formulae", call. = FALSE)
      if (missing(method)) method <- "REML"
      if (!method %in% c("REML", "NCV", "QNCV"))
        stop("von_mises supports REML, NCV and QNCV", call. = FALSE)
      if (method %in% c("NCV", "QNCV") || !is.null(nei))
        optimizer <- c("outer", "bfgs")
      if (!identical(optimizer[1L], "outer") ||
          !optimizer[2L] %in% c("newton", "bfgs"))
        stop("von_mises requires the outer Newton or BFGS optimizer", call. = FALSE)
    }),
    preinitialize = .von_mises_preinitialize, init = .von_mises_init,
    initialize = expression({
      if (exists("penalized", inherits = FALSE) && !penalized &&
          scoreType == "NCV" && nei$jackknife > 2 &&
          utils::packageVersion("mgcv") < "1.9.5")
        stop("von_mises NCV/QNCV for a fully unpenalized model on mgcv 1.9-3 or 1.9-4 requires explicit nei with jackknife = FALSE",
             call. = FALSE)
      n <- rep.int(1L, nobs)
      start <- family$init(y, x, E, weights, offset, start, family$link[1L])
    }),
    postproc = expression({
      colnames(object$fitted.values) <- c("mu", "kappa")
      object$deviance <- sum(object$family$dev.resids(object$y,
        object$fitted.values, object$prior.weights))
      object$null.deviance <- object$family$null.deviance(object, G$offset,
        intercept = 0L %in% G$assign[[1L]])
    }),
    residuals = .von_mises_residuals, dev.resids = .von_mises_deviance,
    null.deviance = .von_mises_null_deviance,
    sandwich = function(y, X, coef, wt, family, offset = NULL)
      family$ll(y, X, coef, wt, family, offset, deriv = 1L, sandwich = TRUE)$lbb,
    rd = function(mu, wt = 1, scale = 1) .von_mises_random(mu),
    cdf = function(q, mu, wt = 1, scale = 1, logp = FALSE, lower.tail = TRUE)
      .von_mises_probability(q, mu, lower.tail = lower.tail, log.p = logp),
    qf = function(p, mu, wt = 1, scale = 1, lower.tail = TRUE, log.p = FALSE)
      .von_mises_quantile(p, mu, lower.tail = lower.tail, log.p = log.p),
    gratia_diagnostics = function(mu, wt = 1, scale = 1, y = NULL, eta = NULL)
      .von_mises_diagnostics(mu, wt, eta, link[1L]),
    d2link = 1, d3link = 1, d4link = 1, ls = 1, scale = 1,
    no.r.sq = TRUE, available.derivs = 2L, discrete.ok = FALSE),
    class = c("general.family", "extended.family", "family"))
  .inlaws_general_family(family)
}

.von_mises_preinitialize <- function(G) {
  # gam(G = ...) skips presetup. Check the resolved fitting controls here.
  if (length(G$method) && !G$method %in% c("REML", "NCV", "QNCV", "GCV.Cp"))
    stop("von_mises supports REML, NCV and QNCV", call. = FALSE)
  opt <- G$optimizer
  if (length(opt) && (!identical(opt[1L], "outer") ||
                      !opt[2L] %in% c("newton", "bfgs")))
    stop("von_mises requires the outer Newton or BFGS optimizer", call. = FALSE)
  y <- G$y
  if (!is.numeric(y) || is.complex(y) || !is.null(dim(y)) || any(!is.finite(y)))
    stop("von_mises requires a finite numeric response vector", call. = FALSE)
  w <- G$w
  if (any(!is.finite(w) | w < 0) || !is.finite(sum(w)) || !any(w > 0))
    stop("von_mises requires finite nonnegative weights with a finite positive sum", call. = FALSE)
  jj <- attr(G$X, "lpi")
  if (length(jj) != 2L)
    stop("von_mises requires two predictors", call. = FALSE)
  if (anyDuplicated(unlist(jj)))
    stop("von_mises requires separate coefficients for the two predictors", call. = FALSE)
  list(y = .von_mises_radians(y, G$family$period))
}

.von_mises_ll <- function(y, X, coef, wt, family, offset = NULL, deriv = 0,
                          d1b = 0, d2b = 0, Hp = NULL, rank = 0, fh = NULL,
                          D = NULL, eta = NULL, ncv = FALSE, sandwich = FALSE) {
  jj <- attr(X, "lpi")
  supplied <- !is.null(eta)
  if (!supplied) {
    eta <- matrix(0, nrow(X), 2L)
    for (j in 1:2) {
      ix <- jj[[j]]
      eta[, j] <- drop(X[, ix, drop = FALSE] %*% coef[ix])
      if (length(offset) >= j && !is.null(offset[[j]]))
        eta[, j] <- eta[, j] + offset[[j]]
    }
  }
  wt <- rep_len(if (is.null(wt)) 1 else wt, length(y))
  active <- wt > 0
  eta[!active, ] <- 0
  y[!active] <- 0
  kappa <- exp(eta[, 2L])
  bad <- function() list(l = -Inf, l0 = ifelse(active, -Inf, 0))
  if (any(!is.finite(eta)) || any(!is.finite(kappa) | kappa <= 0)) return(bad())
  order <- if (deriv == 0L) 0L else if (deriv == 1L) 2L else if (deriv < 4L) 3L else 4L
  ell <- .von_mises_eval(y, eta[, 1L], eta[, 2L], order, family$link[1L]) * wt
  if (any(!is.finite(ell))) return(bad())
  out <- list(l = sum(ell[, 1L]), l0 = ell[, 1L])
  if (deriv > 0L) {
    l1 <- ell[, 2:3, drop = FALSE]
    l2 <- ell[, 4:6, drop = FALSE]
    l3 <- if (order >= 3L) ell[, 7:10, drop = FALSE] else 0
    l4 <- if (order >= 4L) ell[, 11:15, drop = FALSE] else 0
    if (!supplied) {
      tri <- family$tri
      out <- c(out, .inlaws_gamlss_gh(X, jj, l1, l2, tri$i2,
        l3 = l3, i3 = tri$i3, l4 = l4, i4 = tri$i4, d1b = d1b, d2b = d2b,
        deriv = deriv - 1L, fh = fh, D = D, sandwich = sandwich))
    }
    if (ncv) out <- c(out, list(l1 = l1, l2 = l2, l3 = l3, l4 = l4))
  }
  out
}

.von_mises_init <- function(y, x, E, wt, offset, start, link) {
  if (!is.null(start)) {
    if (length(start) != ncol(x) || any(!is.finite(start)))
      stop("invalid von_mises starting coefficients", call. = FALSE)
    return(start)
  }
  if (is.null(wt)) wt <- rep.int(1, length(y))
  keep <- wt > 0
  y <- y[keep]
  w <- wt[keep] / sum(wt[keep])
  jj <- attr(x, "lpi")
  off <- lapply(1:2, function(j) {
    if (length(offset) >= j && length(offset[[j]]))
      rep_len(offset[[j]], length(keep))[keep]
    else numeric(length(y))
  })
  start_ls <- function(j, target) {
    target <- as.matrix(target)
    design <- x[keep, jj[[j]], drop = FALSE] * sqrt(w)
    penalty <- E[, jj[[j]], drop = FALSE]
    norm <- sum(penalty^2)
    if (norm > 0) penalty <- penalty * (0.1 * sqrt(sum(design^2) / norm))
    b <- qr.coef(qr(rbind(design, penalty)),
      rbind(target * sqrt(w), matrix(0, nrow(penalty), ncol(target))))
    b[!is.finite(b)] <- 0
    b
  }

  # Regress both components of the unit vectors before converting the starting
  # directions to angles. This avoids applying tan() to raw noisy angles.
  direction <- if (link == "identity") .von_mises_difference(y, off[[1L]]) else y
  design <- x[keep, jj[[1L]], drop = FALSE]
  chords <- design %*% start_ls(1L, cbind(cos(direction), sin(direction)))
  anchor <- atan2(sum(w * sin(direction)), sum(w * cos(direction)))
  angle <- anchor + .von_mises_difference(atan2(chords[, 2L], chords[, 1L]), anchor)
  target <- if (link == "identity") angle else
    tan(pmax(-2.7, pmin(2.7, angle)) / 2) - off[[1L]]
  beta <- numeric(ncol(x))
  beta[jj[[1L]]] <- start_ls(1L, target)
  eta <- drop(design %*% beta[jj[[1L]]]) + off[[1L]]
  delta <- .von_mises_difference(y, .von_mises_location(eta, link))
  # Bound the approximate moment match used for the starting concentration.
  a <- max(0, sum(w * cos(delta)))
  k <- (a * (2 - a^2)) / max(1 - a^2, 0.01)
  beta[jj[[2L]]] <- start_ls(2L, log(max(0.1, min(100, k))) - off[[2L]])
  beta
}

.von_mises_residuals <- function(object, type = c("deviance", "pearson", "response",
                                                 "scaled.pearson"), ...) {
  .von_mises_residual_values(object$y, object$fitted.values, object$prior.weights,
                            match.arg(type))
}

.von_mises_null_deviance <- function(object, offset, intercept) {
  keep <- object$prior.weights > 0
  y <- object$y[keep]
  w <- object$prior.weights[keep]
  pars <- object$fitted.values[keep, , drop = FALSE]
  k <- pars[, 2L]
  off <- if (length(offset) && length(offset[[1L]]))
    rep_len(offset[[1L]], length(keep))[keep] else numeric(length(y))
  link <- object$family$link[1L]
  deviance <- function(mu) {
    pars[, 1L] <- mu
    sum(.von_mises_deviance(y, pars, w))
  }
  if (!intercept) return(deviance(.von_mises_location(off, link)))
  if (link == "identity" || all(off == off[1L])) {
    # At fixed concentrations, the optimum constant rotation comes from the
    # concentration-weighted resultant, with any identity offsets removed.
    a <- if (link == "identity") .von_mises_difference(y, off) else y
    wk <- (w / max(w)) * (k / max(k))
    mu <- atan2(sum(wk * sin(a)), sum(wk * cos(a)))
    return(deviance(if (link == "identity") .von_mises_wrap(mu + .von_mises_wrap(off)) else mu))
  }

  # With varying tan-half offsets the null likelihood is a scalar nonlinear
  # function of the intercept. Include both limits at the cut and refine the
  # local minima on the bounded, transformed intercept scale.
  objective <- function(a) deviance(if (abs(a) == pi) -pi else
    .von_mises_location(tan(a / 2) + off, link))
  intercept_eta <- object$coefficients[1L]
  grid <- sort(unique(c(seq(-pi, pi, length.out = 33L), 2 * atan(intercept_eta))))
  d <- vapply(grid, objective, numeric(1))
  middle <- seq.int(2L, length(grid) - 1L)
  i <- middle[d[middle] <= d[middle - 1L] & d[middle] <= d[middle + 1L]]
  refined <- vapply(i, function(j) stats::optimize(objective, grid[c(j - 1L, j + 1L)])$objective,
                    numeric(1))
  min(d, refined)
}
