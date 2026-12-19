#' Zero-inflated beta-binomial family
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Use this family when each row records the number of successes in a group
#' of trials and some groups may have no chance of success. For example, if
#' you count how many seeds germinate in each tray, some trays may be
#' unsuitable for germination. Even in a suitable tray, you might see no
#' seeds germinate by chance.
#'
#' @param link The link functions for `mu`, `phi` and `zi`. Use the defaults
#'   `"logit"`, `"log"` and `"logit"`, in that order.
#' @return A family object of class `general.family` to pass to [mgcv::gam()].
#' @details Give [mgcv::gam()] a list of three formulae, in this order.
#'
#'   1. Put the response on the left of the first formula. Its predictors
#'      describe `mu`, the average chance of success per trial among groups
#'      where success is possible.
#'   2. Use the second formula for `phi`, the beta precision. A larger `phi`
#'      means less variation in success chances between otherwise similar groups.
#'   3. Use the third formula for `zi`, the probability that a group has no
#'      chance of success. This is the probability of a structural zero.
#'
#'   Each formula can include smooth terms such as `s(x)` and offsets. Use
#'   `~ 1` for a constant `phi` or `zi`. A zero count can arise from either
#'   part of the model, so the count alone cannot tell you why it occurred.
#'
#' @section Preparing the data:
#'   Use one row per group, as with [betabinomial()]. Supply the response in
#'   either of these forms.
#'
#'   - Use `cbind(successes, failures)` for counts. If you also supply case
#'     weights, they must be finite and non-negative. They control how much
#'     each row contributes to the fit. Both columns must contain non-negative
#'     whole numbers, allowing for rounding error.
#'   - Use `successes / trials` for proportions. Supply the number of trials
#'     in `weights`. These weights are used only as trial totals. The total
#'     and the corresponding number of successes must be whole numbers,
#'     allowing for rounding error.
#'
#'   Among rows with trials and positive case weight, the data must include
#'   both successes and failures, and at least one row must have two or more
#'   trials. A row with no trials contributes nothing to the fit.
#'
#' @section Choosing the smoothness method:
#'   Use `method = "REML"` in `gam()` to choose smoothness by restricted
#'   maximum likelihood. You can also use neighbourhood cross-validation
#'   (`"NCV"`) or its quadratic approximation (`"QNCV"`). Both leave out all
#'   trials from a row together. If rows are related, define neighbourhoods
#'   that keep those rows together when leaving them out. The approximations
#'   can be unreliable if leaving out one neighbourhood removes much of the
#'   information about `phi` or `zi`.
#'
#'   `bam()` and `gamm()` are unavailable. If you request `method = "ML"`,
#'   mgcv may fit using REML instead.
#'
#' @section Reading the predictions:
#'   `fitted(fit)` and `predict(fit, type = "response")` return three columns
#'   in the order `mu`, `phi` and `zi`. To get the expected number of successes
#'   for a group, multiply `(1 - zi) * mu` by that group's trial total. This
#'   calculation works for new groups when you supply their trial totals.
#'
#' @section When estimates may be uncertain:
#'   For a group with one trial, the only quantity that affects the count is
#'   the overall chance of success, `(1 - zi) * mu`. At a fixed set of predictor
#'   values, groups with two trials give three possible counts, so only two
#'   probabilities can vary independently.
#'   Even with larger groups, there may be too little information to tell extra
#'   zeros apart from variation in the underlying chances of success. Start with
#'   `~ 1` for `phi` and `zi` if the data are sparse. Among the rows that
#'   contribute to the fit, the family warns if there are no zero counts, if
#'   every group has fewer than three trials, or if every group with a success
#'   has only successes. It also warns when the fitted `phi` or `zi` is poorly
#'   determined.
#'
#' @section Checking the fit:
#'   If you have gratia installed, try `gratia::appraise(fit, type = "quantile")`.
#'   A response residual subtracts the expected count from the observed count.
#'   A Pearson residual divides that difference by the predicted standard
#'   deviation and multiplies by the square root of the case weight.
#'
#'   The [response diagnostics][family_diagnostics] provide the mean, variance,
#'   cumulative probabilities, quantiles and simulated counts. The cumulative
#'   distribution function (CDF) gives the chance of observing a count at or
#'   below a given value. At zero it includes zeros from both parts of the
#'   model. Just below zero (the left limit), the probability is zero.
#'   Randomised probability integral transform (PIT) and quantile residuals
#'   use a random point in this jump. Calculating CDFs and quantiles can be
#'   slow for groups with many trials.
#'
#'   For each coefficient draw, `gratia::log_lik()` returns each group's log
#'   probability multiplied by its case weight. Groups with zero case weight
#'   or no trials contribute zero. For proportion responses, the trial totals
#'   supplied in `weights` enter the probability calculation only.
#'
#'   The family simulates counts using the same number of trials as in the
#'   fitted data. Case weights leave the distribution of each simulated count
#'   unchanged. In gratia this supports simulated QQ and worm plots and
#'   DHARMa residuals. In gratia 0.12.1, `simulate()` for GAMs and the posterior
#'   predictive panel in `appraise(ppcheck = TRUE)` are unavailable for this
#'   family because their simulation interface cannot pass trial totals.
#'
#' @section Statistical details:
#'   The family uses the brms parameterisation, with logits for `mu` and `zi`
#'   and a log link for `phi`. With probability `zi` the count is zero. With
#'   probability `1 - zi` it follows a beta-binomial distribution with Stan
#'   shape parameters `alpha = mu * phi` and `beta = (1 - mu) * phi`.
#'   [brms family reference](https://paulbuerkner.com/brms/reference/brmsfamily.html).
#'   [Stan beta-binomial reference](https://mc-stan.org/docs/functions-reference/bounded_discrete_distributions.html#beta-binomial-distribution).
#'
#'   For `m` trials, let `B` be the beta-binomial count. The predicted mean is
#'   `(1 - zi) * m * mu`, and the probability of zero is
#'   `zi + (1 - zi) * Pr(B = 0)`. The variance is
#'   `(1 - zi) * Var(B) + zi * (1 - zi) * (m * mu)^2`, where
#'   `Var(B) = m * mu * (1 - mu) * (m + phi) / (1 + phi)`.
#'
#'   Standard errors for response predictions use the delta method. The
#'   conditional deviance holds `phi` and `zi` at their fitted values and
#'   maximises the likelihood over `mu` separately for each row. The conditional
#'   null deviance fits an intercept for `mu` and keeps any offsets for `mu`.
#'   REML uses analytic likelihood derivatives through fourth order. NCV and
#'   QNCV use the BFGS optimiser to choose the smoothing parameters.
#'
#'   The fitted object stores success counts in `y`, trial totals in
#'   `family$trials` and case weights in `prior.weights`, in the order of the
#'   rows used for fitting.
#'
#' @section Custom NCV neighbourhoods:
#'   If you supply `nei`, first select the rows for the fit and remove any
#'   with missing responses, predictors, offsets or weights. Then define
#'   `nei` using row numbers in the resulting data. In mgcv 1.9-4, dropping
#'   rows with missing values can leave supplied neighbourhoods with incorrect
#'   row numbers or group sizes. The default `nei = NULL` uses the rows
#'   retained for fitting. See `vignette("family-compatibility", package =
#'   "inlaws")` for details.
#' @seealso [betabinomial()], [zinb()], [family_diagnostics]
#' @template likelihood-scale
#' @template list-offsets
#' @template ncv-jackknife
#' @export
#' @examples
#' set.seed(41)
#' n <- 480
#' # Simulate seed trays with temperature and moisture on a 0 to 1 scale.
#' trays <- data.frame(temperature = runif(n), moisture = runif(n),
#'                     seeds = sample(12:20, n, replace = TRUE))
#' mu <- plogis(-0.3 + sin(2 * pi * trays$temperature))
#' phi <- 8
#' zi <- plogis(-1.5 + 2 * trays$moisture)
#' trays$germinated <- rbinom(n, trays$seeds, rbeta(n, mu * phi, (1 - mu) * phi))
#' trays$germinated[runif(n) < zi] <- 0L
#' # Model success with a temperature smooth, use constant precision,
#' # and let the chance of a structural zero vary with moisture.
#' fit <- mgcv::gam(
#'   list(cbind(germinated, seeds - germinated) ~ s(temperature, k = 6),
#'        ~ 1, ~ moisture),
#'   data = trays, family = zibeta_binomial(), method = "REML"
#' )
#' # Expected number of seeds that germinate in each tray.
#' pars <- predict(fit, type = "response")
#' head(trays$seeds * pars[, 1] * (1 - pars[, 3]))
zibeta_binomial <- function(link = list("logit", "log", "logit")) {
  if (length(link) != 3L || any(lengths(link) != 1L) ||
      !identical(unname(unlist(link)), c("logit", "log", "logit")))
    stop('zibeta_binomial requires links "logit", "log", and "logit"', call. = FALSE)
  linfo <- lapply(link, stats::make.link)
  for (j in c(1L, 3L)) {
    linfo[[j]]$linkinv <- stats::plogis
    linfo[[j]]$mu.eta <- function(eta) stats::plogis(eta) * stats::plogis(-eta)
  }
  linfo[[2L]]$linkinv <- linfo[[2L]]$mu.eta <- function(eta) exp(eta)
  family <- structure(list(
    family = "zibeta_binomial", link = unlist(link), nlp = 3L,
    linfo = linfo, tri = mgcv::trind.generator(3L), ll = .zibb_ll,
    preinitialize = .zibb_preinitialize,
    initialize = expression({
      n <- rep.int(1, nobs)
      start <- family$init(y, x, E, weights, offset, start, family)
    }),
    init = .zibb_initialize,
    postproc = expression({
      colnames(object$fitted.values) <- c("mu", "phi", "zi")
      zibb_X <- getFromNamespace("Sl.initial.repara", "mgcv")(
        G$Sl, G$X, inverse = TRUE, cov = FALSE, both.sides = FALSE)
      object <- object$family$finish(object, zibb_X, G$offset)
    }),
    finish = .zibb_finish, residuals = .zibb_residuals, ncv = .bb_ncv,
    sandwich = function(y, X, coef, wt, family, offset = NULL) {
      family$ll(y, X, coef, wt, family, offset = offset,
                deriv = 1L, sandwich = TRUE)$lbb
    },
    gratia_diagnostics = .zibb_diagnostic_factory(),
    d2link = 1, d3link = 1, d4link = 1, ls = 1,
    available.derivs = 2L, discrete.ok = FALSE),
    class = c("general.family", "extended.family", "family"))
  .inlaws_general_family(family)
}

.zibb_preinitialize <- function(G) {
  response <- .bb_grouped_response(G, "zibeta_binomial")
  y <- response$y
  trials <- response$trials
  wt <- response$weights
  active <- wt > 0 & trials > 0
  if (!any(active & trials >= 2))
    stop("zibeta_binomial precision requires positive-weight rows with at least two trials",
         call. = FALSE)
  if (all(y[active] == 0) || all(y[active] == trials[active]))
    stop("zibeta_binomial cannot fit all-failure or all-success informative responses",
         call. = FALSE)
  if (all(y[active] > 0))
    warning("zibeta_binomial has no observed zeros; zero inflation may have a boundary estimate",
            call. = FALSE)
  if (!any(active & trials >= 3) || !any(active & y > 0 & y < trials))
    warning("zibeta_binomial has limited positive-count information to distinguish precision and zero inflation",
            call. = FALSE)

  # Store totals in the per-fit copy, after mgcv has subset the model frame.
  family <- G$family
  family$trials <- trials
  family$gratia_diagnostics <- .zibb_diagnostic_factory(trials)
  list(y = y, w = wt, family = family, offxset = G$offset)
}

.zibb_ll <- function(y, X, coef, wt, family, offset = NULL, deriv = 0,
                     d1b = 0, d2b = 0, Hp = NULL, rank = 0, fh = NULL,
                     D = NULL, eta = NULL, ncv = FALSE, sandwich = FALSE) {
  if (is.list(X)) stop("zibeta_binomial does not support discrete model matrices")
  jj <- attr(X, "lpi")
  nr <- length(y)
  trials <- family$trials
  if (length(trials) != nr)
    stop("zibeta_binomial trial totals are not aligned with the response")
  if (is.null(wt)) wt <- rep.int(1, nr)
  supplied_eta <- !is.null(eta)
  if (!supplied_eta) {
    if (length(jj) != 3L) stop("zibeta_binomial requires three linear predictors")
    eta <- matrix(0, nr, 3L)
    for (j in seq_along(jj)) {
      eta[, j] <- drop(X[, jj[[j]], drop = FALSE] %*% coef[jj[[j]]])
      if (length(offset) >= j && !is.null(offset[[j]])) eta[, j] <- eta[, j] + offset[[j]]
    }
  }
  active <- wt > 0 & trials > 0
  eta[!active, ] <- 0
  precision <- exp(eta[, 2L])
  if (any(!is.finite(eta)) || any(!is.finite(precision) | precision == 0)) {
    ans <- list(l = -Inf, l0 = ifelse(active, -Inf, 0))
    if (deriv && !supplied_eta) {
      ans$lb <- numeric(ncol(X))
      ans$lbb <- matrix(0, ncol(X), ncol(X))
    }
    return(ans)
  }
  y[!active] <- trials[!active] <- 0
  order <- if (deriv == 0L) 0L else if (deriv == 1L) 2L else if (deriv < 4L) 3L else 4L
  de <- lapply(.zibb_derivatives(y, trials, eta, order), function(x) x * wt)
  ans <- list()
  if (deriv && !supplied_eta) {
    tri <- family$tri
    ans <- .inlaws_gamlss_gh(X, jj, de$l1, de$l2, tri$i2, l3 = de$l3,
      i3 = tri$i3, l4 = de$l4, i4 = tri$i4, d1b = d1b, d2b = d2b,
      deriv = deriv - 1L, fh = fh, D = D, sandwich = sandwich)
  }
  if (ncv) ans <- c(ans, de[setdiff(names(de), "l0")])
  ans$l <- sum(de$l0)
  ans$l0 <- de$l0
  ans
}

.zibb_initialize <- function(y, x, E, wt, offset, start, family) {
  jj <- attr(x, "lpi")
  if (length(jj) != 3L) stop("zibeta_binomial requires three formulae")
  if (!is.null(start)) return(start)
  trials <- family$trials
  keep <- wt > 0 & trials > 0
  # Give the positive counts more influence on the count-component start.
  # This affects initialization only; the fit uses the original weights.
  p0 <- sum(wt[keep & y == 0]) / sum(wt[keep])
  target <- list(stats::qlogis((y + 0.5) / (trials + 1)), log(5),
                 stats::qlogis(max(0.05, p0 / 2)))
  design <- rhs <- vector("list", 3L)
  for (j in seq_along(jj)) {
    w <- sqrt(wt[keep] * if (j == 1L) ifelse(y[keep] > 0, 1, 0.1) else 1)
    a <- matrix(0, sum(keep), ncol(x))
    a[, jj[[j]]] <- x[keep, jj[[j]], drop = FALSE]
    design[[j]] <- a * w
    off <- if (length(offset) >= j && !is.null(offset[[j]])) offset[[j]] else 0
    rhs[[j]] <- (target[[j]] - rep_len(off, length(y)))[keep] * w
  }
  if (length(E) && sum(E^2) > 0)
    E <- E * 0.01 * sqrt(sum(x[keep, , drop = FALSE]^2) / sum(E^2))
  ans <- qr.coef(qr(do.call(rbind, c(design, list(E)))), c(unlist(rhs), numeric(nrow(E))))
  ans[!is.finite(ans)] <- 0
  ans
}

.zibb_saturated <- function(y, trials, eta) {
  positive <- y > 0
  sat <- numeric(length(y))
  sat[positive] <- .bb_saturated(y[positive], trials[positive], eta[positive, 2L]) -
    .bb_softplus(eta[positive, 3L])
  sat
}

.zibb_count_residuals <- function(y, trials, wt, moments, type, deviance = NULL) {
  r <- y - moments$mean
  if (type == "response") return(r)
  if (type == "deviance") return(ifelse(r < 0, -1, 1) * sqrt(deviance))
  keep <- wt > 0 & trials > 0 & (moments$variance > 0 | r != 0)
  r[keep] <- sqrt(wt[keep]) * r[keep] / sqrt(moments$variance[keep])
  r[!keep] <- 0
  r
}

.zibb_residuals <- function(object, type = c("deviance", "pearson", "scaled.pearson", "response")) {
  type <- match.arg(type)
  trials <- object$family$trials
  p <- object$fitted.values
  eta <- .inlaws_residual_eta(object)
  dev <- NULL
  if (type == "deviance") {
    dev <- .beta_cached_deviance(object, object$zibb.deviance)
    if (is.null(dev)) {
      # Use the same likelihood as the simulated diagnostic references.
      d <- .zibb_diagnostic_factory(trials)(p, object$prior.weights, 1, object$y, eta)
      return(d$diagnostic_residuals(object$y, type))
    }
  }
  moments <- .zibb_moments(p[, 1L], p[, 2L], p[, 3L], trials, eta)
  .zibb_count_residuals(object$y, trials, object$prior.weights, moments, type, dev)
}

.zibb_finish <- function(object, X, offset) {
  y <- object$y
  trials <- object$family$trials
  wt <- object$prior.weights
  keep <- wt > 0 & trials > 0
  eta <- object$linear.predictors[keep, , drop = FALSE]
  y <- y[keep]
  trials <- trials[keep]
  w <- wt[keep]
  sat <- .zibb_saturated(y, trials, eta)
  de <- .zibb_derivatives(y, trials, eta, 2L)
  object$zibb.deviance <- numeric(length(wt))
  object$zibb.deviance[keep] <- pmax(0, 2 * w * (sat - de$l0))
  object$deviance.inputs <- .beta_deviance_inputs(object)
  object$deviance <- sum(object$zibb.deviance)

  off <- if (length(offset) && !is.null(offset[[1L]])) offset[[1L]] else 0
  off <- rep_len(off, length(wt))[keep]
  null_de <- function(a, order) .zibb_derivatives(y, trials, cbind(a + off, eta[, 2:3]), order)
  null <- stats::optim(stats::weighted.mean(eta[, 1L] - off, w),
    function(a) -sum(w * null_de(a, 0L)$l0),
    function(a) -sum(w * null_de(a, 1L)$l1[, 1L]),
    method = "BFGS", control = list(reltol = 1e-10))
  object$null.deviance <- max(0, 2 * (sum(w * sat) + null$value))
  if (null$convergence != 0L)
    warning("zibeta_binomial conditional null fit did not converge", call. = FALSE)

  # Test the information for joint shifts of the three predictors and look
  # for large precision or zero-inflation standard errors across the design.
  packed <- -colSums(de$l2 * w)
  i2 <- object$family$tri$i2
  eig <- eigen(matrix(packed[i2], 3L), symmetric = TRUE, only.values = TRUE)$values
  se <- unlist(lapply(attr(X, "lpi")[2:3], function(j) {
    design <- X[keep, j, drop = FALSE]
    sqrt(pmax(0, rowSums((design %*% object$Vp[j, j, drop = FALSE]) * design)))
  }))
  if (any(!is.finite(se) | se > 5) || min(eig) <= max(1, max(abs(eig))) * 1e-10)
    warning("zibeta_binomial precision or zero inflation is weakly identified; boundary estimates and standard errors may be unreliable",
            call. = FALSE)
  object
}

.zibb_diagnostic_factory <- function(trials = NULL) {
  force(trials)
  function(mu, wt, scale, y, eta) {
    counts <- is.matrix(y) && NCOL(y) == 2L
    m <- if (counts) rowSums(y) else trials
    if (is.null(m) || length(m) != NROW(mu))
      stop("Zero-inflated beta-binomial diagnostics require trial totals in fitting order",
           call. = FALSE)
    if (is.null(eta)) eta <- cbind(stats::qlogis(mu[, 1L]), log(mu[, 2L]), stats::qlogis(mu[, 3L]))
    out <- .zibb_distribution(mu[, 1L], mu[, 2L], mu[, 3L], m, eta)
    out$p0 <- NULL
    wt <- rep_len(if (is.null(wt)) 1 else wt, length(m))
    # Deviance weights the difference between two unweighted log masses.
    # Only the pointwise likelihood includes the case weight directly.
    log_mass <- out$log_lik
    out$log_lik <- function(y) {
      if (is.matrix(y)) y <- y[, 1L]
      .inlaws_weighted_log_lik(log_mass(y), wt)
    }
    out$diagnostic_residuals <- function(y, type) {
      y <- if (is.matrix(y)) y[, 1L] else y
      dev <- NULL
      if (type == "deviance") {
        keep <- wt > 0 & m > 0
        dev <- numeric(length(m))
        sat <- .zibb_saturated(y[keep], m[keep], eta[keep, , drop = FALSE])
        dev[keep] <- pmax(0, 2 * wt[keep] * (sat - log_mass(y)[keep]))
      }
      .zibb_count_residuals(y, m, wt, out, type, dev)
    }
    out
  }
}
