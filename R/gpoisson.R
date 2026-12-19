#' Generalized Poisson family for count responses
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' A GP-1 extended family for [mgcv::gam()] and [mgcv::bam()], with a log link
#' for the mean and one fixed or estimated global dispersion parameter.
#'
#' @param theta The variance-to-mean ratio phi. `NULL` or zero estimates phi
#'   starting at two; a positive value at least one fixes phi; a negative
#'   value less than minus one estimates phi starting at `abs(theta)`.
#' @param link Only `"log"` is supported.
#' @return An `extended.family` object, including `rd`, `cdf`
#'   and `qf` distribution callbacks.
#' @details
#' With `a = mu / sqrt(phi)` and `b = 1 - 1 / sqrt(phi)`, the probability
#' of a nonnegative integer y is `a * (a + b*y)^(y-1) * exp(-a-b*y) / y!`.
#' The mean is mu and the variance is `mu * phi`. Only overdispersion is
#' estimated: phi > 1. Fixed `theta = 1` gives the exact Poisson family.
#' Underdispersion and a dispersion linear predictor are not supported.
#'
#' `gam()` supports `method = "REML"` and `"ML"`. See the NCV limitations
#' below before using `"NCV"`, `"QNCV"` or supplying `nei`.
#' With ML, omit zero-weight rows before fitting. The mgcv extended-family
#' ML penalty calculation can terminate R when a weight is zero.
#' `bam()` supports its extended-family selectors, including `"fREML"` and,
#' with `discrete = TRUE`, `"fREML"` and `"NCV"`. Supply `scale = 1` to
#' `bam()` so that `logLik()` treats the likelihood scale as fixed.
#' `getTheta(TRUE)` returns phi. `getTheta()` returns
#' `log(phi - 1)`, or `numeric(0)` for fixed Poisson (no nuisance parameter).
#' Estimation approaches
#' the Poisson boundary without automatically switching models; almost
#' Poisson or underdispersed data can give weak dispersion identification.
#' In mgcv 1.9-4, ML can fail with a LAPACK error for entirely unpenalized
#' models when individual observations have negative log-link curvature.
#' This is an mgcv zero-column SVD limitation; use REML for such models.
#'
#' Responses must be finite nonnegative integers. At least one positive
#' count must have positive weight for a finite log-mean fit. Prior weights
#' multiply likelihood contributions; they do not alter the distribution
#' used for simulation or quantiles. Offsets have their usual log-mean
#' interpretation. Deviance uses the saturated mean at fixed phi, which
#' generally differs from y. The fitting callbacks use the positive expected
#' information of the latent immigrant count as working information. It is
#' exact at the Poisson boundary.
#'
#' Distribution callbacks condition on fitted parameters. The CDF is
#' right-continuous and accepts `logp = TRUE`. Quantiles at probabilities
#' zero and one are zero and infinity for positive means; a zero mean is
#' a point mass at zero. Simulation uses a Poisson branching process.
#' CDF/quantile summation is limited to one million terms, and simulation
#' to one million generations; exhausting a limit is an error. Probabilities
#' are not renormalized after truncation. Extreme tails remain subject to
#' floating-point accuracy.
#' @references Consul, P. C. and Jain, G. C. (1973). A generalization of the
#'   Poisson distribution. Technometrics, 15, 791--799.
#'   doi:10.1080/00401706.1973.10489112.
#' @section NCV limitations:
#' When dispersion is estimated or fixed above one, `gam()` NCV and QNCV
#' require mgcv 1.9-6 or later and exactly one observation deleted per
#' neighbourhood. This includes default leave-one-out cross-validation.
#' Earlier versions can use the wrong sign in a Cholesky update when an
#' observation has negative curvature. Even a converged fit can have an
#' incorrect score. The development build labelled 1.9-6 corrects the
#' first deletion only. With several deletions the score can still depend
#' on their order, so inlaws rejects these neighbourhoods.
#'
#' These restrictions also apply to supplementary scores requested via
#' `nei`, even with `jackknife = FALSE`. Use REML or ML without `nei` if
#' the required deletion scheme is unavailable.
#' In the 1.9-6 development build, estimating dispersion with a fixed
#' smoothing parameter can also cause a dimension error in mgcv's BFGS
#' optimizer, even for leave-one-out. This is separate from the sign error.
#'
#' With `theta = 1` the model is exactly Poisson and the curvature is
#' nonnegative, so both single and multiple deletions are allowed.
#' The separate mgcv 1.9-4 restriction on `gam()` NCV and QNCV applies
#' at every dispersion. Discrete `bam()` NCV uses a separate working-model
#' criterion and remains available.
#'
#' @template ncv-neighbourhoods-extended
#' @template ncv-jackknife
#' @export
#' @examples
#' set.seed(12)
#' dat <- data.frame(x = runif(200))
#' dat$y <- gpoisson(theta = 2)$rd(exp(1 + sin(2 * pi * dat$x)))
#' fit <- mgcv::gam(y ~ s(x, k = 6), data = dat,
#'                  family = gpoisson(), method = "REML")
#' fit$family$getTheta(TRUE)
#' predict(fit, type = "response")
gpoisson <- function(theta = NULL, link = "log") {
  if (!identical(link, "log")) stop("gpoisson supports only the log link")
  if (!is.null(theta) && (!is.numeric(theta) || length(theta) != 1L ||
      !is.finite(theta) || !(theta == 0 || theta >= 1 || theta < -1)))
    stop("theta must be NULL, zero, at least one, or less than minus one")
  fixed <- !is.null(theta) && theta >= 1
  initial <- if (is.null(theta) || theta == 0) 0 else log(abs(theta) - 1)
  .gpoisson_family(initial, fixed)
}

.gpoisson_family <- function(initial, fixed) {
  .Theta <- initial
  poisson <- fixed && initial == -Inf
  getTheta <- function(trans = FALSE) {
    if (trans) return(1 + exp(.Theta))
    if (poisson) numeric(0) else .Theta
  }
  putTheta <- function(theta) {
    if (!poisson) .Theta <<- theta
  }
  dev.resids <- function(y, mu, wt, theta = NULL) {
    if (!length(theta)) theta <- .Theta
    wt <- rep_len(wt, length(y)); active <- wt > 0
    ans <- numeric(length(y))
    if (theta == -Inf) {
      ans[active] <- stats::poisson()$dev.resids(y[active], mu[active], wt[active])
    } else if (any(active)) {
      ans[active] <- 2 * wt[active] * pmax(0,
        .gpoisson_saturated(y[active], theta)[, 1] - .gpoisson_logpmf(y[active], mu[active], theta))
    }
    ans
  }
  Dd <- function(y, mu, theta, wt, level = 0) {
    if (!length(theta)) theta <- .Theta
    wt <- rep_len(wt, length(y)); active <- wt > 0
    fields <- c("Dmu", "Dmu2", "EDmu2")
    if (level > 0) fields <- c(fields, "Dth", "Dmuth", "Dmu3", "Dmu2th", "EDmu3", "EDmu2th")
    if (level > 1) fields <- c(fields, "Dmu4", "Dth2", "Dmuth2", "Dmu2th2", "Dmu3th")
    ans <- stats::setNames(lapply(fields, function(x) numeric(length(y))), fields)
    if (!any(active)) return(ans)
    ya <- y[active]; ma <- mu[active]; wa <- wt[active]
    d <- .gpoisson_lld(ya, ma, theta, level)
    map <- c(Dmu = "m", Dmu2 = "mm", Dth = "t", Dmuth = "mt",
             Dmu3 = "mmm", Dmu2th = "mmt", Dmu4 = "mmmm", Dth2 = "tt",
             Dmuth2 = "mtt", Dmu2th2 = "mmtt", Dmu3th = "mmmt")
    for (nm in intersect(names(map), fields)) ans[[nm]][active] <- -2 * wa * d[[map[[nm]]]]
    if (level > 0) {
      sat <- .gpoisson_saturated(ya, theta)
      ans$Dth[active] <- ans$Dth[active] + 2 * wa * sat[, 2]
      if (level > 1) ans$Dth2[active] <- ans$Dth2[active] + 2 * wa * sat[, 3]
    }
    # The latent Poisson immigrant count has mean c*mu. Its information is
    # positive and bounds the observed-data Fisher information from above.
    # Ordinary bam uses this working curvature to form its IRLS response.
    p <- .gpoisson_parameters(theta)
    info <- 2 * wa * p$c / ma
    ans$EDmu2[active] <- info
    if (level > 0) {
      ans$EDmu3[active] <- -2 * info / ma
      ans$EDmu2th[active] <- -p$h * info / 2
    }
    ans
  }
  ls <- function(y, w, theta, scale) {
    if (!length(theta)) theta <- .Theta
    if (length(scale) != 1L || !is.finite(scale) || scale != 1)
      stop("gpoisson likelihood scale is fixed at one")
    w <- rep_len(w, length(y)); active <- w > 0
    s <- matrix(0, length(y), 3L)
    if (any(active)) s[active, ] <- .gpoisson_saturated(y[active], theta) * w[active]
    if (poisson) return(list(ls = sum(s[, 1]), lsth1 = numeric(0),
      LSTH1 = matrix(0, length(y), 0L), lsth2 = matrix(0, 0L, 0L)))
    list(ls = sum(s[, 1]), lsth1 = sum(s[, 2]),
         LSTH1 = matrix(s[, 2], ncol = 1), lsth2 = sum(s[, 3]))
  }
  aic <- function(y, mu, theta = NULL, wt, dev) {
    if (!length(theta)) theta <- .Theta
    wt <- rep_len(wt, length(y)); active <- wt > 0
    -2 * sum(wt[active] * .gpoisson_logpmf(y[active], mu[active], theta))
  }
  variance <- function(mu) mu * getTheta(TRUE)
  rd <- function(mu, wt = 1, scale = 1) .gpoisson_random(mu, .Theta)
  cdf <- function(q, mu, wt = 1, scale = 1, logp = FALSE) {
    lp <- .gpoisson_probability(q, mu, .Theta)
    if (logp) lp else exp(lp)
  }
  qf <- function(p, mu, wt = 1, scale = 1) .gpoisson_probability(p, mu, .Theta, TRUE)
  initialize <- expression({
    if (!is.numeric(y) || is.matrix(y) || any(!is.finite(y)) ||
        any(y < 0 | y != floor(y))) stop("gpoisson requires finite nonnegative integer responses")
    if (any(!is.finite(weights)) || any(weights < 0) || !is.finite(sum(weights)))
      stop("gpoisson requires finite nonnegative weights")
    if (!any(weights > 0 & y > 0)) stop("gpoisson needs a positive count with positive weight")
    mustart <- y + (y == 0) / 6
  })
  # gam.fit4 receives nei for NCV/QNCV and for supplementary scores.
  # Check before ML/REML optimization, also for a reused setup. Discrete
  # bam has no scoreType. Only fixed phi = 1 guarantees nonnegative curvature.
  if (!poisson) initialize <- as.expression(c(
    expression(if (exists("scoreType", inherits = FALSE) &&
                   !is.null(get0("nei", inherits = FALSE))) {
      if (numeric_version(getNamespaceVersion("mgcv")) < "1.9.6")
        stop("gpoisson() GAM NCV/QNCV is unavailable before mgcv 1.9-6 ",
             "because a Cholesky update can give incorrect scores. ",
             "Use REML or ML without nei.", call. = FALSE)
      # Rncv in the 1.9-6 snapshot fixes the sign for the first deletion
      # only. Recheck subsequent deletions before lifting this restriction.
      # Each group deletes at least one row. Compare the number of deletion
      # indices with the number of groups, independently of predictions.
      if (length(nei$a) > length(nei$ma))
        stop("gpoisson() GAM NCV/QNCV requires deleting one observation ",
             "per neighbourhood. The mgcv score can depend on deletion order. ",
             "Use REML or ML without nei.", call. = FALSE)
    }),
    initialize))
  postproc <- function(family, y, prior.weights, fitted, linear.predictors, offset, intercept) {
    obj <- function(b) sum(family$dev.resids(y, exp(b + offset), prior.weights))
    null <- if (!intercept) obj(0) else {
      centre <- stats::weighted.mean(linear.predictors - offset, prior.weights)
      width <- 1
      repeat {
        opt <- stats::optimize(obj, centre + c(-width, width), tol = 1e-9)
        if (abs(opt$minimum - centre) < .95 * width) break
        width <- width * 2
        if (width > 128) stop("gpoisson null deviance optimization failed")
      }
      opt$objective
    }
    list(null.deviance = null,
         deviance = sum(family$dev.resids(y, fitted, prior.weights)))
  }
  lk <- stats::make.link("log")
  family <- structure(list(family = "Generalized Poisson", link = "log",
    linkfun = lk$linkfun, linkinv = lk$linkinv, mu.eta = lk$mu.eta,
    valideta = lk$valideta, validmu = function(mu) all(is.finite(mu) & mu > 0),
    dev.resids = dev.resids, Dd = Dd, ls = ls, aic = aic,
    initialize = initialize, postproc = postproc,
    variance = variance, n.theta = as.integer(!fixed), ini.theta = if (poisson) numeric(0) else initial,
    getTheta = getTheta, putTheta = putTheta, scale = 1, rd = rd, cdf = cdf, qf = qf),
    class = c("extended.family", "family"))
  .inlaws_diagnostic_family(.inlaws_extended_family(family, positive_ml = TRUE), "gpoisson")
}
