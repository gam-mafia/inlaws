#' Beta-negative binomial family
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Use the beta-negative binomial in [mgcv::gam()] for count data with
#' occasional very large values. Separate formulae let you model the
#' expected count and the spread of counts.
#'
#' @param link Names of the three links, in the order mean, size and tail
#'   shape. All three must be `"log"`, so each formula models the natural
#'   logarithm of its parameter.
#' @return A `general.family` object for [mgcv::gam()], with functions for
#'   simulation, probabilities, quantiles and model checks.
#' @section Fitting a model:
#' Supply three formulae, for example `list(y ~ s(x), ~ 1, ~ 1)`. Put the
#' observed count on the left of the first formula and start the other two
#' with `~`. The first models the expected count, `mu`, for a given value
#' of `x`. The second and third model `size` and `shape`, which together
#' determine how spread out the counts are. With a smaller `shape`, the
#' probability of very large counts falls more slowly.
#'
#' Use `~ 1` to estimate a constant parameter. Each formula can have its own
#' offsets and smooth terms, and uses a separate set of coefficients. Include
#' an intercept or at least one model term in each formula.
#'
#' Use finite, whole-number counts of zero or more. At least one positive
#' count must have a positive weight. Weights must be finite and non-negative.
#' They multiply the log likelihood for each row, controlling how much that
#' row contributes to the fit. `gam()` handles missing values according to
#' its `na.action` argument.
#'
#' Use `method = "REML"` to let `gam()` choose how smooth the fitted curves
#' should be. You can also use neighbourhood cross-validation (`"NCV"`),
#' which estimates how well the model predicts observations left out in turn.
#' `"QNCV"` uses a quadratic approximation to this score. REML supports the
#' outer Newton and BFGS optimisers. NCV and QNCV use BFGS.
#'
#' @section Expected counts and predictions:
#' Use `fitted(fit)[, "mu"]` for the fitted expected counts and
#' `predict(fit, newdata = new, type = "response")[, 1L]` for expected counts
#' at new values of the predictors. The full response prediction has columns
#' in the order `mu`, `size`, `shape`. Use `type = "link"` for their
#' logarithms. With `se.fit = TRUE`, prediction standard errors describe
#' uncertainty in the estimated parameters. Response-scale standard errors
#' use the delta method.
#'
#' @section Checking the fit:
#' A response residual is the observed count minus the expected count
#' (`y - mu`). Pearson residuals also account for the fitted variance and
#' weights. For observations with positive weight,
#' `residuals(fit, type = "pearson")` gives `NA` wherever `shape <= 1`,
#' because the fitted variance is infinite there. To use
#' `gratia::appraise()` with Pearson residuals, every fitted observation
#' needs finite variance.
#'
#' Use `gratia::appraise(fit, type = "quantile")` to check observed counts
#' against their predicted distributions, including when the variance is
#' infinite. Probability integral transform (PIT) diagnostics and checks
#' based on simulated counts also work in that case.
#'
#' Deviance residuals are non-negative. The response distribution is a
#' Poisson mixture, so a Poisson model with mean equal to the observed count
#' gives the largest possible probability of that count. The deviance uses
#' this limiting model as its benchmark, with saturated log likelihood
#' `dpois(y, y, log = TRUE)`. The null deviance uses a constant for each
#' formula with an intercept and keeps all offsets.
#'
#' @section Simulating counts and finding probabilities:
#' Create a family with `fam <- beta_nb()` and get a matrix of parameters
#' with `pars <- fitted(fit)`. The columns are `mu`, `size` and `shape`
#' in that order.
#'
#' * `fam$rd(pars)` simulates one count per row.
#' * `fam$cdf(10, pars)` gives the probability of a count of 10 or fewer.
#'   Set `lower.tail = FALSE` for the probability of a count above 10
#'   and `logp = TRUE` for the log probability.
#' * `fam$qf(.95, pars)` gives the 95th percentile, the smallest count
#'   with at least 95% probability at or below it. Use `lower.tail = FALSE`
#'   to give an upper-tail probability and `log.p = TRUE` to give it
#'   on the log scale.
#'
#' For `cdf()` and `qf()`, use one count or probability for all rows or
#' supply one per row. You can pass several counts or probabilities for
#' a single parameter row.
#'
#' The quantile function returns `Inf` above `2^53`, where R runs out of
#' consecutive integers it can represent exactly. Simulated counts can
#' also return `Inf` if they exceed R's numeric range. For some extreme
#' parameter values, the probability calculation can fail. Stan's `beta`
#' (`mu * shape / size`) must be representable in R as a positive, finite
#' number.
#'
#' @section Choosing rows for cross-validation:
#' NCV and QNCV leave out one observation at a time by default. Use `nei`
#' to choose groups of rows to leave out. You can score predictions for a
#' different set of rows from the ones you leave out. In mgcv 1.9-4, `gam()` can
#' misalign these groups when it drops rows with missing values. This can
#' also happen when you use `nei` with REML. For custom groups, select the
#' rows you want to use and remove rows with missing responses, predictors,
#' offsets or weights before numbering the rows for `nei`. See
#' `vignette("family-compatibility", package = "inlaws")` for version details.
#'
#' @section Distribution and Stan parameters:
#' In Stan's `beta_neg_binomial(r, alpha, beta)`, `r` is `size`,
#' `alpha = 1 + shape` and `beta = mu * shape / size`.
#' If the success probability `P` has a beta distribution with parameters
#' `alpha` and `beta`, then the count given `P` has a negative binomial
#' distribution with size `size` and success probability `P`.
#' This gives a power-law upper tail. For large counts `y`, the probability
#' of exactly `y` is approximately a constant times `y^(-shape - 2)`.
#'
#' To convert from Stan, use `shape = alpha - 1` and
#' `mu = r * beta / (alpha - 1)`, the conditional mean. Modelling the
#' mean requires `alpha > 1`.
#' The variance is finite for `shape > 1` (`alpha > 2`), where it equals
#' `mu * (1 + mu / size) * (shape + size) / (shape - 1)`.
#'
#' For fixed mean and shape, replacing `size` with `mu * shape / size`
#' gives the same count probabilities. If the formula for `size` allows
#' both, the two sets of fitted sizes describe the same distribution. It
#' can be hard to estimate size precisely when these values are close
#' together or when the distribution is close to a simpler count model.
#' @references Stan Functions Reference,
#'   [Beta negative binomial distribution](https://mc-stan.org/docs/functions-reference/unbounded_discrete_distributions.html#beta-negative-binomial-distribution).
#' @seealso [family_diagnostics], [nbls()]
#' @template likelihood-scale
#' @template list-offsets
#' @template ncv-jackknife
#' @export
#' @examples
#' set.seed(43)
#' dat <- data.frame(x = runif(900))
#' fam <- beta_nb()
#'
#' # Simulate counts whose expected value varies with x.
#' pars <- cbind(mu = exp(2 + sin(2 * pi * dat$x)), size = 1.4, shape = 0.8)
#' dat$y <- fam$rd(pars)
#'
#' # Model the expected count as a smooth curve and estimate constant size
#' # and shape.
#' fit <- mgcv::gam(list(y ~ s(x, k = 6), ~ 1, ~ 1), data = dat,
#'                  family = fam, method = "REML")
#'
#' # Predict expected counts at three new values of x.
#' new <- data.frame(x = c(0.25, 0.5, 0.75))
#' predict(fit, newdata = new, type = "response")[, 1L]
#'
#' # Find the chance of a count above 10 at the first observed x.
#' fam$cdf(10, fitted(fit)[1L, , drop = FALSE], lower.tail = FALSE)
beta_nb <- function(link = list("log", "log", "log")) {
  link <- unlist(link, use.names = FALSE)
  if (!identical(link, rep("log", 3L)))
    stop('beta_nb requires three "log" links')
  linfo <- lapply(link, function(x) {
    lk <- stats::make.link(x)
    lk$linkinv <- lk$mu.eta <- exp
    lk
  })
  family <- structure(list(
    family = "beta_nb", link = link, nlp = 3L, linfo = linfo,
    tri = mgcv::trind.generator(3L), ll = .beta_nb_ll, ncv = .inlaws_gamlss_ncv,
    init = .beta_nb_init, null.deviance = .beta_nb_null_deviance,
    initialize = expression({
      n <- rep.int(1, nobs)
      start <- family$init(y, x, E, weights, offset, start)
    }),
    postproc = expression({
      colnames(object$fitted.values) <- c("mu", "size", "shape")
      object$deviance <- sum(object$family$dev.resids(
        object$y, object$fitted.values, object$prior.weights))
      # gam() attaches the formula metadata to object after postproc.
      object$null.deviance <- object$family$null.deviance(object, G$offset, G$assign)
    }),
    residuals = .beta_nb_residuals, predict = .beta_nb_predict,
    dev.resids = .beta_nb_deviance,
    sandwich = function(y, X, coef, wt, family, offset = NULL)
      family$ll(y, X, coef, wt, family, offset, deriv = 1L, sandwich = TRUE)$lbb,
    rd = function(mu, wt = NULL, scale = NULL) {
      stan <- .beta_nb_stan_parameters(mu)
      .beta_nb_draw(stan[, 1L], stan[, 2L], stan[, 3L])
    },
    cdf = function(q, mu, wt = NULL, scale = NULL, logp = FALSE, lower.tail = TRUE) {
      stan <- .beta_nb_stan_parameters(mu)
      .beta_nb_cdf(q, stan[, 1L], stan[, 2L], stan[, 3L], lower.tail = lower.tail, log.p = logp)
    },
    qf = function(p, mu, wt = NULL, scale = NULL, lower.tail = TRUE, log.p = FALSE) {
      stan <- .beta_nb_stan_parameters(mu)
      .beta_nb_quantile(p, stan[, 1L], stan[, 2L], stan[, 3L], lower.tail = lower.tail, log.p = log.p)
    },
    d2link = 1, d3link = 1, d4link = 1, ls = 1, scale = 1,
    no.r.sq = TRUE, available.derivs = 2L, discrete.ok = FALSE
  ), class = c("general.family", "extended.family", "family"))
  .inlaws_general_family(.inlaws_diagnostic_family(family, "beta_nb"))
}

.beta_nb_parameters <- function(mu) {
  if (!is.matrix(mu) || !is.numeric(mu) || ncol(mu) != 3L)
    stop("beta_nb parameters must be a numeric matrix with mu, size and shape columns")
  if (any(!is.na(mu) & (!is.finite(mu) | mu <= 0)))
    stop("beta_nb requires finite positive mu, size and shape")
}

.beta_nb_stan_parameters <- function(mu) {
  .beta_nb_parameters(mu)
  stan <- exp(.beta_nb_stan_log_parameters(log(mu)))
  beta <- stan[, 3L]
  if (any(!is.na(beta) & (!is.finite(beta) | beta <= 0)))
    stop("beta_nb parameters give a Stan beta outside floating-point range")
  stan
}

.beta_nb_ll <- function(y, X, coef, wt, family, offset = NULL, deriv = 0,
                        d1b = 0, d2b = 0, Hp = NULL, rank = 0, fh = NULL,
                        D = NULL, eta = NULL, ncv = FALSE, sandwich = FALSE) {
  supplied <- !is.null(eta)
  jj <- attr(X, "lpi")
  if (!supplied) eta <- .inlaws_gamlss3_eta(X, coef, offset, family$family)
  wt <- rep_len(if (is.null(wt)) 1 else wt, length(y))
  active <- wt > 0
  eta[!active, ] <- 0
  y[!active] <- 0
  pars <- exp(eta)
  bad <- list(l = -Inf, l0 = ifelse(active, -Inf, 0))
  if (any(!is.finite(pars) | pars <= 0)) return(bad)
  order <- if (!deriv) 0L else if (deriv == 1L) 2L else if (deriv < 4L) 3L else 4L
  z <- .beta_nb_mean_deriv(y, eta, wt, order)
  if (!all(vapply(z, function(x) all(is.finite(x)), logical(1)))) return(bad)
  ret <- list(l = z$l, l0 = wt * z$l0)
  tri <- family$tri
  if (deriv && !supplied) ret <- c(ret, .inlaws_gamlss_gh(
    X, jj, z$l1, z$l2, tri$i2, l3 = z$l3, i3 = tri$i3, l4 = z$l4,
    i4 = tri$i4, d1b = d1b, d2b = d2b, deriv = deriv - 1L,
    fh = fh, D = D, sandwich = sandwich))
  if (ncv && deriv) ret <- c(ret, z[paste0("l", seq_len(order))])
  ret
}

.beta_nb_init <- function(y, X, E, wt, offset, start) {
  if (!is.matrix(X)) stop("beta_nb requires ordinary model matrices")
  jj <- attr(X, "lpi")
  if (length(jj) != 3L) stop("beta_nb requires three formulae")
  if (any(lengths(jj) == 0L) || anyDuplicated(unlist(jj)))
    stop("beta_nb requires a nonempty, separate coefficient block for each predictor")
  if (!is.numeric(y) || !is.null(dim(y)) || any(!is.finite(y) | y < 0 | y != floor(y)))
    stop("beta_nb requires a finite nonnegative integer response vector")
  if (any(!is.finite(wt) | wt < 0) || !is.finite(sum(wt)) || !any(wt > 0))
    stop("beta_nb requires finite nonnegative weights with positive total")
  keep <- wt > 0
  if (!any(y[keep] > 0)) stop("beta_nb requires at least one positive count with positive weight")
  if (!is.null(start)) {
    if (length(start) != ncol(X) || any(!is.finite(start)))
      stop("invalid beta_nb starting coefficients")
    return(start)
  }
  off <- .beta_nb_offsets(offset, keep)
  w <- sqrt(wt[keep])
  # The log-count center is robust to large counts. Start with size below
  # sqrt(mu * shape), away from the equivalent Stan sizes at equality.
  center <- stats::weighted.mean(log1p(y[keep]), wt[keep])
  log_mu <- max(log(.25), min(log(100), log(2) + center + log(-expm1(-center))))
  log_shape <- log(1.5)
  log_size <- min(log(.75), (log_mu + log_shape) / 2 - log(2))
  targets <- c(log_mu, log_size, log_shape)
  start <- numeric(ncol(X))
  for (j in seq_along(jj)) {
    x <- X[keep, jj[[j]], drop = FALSE] * w
    e <- E[, jj[[j]], drop = FALSE]
    if (length(e) && sum(e^2) > 0) e <- e * (.01 * sqrt(sum(x^2) / sum(e^2)))
    b <- qr.coef(qr(rbind(x, e)), c((targets[j] - off[, j]) * w, rep(0, nrow(e))))
    b[is.na(b)] <- 0
    start[jj[[j]]] <- b
  }
  start
}

.beta_nb_offsets <- function(offset, keep) {
  n <- sum(keep)
  off <- vapply(seq_len(3L), function(j) {
    if (length(offset) < j || is.null(offset[[j]])) return(numeric(n))
    rep_len(offset[[j]], length(keep))[keep]
  }, numeric(n))
  matrix(off, nrow = n, ncol = 3L)
}

.beta_nb_predict <- function(family, se = FALSE, eta = NULL, y = NULL, X = NULL,
                             beta = NULL, off = NULL, Vb = NULL) {
  if (is.null(eta)) eta <- .inlaws_gamlss3_eta(X, beta, off, family$family) else se <- FALSE
  fit <- exp(eta)
  colnames(fit) <- c("mu", "size", "shape")
  out <- list(fit = fit)
  if (se) {
    jj <- attr(X, "lpi")
    out$se.fit <- fit
    for (j in seq_along(jj)) {
      x <- X[, jj[[j]], drop = FALSE]
      v <- rowSums((x %*% Vb[jj[[j]], jj[[j]], drop = FALSE]) * x)
      out$se.fit[, j] <- fit[, j] * sqrt(pmax(0, v))
    }
  }
  out
}

.beta_nb_deviance <- function(y, mu, wt) {
  wt <- rep_len(if (is.null(wt)) 1 else wt, length(y))
  keep <- wt > 0
  out <- numeric(length(y))
  yy <- y[keep]
  stan <- exp(.beta_nb_stan_log_parameters(log(mu[keep, , drop = FALSE])))
  log_prob <- .beta_nb_log_mass(yy, stan[, 1L], stan[, 2L], stan[, 3L])
  out[keep] <- pmax(0, 2 * wt[keep] * (stats::dpois(yy, yy, log = TRUE) - log_prob))
  out
}

.beta_nb_null_deviance <- function(object, offset, assignments = object$assign) {
  keep <- object$prior.weights > 0
  off <- .beta_nb_offsets(offset, keep)
  wt <- object$prior.weights[keep]
  y <- object$y[keep]
  # Term zero identifies an intercept retained in the design matrix, even
  # when drop.intercept overrides the intercept specified in a formula.
  has_intercept <- vapply(assignments, function(a) 0L %in% a, logical(1))
  if (!any(has_intercept)) return(sum(.beta_nb_deviance(y, exp(off), wt)))
  start <- colSums((object$linear.predictors[keep, , drop = FALSE] - off) *
    (wt / sum(wt)))
  evaluate <- function(par) {
    initial <- numeric(3L)
    initial[has_intercept] <- par
    eta <- sweep(off, 2L, initial, `+`)
    mu <- exp(eta)
    if (any(!is.finite(mu) | mu <= 0)) return(Inf)
    ll <- .beta_nb_mean_deriv(y, eta, wt, order = 0L)$l
    if (is.finite(ll)) -ll else Inf
  }
  # Start from the fitted predictors. At unit mean and shape, symmetry in
  # size and 1/size makes log size zero stationary even at a likelihood
  # minimum. Retry from zero if BFGS stalls in a flat tail and fails to
  # improve on the offsets alone.
  fit_from <- function(par) stats::optim(par, evaluate, method = "BFGS",
    control = list(reltol = 1e-9, maxit = 200L))
  fit <- fit_from(start[has_intercept])
  zero <- numeric(sum(has_intercept))
  baseline <- evaluate(zero)
  if (is.finite(baseline) && (fit$convergence != 0L || baseline < fit$value)) {
    retry <- fit_from(zero)
    if (retry$value < fit$value) fit <- retry
  }
  if (fit$convergence != 0L) warning("beta_nb null-deviance optimization did not converge")
  max(0, 2 * (sum(wt * stats::dpois(y, y, log = TRUE)) + fit$value))
}

.beta_nb_residuals <- function(object, type = c("deviance", "pearson", "response", "scaled.pearson"), ...) {
  type <- match.arg(type)
  mu <- object$fitted.values
  moments <- .beta_nb_moments(mu[, 1L], mu[, 2L], mu[, 3L])
  .beta_nb_response_residuals(object$y, mu, object$prior.weights, moments, type)
}

.beta_nb_response_residuals <- function(y, mu, wt, moments, type) {
  if (type == "deviance") return(sqrt(.beta_nb_deviance(y, mu, wt)))
  r <- y - moments$mean
  r[!is.finite(moments$mean)] <- NA_real_
  if (type == "response") return(r)
  wt <- rep_len(if (is.null(wt)) 1 else wt, length(y))
  usable <- is.finite(moments$variance) & moments$variance > 0
  r[usable] <- r[usable] * sqrt(wt[usable] / moments$variance[usable])
  r[!usable] <- NA_real_
  r[wt == 0] <- 0
  r
}

.beta_nb_diagnostics <- function(family, mu, wt, scale) {
  .beta_nb_parameters(mu)
  moments <- .beta_nb_moments(mu[, 1L], mu[, 2L], mu[, 3L])
  cdf <- function(q, log_p = FALSE, lower_tail = TRUE)
    family$cdf(q, mu, wt, scale, logp = log_p, lower.tail = lower_tail)
  c(moments, list(
    continuous = FALSE,
    mean_available = all(is.finite(moments$mean)),
    variance_available = all(is.finite(moments$variance) & moments$variance > 0),
    moment_reason = "Beta-negative binomial variances require shape > 1 (Stan alpha > 2).",
    cdf = cdf,
    cdf_left = function(q, log_p = FALSE, lower_tail = TRUE)
      cdf(ceiling(q) - 1, log_p, lower_tail),
    qf = function(p, log_p = FALSE, lower_tail = TRUE)
      family$qf(p, mu, wt, scale, log.p = log_p, lower.tail = lower_tail),
    rd = function() family$rd(mu, wt, scale),
    diagnostic_residuals = function(y, type)
      .beta_nb_response_residuals(y, mu, wt, moments, type)
  ))
}
