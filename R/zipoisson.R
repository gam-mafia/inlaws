#' Zero-inflated Poisson family
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Fit a mixture of a point mass at zero and a Poisson count distribution.
#' Separate additive predictors model the Poisson mean `lambda` and the
#' structural-zero probability `pi`, using log and logit links respectively.
#'
#' @param link Links for `lambda` and `pi`, in that order. Only
#'   `list("log", "logit")` is supported.
#' @return A `general.family` object for [mgcv::gam()].
#' @details
#' Supply two formulae in a list, with the response in the first. Use `~ 1`
#' for a constant parameter. Both predictors can contain offsets. In the
#' Poisson component, zero can occur by sampling. The total probability of
#' zero is `pi + (1 - pi) * exp(-lambda)`, combining structural and sampling
#' zeros. At a positive count `y`, the probability is
#' `(1 - pi) * dpois(y, lambda)`. The complete response mean is
#' `(1 - pi) * lambda` and its variance is `(1 - pi) * lambda * (1 + pi * lambda)`.
#'
#' Fitted values and `predict(type = "response")` give `lambda` and `pi`, in
#' that order. Response prediction standard errors use the delta method on
#' each parameter. Link predictions are on the log and logit scales. The
#' `rd`, `cdf` and `qf` callbacks accept the two-column parameter matrix.
#' [Native gratia diagnostics][family_diagnostics] use both parameters for
#' response moments, simulation, CDFs and CDF left limits.
#'
#' Response residuals are observed counts minus the complete response mean.
#' Pearson residuals use the complete response variance. Deviance residuals
#' compare to the observation-wise saturated likelihood, with the maximum
#' mass at a positive count attained by a Poisson distribution with mean
#' equal to that count. Null deviance fits two constant predictors plus any
#' supplied offsets. Prior weights multiply the log likelihood and the
#' squared Pearson and deviance residuals. Simulations use the fitted
#' distribution for each row independently of its prior weight.
#'
#' `gam()` supports REML, NCV and QNCV. NCV evaluates the likelihood at
#' the approximate held-out predictors, and QNCV uses a local quadratic
#' approximation to that likelihood. Supply finite nonnegative integer
#' counts and finite nonnegative prior weights. The positive-weight data
#' must contain at least one positive count. The Poisson limit (`pi` close
#' to zero) and few positive counts can make the zero-inflation predictor
#' weakly identified.
#'
#' The parameterization matches `brms::zero_inflated_poisson()`. In mgcv's
#' hurdle families [mgcv::ziplss()] and [mgcv::ziP()], the zero and positive
#' parts use a presence probability and a zero-truncated Poisson distribution.
#' For this mixture, the equivalent presence probability at a given pair
#' of parameters is `(1 - pi) * (1 - exp(-lambda))`. It depends on both
#' predictors. Its upper bound is the Poisson presence probability
#' `1 - exp(-lambda)`, which a hurdle model can exceed. `ziplss()` models
#' presence with a separate predictor, while `ziP()` ties it to the Poisson
#' mean.
#'
#' @seealso [zinb()], [mgcv::ziplss()], [family_diagnostics]
#' @references
#'   [Stan User's Guide: Zero-inflated and hurdle models](https://mc-stan.org/docs/stan-users-guide/finite-mixtures.html#zero-inflated-and-hurdle-models).
#'   [brms family reference](https://paulbuerkner.com/brms/reference/brmsfamily.html).
#' @template likelihood-scale
#' @template list-offsets
#' @template ncv-neighbourhoods
#' @template ncv-jackknife
#' @export
#' @examples
#' set.seed(39)
#' dat <- data.frame(x = runif(400), z = runif(400))
#' lambda <- exp(1.3 + sin(2 * pi * dat$x))
#' zero <- plogis(-0.5 + cos(2 * pi * dat$z))
#' dat$y <- rbinom(nrow(dat), 1, 1 - zero) * rpois(nrow(dat), lambda)
#' fit <- mgcv::gam(list(y ~ s(x, k = 8), ~ s(z, k = 8)),
#'                  data = dat, family = zipoisson(), method = "REML")
#' head(fitted(fit))
#' head(residuals(fit, type = "response"))
zipoisson <- function(link = list("log", "logit")) {
  if (length(link) != 2L || !identical(link[[1L]], "log") || !identical(link[[2L]], "logit"))
    stop('zipoisson requires a "log" link for lambda and a "logit" link for pi',
         call. = FALSE)
  linfo <- lapply(link, stats::make.link)
  # Use the exact inverse links, including near the boundaries where
  # make.link() floors the probabilities or the mean.
  linfo[[1L]]$linkinv <- linfo[[1L]]$mu.eta <- exp
  linfo[[2L]]$linkinv <- stats::plogis
  linfo[[2L]]$mu.eta <- function(eta) stats::plogis(eta) * stats::plogis(-eta)
  family <- structure(list(family = "zipoisson", link = c("log", "logit"),
    nlp = 2L, linfo = linfo, tri = mgcv::trind.generator(2),
    ll = .zip_ll, ncv = .inlaws_gamlss_ncv,
    preinitialize = function(G) list(offxset = G$offset),
    initialize = expression({
      n <- rep.int(1, nobs)
      start <- family$init(y, x, E, weights, offset, start)
    }),
    init = .zip_initialize,
    postproc = expression({
      colnames(object$fitted.values) <- c("lambda", "pi")
      object$deviance <- sum(object$family$deviance(object$y,
        object$prior.weights, object$linear.predictors))
      object$null.deviance <- object$family$null.deviance(object, G$offset)
    }),
    predict = .zip_predict, residuals = .zip_residuals,
    deviance = .zip_deviance, null.deviance = .zip_null_deviance,
    dev.resids = function(y, mu, wt)
      .zip_deviance(y, wt, cbind(log(mu[, 1L]), stats::qlogis(mu[, 2L]))),
    sandwich = function(y, X, coef, wt, family, offset = NULL)
      family$ll(y, X, coef, wt, family, offset, deriv = 1L, sandwich = TRUE)$lbb,
    rd = .zip_rd, cdf = .zip_cdf, qf = .zip_qf,
    gratia_diagnostics = .zip_diagnostics,
    d2link = 1, d3link = 1, d4link = 1, ls = 1, scale = 1,
    available.derivs = 2L, discrete.ok = FALSE),
    class = c("general.family", "extended.family", "family"))
  .inlaws_general_family(family)
}

.zip_offset <- function(offset, j, n) {
  if (length(offset) >= j && length(offset[[j]])) rep_len(offset[[j]], n) else numeric(n)
}

.zip_eta <- function(X, coef, offset) {
  jj <- attr(X, "lpi")
  if (length(jj) != 2L) stop("zipoisson requires two linear predictors", call. = FALSE)
  eta <- matrix(0, nrow(X), 2L)
  for (j in seq_along(jj)) {
    eta[, j] <- drop(X[, jj[[j]], drop = FALSE] %*% coef[jj[[j]]]) +
      .zip_offset(offset, j, nrow(X))
  }
  eta
}

.zip_ll <- function(y, X, coef, wt, family, offset = NULL, deriv = 0,
                    d1b = 0, d2b = 0, Hp = NULL, rank = 0, fh = NULL,
                    D = NULL, eta = NULL, ncv = FALSE, sandwich = FALSE) {
  if (is.list(X)) stop("zipoisson requires ordinary model matrices", call. = FALSE)
  supplied_eta <- !is.null(eta)
  if (!supplied_eta) eta <- .zip_eta(X, coef, offset)
  w <- rep_len(if (is.null(wt)) 1 else wt, length(y))
  active <- w > 0
  # Inactive rows never contribute, even if their offsets cause overflow.
  eta[!active, ] <- 0
  y[!active] <- 0
  bad <- function() list(l = -Inf, l0 = ifelse(active, -Inf, 0),
    lb = numeric(length(coef)), lbb = matrix(0, length(coef), length(coef)))
  if (any(!is.finite(eta)) || any(!is.finite(exp(eta[, 1L])))) return(bad())
  order <- if (deriv == 0L) 0L else if (deriv == 1L) 2L else if (deriv < 4L) 3L else 4L
  de <- lapply(.zip_derivatives(y, eta, order), function(x) w * x)
  l <- sum(de$l0)
  if (!is.finite(l) || !all(vapply(de, function(x) all(is.finite(x)), logical(1)))) return(bad())
  ret <- list()
  if (deriv && !supplied_eta) {
    tri <- family$tri
    ret <- .inlaws_gamlss_gh(X, attr(X, "lpi"), de$l1, de$l2, tri$i2,
      l3 = de$l3, i3 = tri$i3, l4 = de$l4, i4 = tri$i4,
      d1b = d1b, d2b = d2b, deriv = deriv - 1L, fh = fh, D = D, sandwich = sandwich)
  }
  if (ncv) ret <- c(ret, de[-1L])
  ret$l0 <- de$l0
  ret$l <- l
  ret
}

.zip_initialize <- function(y, X, E, wt, offset, start) {
  if (!is.numeric(y) || !is.null(dim(y)) || any(!is.finite(y) | y < 0 | y != floor(y)))
    stop("zipoisson requires finite nonnegative integer counts", call. = FALSE)
  wt <- rep_len(if (is.null(wt)) 1 else wt, length(y))
  if (any(!is.finite(wt) | wt < 0) || !is.finite(sum(wt)) || !any(wt > 0))
    stop("zipoisson requires finite nonnegative weights with a positive total", call. = FALSE)
  keep <- wt > 0
  if (!any(y[keep] > 0)) stop("zipoisson cannot fit an all-zero positive-weight response",
                              call. = FALSE)
  jj <- attr(X, "lpi")
  if (length(jj) != 2L) stop("zipoisson requires two linear predictors", call. = FALSE)
  if (!is.null(start)) return(start)

  # Fit both blocks together so shared coefficients receive one start. Give
  # zeros little weight in the mean start, and begin with about half the
  # observed zero proportion assigned to the structural-zero component.
  zero <- y[keep] == 0
  pi_start <- (sum(wt[keep] * zero) + 0.5) / (2 * (sum(wt[keep]) + 1))
  target <- list(log(pmax(y[keep], 0.5)), rep(stats::qlogis(pi_start), sum(keep)))
  design <- rhs <- vector("list", length(jj))
  for (j in seq_along(jj)) {
    w <- sqrt(wt[keep])
    if (j == 1L) w[zero] <- w[zero] * sqrt(0.05)
    block <- matrix(0, sum(keep), ncol(X))
    block[, jj[[j]]] <- X[keep, jj[[j]], drop = FALSE]
    design[[j]] <- block * w
    rhs[[j]] <- (target[[j]] - .zip_offset(offset, j, length(y))[keep]) * w
  }
  if (length(E) && sum(E^2) > 0)
    E <- E * (0.01 * sqrt(sum(X[keep, , drop = FALSE]^2) / sum(E^2)))
  ans <- qr.coef(qr(rbind(design[[1L]], design[[2L]], E)),
    c(rhs[[1L]], rhs[[2L]], rep(0, nrow(E))))
  ans[!is.finite(ans)] <- 0
  ans
}

.zip_predict <- function(family, se = FALSE, eta = NULL, y = NULL, X = NULL,
                         beta = NULL, off = NULL, Vb = NULL) {
  if (is.null(eta)) eta <- .zip_eta(X, beta, off) else se <- FALSE
  fit <- cbind(lambda = exp(eta[, 1L]), pi = stats::plogis(eta[, 2L]))
  if (!se) return(list(fit = fit))
  jj <- attr(X, "lpi")
  se_fit <- fit
  for (j in seq_along(jj)) {
    x <- X[, jj[[j]], drop = FALSE]
    variance <- rowSums((x %*% Vb[jj[[j]], jj[[j]], drop = FALSE]) * x)
    se_fit[, j] <- family$linfo[[j]]$mu.eta(eta[, j]) * sqrt(pmax(variance, 0))
  }
  list(fit = fit, se.fit = se_fit)
}

.zip_deviance <- function(y, wt, eta) {
  wt <- rep_len(if (is.null(wt)) 1 else wt, length(y))
  active <- wt > 0
  ans <- numeric(length(y))
  yy <- y[active]
  ell <- .zip_derivatives(yy, eta[active, , drop = FALSE], 0L)$l0
  ans[active] <- pmax(0, 2 * wt[active] * (stats::dpois(yy, yy, log = TRUE) - ell))
  ans
}

.zip_residual_values <- function(y, wt, mu, eta, type) {
  type <- match.arg(type, c("deviance", "pearson", "response", "scaled.pearson"))
  if (type == "response") return(y - .zip_moments(mu, eta)$mean)
  wt <- rep_len(if (is.null(wt)) 1 else wt, length(y))
  active <- wt > 0
  ans <- numeric(length(y))
  w <- wt[active]
  mu <- mu[active, , drop = FALSE]
  if (!is.null(eta)) eta <- eta[active, , drop = FALSE]
  pars <- .zip_parameters(mu, eta)
  log_mean <- pars$log_lambda + pars$log_count
  y <- y[active]
  r <- y - exp(log_mean)
  if (type == "deviance") {
    if (is.null(eta)) eta <- cbind(log(mu[, 1L]), stats::qlogis(mu[, 2L]))
    ans[active] <- ifelse(r < 0, -1, 1) * sqrt(.zip_deviance(y, w, eta))
  } else {
    log_sd <- (log_mean + .bb_softplus(pars$log_lambda + pars$log_pi)) / 2
    log_weight <- log(w) / 2
    value <- sign(r) * exp(log_weight + log(abs(r)) - log_sd)
    zero <- which(y == 0)
    # Evaluate the ratio before exponentiating quantities that can underflow.
    value[zero] <- -exp(log_weight[zero] + log_mean[zero] - log_sd[zero])
    value[which(y == 0 & log_mean == -Inf)] <- 0
    ans[active] <- value
  }
  ans
}

.zip_residuals <- function(object, type = "deviance", ...) {
  mu <- object$fitted.values
  eta <- object$linear.predictors
  # mgcv can substitute held-out fitted values for jackknife calculations.
  # Otherwise retain eta to preserve probabilities rounded to 0 or 1 in mu.
  if (!is.null(eta) && !isTRUE(all(mu[, 1L] == exp(eta[, 1L]) &
    mu[, 2L] == stats::plogis(eta[, 2L])))) eta <- NULL
  .zip_residual_values(object$y, object$prior.weights, mu, eta, type)
}

.zip_null_deviance <- function(object, offset) {
  keep <- object$prior.weights > 0
  y <- object$y[keep]
  w <- object$prior.weights[keep]
  off <- cbind(.zip_offset(offset, 1L, length(keep))[keep],
               .zip_offset(offset, 2L, length(keep))[keep])
  initial <- c(log(stats::weighted.mean(y[y > 0], w[y > 0])),
    stats::qlogis((sum(w[y == 0]) + 0.5) / (2 * (sum(w) + 1))))
  initial <- initial - c(stats::weighted.mean(off[, 1L], w),
                        stats::weighted.mean(off[, 2L], w))
  predictors <- function(b) sweep(off, 2L, b, "+")
  objective <- function(b) {
    eta <- predictors(b)
    if (any(!is.finite(eta)) || any(!is.finite(exp(eta[, 1L])))) return(Inf)
    -sum(w * .zip_derivatives(y, eta, 0L)$l0)
  }
  gradient <- function(b) -colSums(w * .zip_derivatives(y, predictors(b), 1L)$l1)
  if (!is.finite(objective(initial))) initial[1L] <- log(max(y)) - max(off[, 1L])
  fit <- stats::optim(initial, objective, gradient, method = "BFGS",
    control = list(reltol = 1e-10, maxit = 200))
  if (fit$convergence != 0L) warning("zipoisson null-deviance optimization did not converge",
                                    call. = FALSE)
  sum(.zip_deviance(y, w, predictors(fit$par)))
}
