# qq.gam replaces y, while the NCV jackknife replaces fitted.values before
# postprocessing. Keep the inputs alongside the fitted row deviances so a
# substituted response or parameter matrix cannot reuse the original values.
.beta_deviance_inputs <- function(object) {
  list(y = object$y, mu = object$fitted.values, eta = object$linear.predictors,
       wt = object$prior.weights, trials = object$family$trials)
}

.beta_cached_deviance <- function(object, deviance) {
  if (identical(object$deviance.inputs, .beta_deviance_inputs(object))) deviance
}

# Native residuals and diagnostic draws use the same fitted parameters.
# For grouped observations y counts successes and wt is a likelihood weight.
.beta_residual_values <- function(y, mu, wt, type, trials = NULL, eta = NULL,
                                  deviance = NULL) {
  type <- match.arg(type, c("deviance", "pearson", "scaled.pearson", "response"))
  p <- mu[, 1L]
  phi <- mu[, 2L]
  if (!is.null(trials) && is.matrix(y)) {
    if (ncol(y) != 2L || !isTRUE(all(rowSums(y) == trials)))
      stop("Beta-binomial responses must match the fitted trial totals", call. = FALSE)
    y <- y[, 1L]
  }
  if (length(y) != length(p))
    stop("Supply one response per fitted observation", call. = FALSE)
  if (!is.null(trials) && any(!is.finite(y) | y != floor(y) | y < 0 | y > trials))
    stop("Supply integer success counts between zero and the trial totals", call. = FALSE)
  r <- if (is.null(trials)) y - p else y - trials * p
  if (type == "response") return(r)
  if (is.null(wt)) wt <- 1
  if (length(wt) == 1L) wt <- rep_len(wt, length(y))
  if (length(wt) != length(y)) stop("Weights must match the fitted rows", call. = FALSE)
  if (type == "deviance") {
    if (is.null(deviance)) {
      if (is.null(trials)) {
        deviance <- .betals_deviance(y, mu, wt)
      } else {
        deviance <- .bb_deviance(y, trials, wt, eta)$deviance
      }
    }
    # At a tie the saturated mean can still differ from the fitted mean.
    # Use a positive sign to preserve the row's deviance, as for zibeta_binomial.
    return(ifelse(r < 0, -1, 1) * sqrt(deviance))
  }
  variance <- if (is.null(trials)) p * (1 - p) / (1 + phi) else
    trials * p * (1 - p) * (1 + (trials - 1) / (1 + phi))
  keep <- wt > 0 & (variance > 0 | r != 0)
  r[!keep] <- 0
  r[keep] <- sqrt(wt[keep]) * r[keep] / sqrt(variance[keep])
  r
}
