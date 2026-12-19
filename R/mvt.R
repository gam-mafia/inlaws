#' Student-t models for several continuous responses
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Use this family in [mgcv::gam()] to fit several measurements made on the
#' same observations. For example, you could model the length and mass of
#' animals together. Supply a numeric matrix with one row per observation and
#' one column per measurement.
#'
#' Each response column has its own location (centre) and scale (spread).
#' The degrees of freedom control how often extreme values occur. Smaller
#' values make extreme observations more likely, and all measurements in a
#' row share the same degrees of freedom. The model also estimates how the
#' measurements in the same row tend to vary together after accounting for
#' their predictors.
#' @param D Number of response columns. Give a whole number of at least two.
#' @param min.df Lower bound for the degrees of freedom. Use a finite number
#'   greater than or equal to zero. The default of 3 ensures that the fitted
#'   distribution has a finite mean and covariance.
#' @return An mgcv `general.family` for `gam()`, with joint simulation and
#'   model checks through gratia.
#' @details Give `gam()` a list of formulas in this order.
#'
#' 1. One formula for the centre of each response column, in column order.
#'    Put the full matrix response on the left of the first formula.
#' 2. One formula for the log of each scale, in the same column order.
#' 3. One formula for the degrees of freedom shared by the responses.
#' 4. One `~ 1` formula for each pair of response columns, for a total of
#'    `D * (D - 1) / 2`. These formulas estimate a single residual correlation
#'    matrix for all observations. Use separate intercepts without covariates
#'    or offsets. The intercepts work together to determine the correlations.
#'
#' The location, scale and degrees-of-freedom formulas can include smooth
#' terms and offsets. Give each formula its own coefficients. An intercept-only
#' formula such as `~ 1` fits a constant value across all observations.
#'
#' For two responses, `list(y ~ s(x), ~ x, ~ 1, ~ 1, ~ 1, ~ 1)` models
#' the first centre with a smooth curve and the second with a straight line.
#' It fits constant scales, degrees of freedom and correlation.
#'
#' `gam()` handles missing values according to `na.action`. The response
#' values used for fitting must be finite. Weights default to one per row.
#' Use finite, non-negative weights and give at least `D + 1` rows positive
#' weight after missing values have been handled. Each weight multiplies the
#' log likelihood for the entire response row.
#'
#' @section Predictions, simulation and model checks:
#' `predict(fit, type = "response")` returns the fitted centres in response
#' column order. These are the medians, and they also equal the means where
#' the degrees of freedom exceed 1. Use `se.fit = TRUE` for standard errors
#' of the estimated centres.
#'
#' `predict(fit, type = "link")` and `fitted(fit)` return all the linear
#' predictors in formula order. Find the fitted correlation matrix in
#' `fit$family$data$correlation`.
#'
#' Use `fit$family$rd(fitted(fit))` to simulate all measurements in each row
#' together. Measurements in a simulated row share a random multiplier, so
#' unusually large deviations can occur together even when all pairwise
#' correlations are zero. Rows restored by `na.exclude` stay missing in
#' the draws.
#'
#' Start with `gratia::appraise(fit)`. It uses quantile residuals by default,
#' which show where each observed value falls in its fitted distribution. The
#' diagnostics calculate probabilities and quantiles for each response
#' column, supply means and variances when they exist, and simulate whole
#' rows for reference plots. Use `gratia::quantile_residuals(fit, type = "pit")`
#' for the fitted probability of a value at or below each observed value.
#' The probability and quantile checks work even when a mean or variance
#' is undefined.
#'
#' `residuals(fit, type = "response")` subtracts the fitted mean from each
#' observed value and requires degrees of freedom above 1. Pearson residuals
#' (`type = "pearson"`) also divide by the fitted standard deviation and
#' multiply by the square root of the observation weight. They require degrees
#' of freedom above 2. Deviance residuals are unavailable because fitting a
#' separate centre and scale to every observation would let the likelihood
#' increase without bound.
#'
#' @section Choosing smoothness:
#' Use `method = "REML"` for restricted maximum likelihood or choose
#' `"NCV"` or `"QNCV"` for neighbourhood cross-validation. NCV uses a
#' one-step approximation to refitting after leaving out observations.
#' QNCV also uses a quadratic approximation when scoring the left-out
#' observations. Both methods leave out complete response rows. The three
#' methods use BFGS to select the smoothing parameters.
#'
#' Use `jackknife = FALSE` in `nei` if a neighbourhood leaves out several
#' rows or if the rows left out differ from those scored. On mgcv 1.9-3 and
#' 1.9-4, NCV and QNCV also require `jackknife = FALSE` when the model has
#' no smoothing penalties. For default neighbourhoods in this case, supply
#' `nei = list(jackknife = FALSE)`.
#'
#' If you build your own neighbourhoods, remove incomplete rows and apply
#' any subset before assigning row numbers in `nei`. This avoids an issue
#' in mgcv 1.9-4 where dropping incomplete observations can make the
#' neighbourhood row numbers or groups inconsistent. With `nei = NULL`,
#' each neighbourhood leaves out one row. `gam()` builds these default
#' neighbourhoods after handling missing values.
#'
#' This family is designed for a small number of response columns. Adding
#' more columns quickly increases the number of parameters and the memory
#' needed to fit the model. The data may give little information about very
#' large degrees of freedom. Changes in scale and degrees of freedom both
#' affect how often extreme values occur, so their effects can be hard to
#' estimate separately.
#'
#' @section Distribution and Stan parameterisation:
#' For column `j`, the marginal Student-t scale is
#' `sigma[j] = exp(eta_sigma[j])`. Each row has degrees of freedom
#' `nu = min.df + exp(eta_nu)`. Here `eta_sigma[j]` and `eta_nu` are the
#' corresponding linear predictors. Use `min.df = 2` to allow all degrees of
#' freedom with finite variance, or `min.df = 0` for the full positive
#' range in Stan.
#'
#' The correlation intercepts fill the entries below the diagonal of a lower
#' triangular matrix with ones on the diagonal, in row order
#' `(2,1), (3,1), (3,2), ...`. Normalise each row to length one to obtain
#' the lower Cholesky factor `L_R` of the correlation matrix
#' `R = tcrossprod(L_R)`. This allows any positive-definite correlation
#' matrix. To recover the intercepts from `L_R`, divide each row by its
#' diagonal entry and read off the entries below the diagonal.
#'
#' With `S = diag(sigma)`, Stan's multivariate Student-t distribution has
#' location `mu`, degrees of freedom `nu`, scale matrix `S %*% R %*% S`
#' and lower Cholesky scale factor `S %*% L_R`. For `nu > 2`, multiply
#' the scale matrix by `nu / (nu - 2)` to get the response covariance.
#' In that case `R` is also the response correlation matrix. The use of
#' a single residual correlation matrix is comparable to a multivariate
#' Student model in brms with `rescor = TRUE`.
#' @references
#' [Stan Functions Reference, multivariate Student-t (Cholesky form)](
#' https://mc-stan.org/docs/functions-reference/distributions_over_unbounded_vectors.html#multivariate-student-t-distribution-cholesky-parameterization).
#'
#' [brms multivariate model formulas](
#' https://paulbuerkner.com/brms/reference/mvbrmsformula.html).
#' @seealso [scatlss()], [mgcv::mvn()], [family_diagnostics]
#' @template likelihood-scale
#' @template list-offsets
#' @export
#' @examples
#' set.seed(42)
#' dat <- data.frame(x = runif(180))
#' fam <- mvt(D = 2)
#' eta <- with(dat, cbind(
#'   sin(2 * pi * x), x,  # two locations
#'   -0.5, -0.8,          # two log scales
#'   log(2),              # log(nu - min.df), giving 5 degrees of freedom
#'   0.6                  # parameter for residual correlation
#' ))
#' dat$y <- fam$rd(eta)
#' model <- list(y ~ s(x, k = 6), ~ x, ~ 1, ~ 1, ~ 1, ~ 1)
#' fit <- mgcv::gam(model, family = fam, data = dat, method = "REML")
#' head(predict(fit, type = "response"))
mvt <- function(D = 2, min.df = 3) {
  if (length(D) != 1L || !is.numeric(D) || !is.finite(D) ||
      D < 2 || D != floor(D))
    stop("D must be an integer of at least two", call. = FALSE)
  if (length(min.df) != 1L || !is.numeric(min.df) ||
      !is.finite(min.df) || min.df < 0)
    stop("min.df must be a finite nonnegative scalar", call. = FALSE)

  # D row-specific locations, D log scales and one log(nu - min.df)
  # precede the intercepts defining a single correlation factor for all
  # rows. Its free lower triangle is read in row order.
  locations <- seq_len(D)
  df <- 2L * D + 1L
  correlations <- df + seq_len(choose(D, 2L))
  nlp <- df + length(correlations)

  preinitialize <- function(G) {
    y <- G$y
    if (!is.matrix(y) || !is.numeric(y) || ncol(y) != D ||
        any(!is.finite(y)))
      stop("mvt requires a finite numeric response matrix with D columns", call. = FALSE)
    if (any(!is.finite(G$w) | G$w < 0) || sum(G$w > 0) <= D)
      stop("mvt requires finite nonnegative weights and at least D + 1 positive-weight rows", call. = FALSE)

    jj <- attr(G$X, "lpi")
    if (anyDuplicated(unlist(jj)))
      stop("mvt requires separate coefficient blocks for all predictors", call. = FALSE)
    for (j in correlations) {
      k <- jj[[j]]
      terms <- G$pterms[[j]]
      if (length(k) != 1L || attr(terms, "intercept") != 1L ||
          length(attr(terms, "term.labels")) || length(attr(terms, "offset")) ||
          any(G$X[, k] != 1))
        stop("mvt correlation formulas must be separate intercepts without offsets", call. = FALSE)
    }
    family <- G$family
    family$data <- list(component.names = colnames(y))
    family$rd <- .mvt_rng(D, min.df, colnames(y))
    family$gratia_diagnostics <- .mvt_diagnostics(family$rd, D, min.df)
    list(family = family)
  }

  ll <- function(y, X, coef, wt, family, offset = NULL, deriv = 0,
                 d1b = 0, d2b = 0, Hp = NULL, rank = 0, fh = NULL,
                 D = NULL, eta = NULL, ncv = FALSE, sandwich = FALSE) {
    supplied <- !is.null(eta)
    if (!supplied) eta <- .dirichlet_eta(X, coef, offset)
    order <- if (!deriv) 0L else if (deriv == 1L) 2L else 3L
    tri <- family$tri
    out <- .mvt_derivatives(y, eta, wt, tri, family$min.df, order)
    result <- out[c("l", "l0")]
    if (!deriv || !is.finite(out$l)) return(result)
    if (!supplied) {
      result <- c(result, .inlaws_gamlss_gh(X, attr(X, "lpi"), out$l1,
        out$l2, tri$i2, l3 = out$l3, i3 = tri$i3, d1b = d1b,
        deriv = deriv - 1L, fh = fh, sandwich = sandwich))
    }
    if (ncv) result[c("l1", "l2", "l3")] <-
      list(out$l1, out$l2, if (order >= 3L) out$l3 else 0)
    result
  }

  predict <- function(family, se = FALSE, eta = NULL, y = NULL, X = NULL,
                      beta = NULL, off = NULL, Vb = NULL) {
    if (is.null(eta)) eta <- .dirichlet_eta(X, beta, off) else se <- FALSE
    fit <- eta[, locations, drop = FALSE]
    colnames(fit) <- family$data$component.names
    if (!se) return(list(fit = fit))

    # These are standard errors of the estimated centres. The gradient
    # is zero outside location block j, so only its coefficient covariance
    # enters. The Student-t scale matrix describes response variation.
    se.fit <- fit
    jj <- attr(X, "lpi")
    for (j in locations) {
      k <- jj[[j]]
      x <- X[, k, drop = FALSE]
      se.fit[, j] <- sqrt(pmax(0, rowSums((x %*% Vb[k, k, drop = FALSE]) * x)))
    }
    list(fit = fit, se.fit = se.fit)
  }

  residuals <- function(object, type = c("deviance", "pearson", "response")) {
    .mvt_residuals(object$y, object$fitted.values, object$prior.weights,
      D, min.df, type)
  }

  rd <- .mvt_rng(D, min.df)
  family <- structure(list(
    family = "mvt", nlp = nlp, link = rep("identity", nlp),
    linfo = replicate(nlp, stats::make.link("identity"), simplify = FALSE),
    min.df = min.df, component.count = D, correlations = correlations,
    ll = ll, tri = .dirmult_tri(nlp), ncv = .inlaws_gamlss_ncv,
    no.deviance.residuals = TRUE,
    preinitialize = preinitialize, initial = .mvt_initial,
    initialize = expression({
      n <- rep.int(1, nrow(y))
      # A reused setup bypasses presetup, including its grouped restriction.
      if (identical(get0("scoreType", inherits = FALSE), "NCV") &&
          !is.null(nei) && family$grouped(nei) && isTRUE(nei$jackknife != 0))
        stop("mvt grouped NCV neighbourhoods require jackknife = FALSE", call. = FALSE)
      if (exists("scoreType", inherits = FALSE) && identical(scoreType, "NCV") &&
          !is.null(nei) && nei$jackknife > 2 &&
          !length(Sl) && utils::packageVersion("mgcv") < "1.9.5")
        stop("unpenalized mvt NCV/QNCV on mgcv 1.9-3 and 1.9-4 requires nei with jackknife = FALSE", call. = FALSE)
      if (is.null(start))
        start <- family$initial(y, x, weights, offset, E, family$min.df)
    }),
    grouped = .inlaws_grouped_nei,
    presetup = expression({
      if (family$grouped(nei)) {
        if (isTRUE(nei$jackknife > 0))
          stop("mvt grouped NCV neighbourhoods require jackknife = FALSE", call. = FALSE)
        nei$jackknife <- FALSE
      }
    }),
    postproc = expression({
      object$deviance <- object$null.deviance <- NA_real_
      attr(object, "gratia.default_residual_type") <- "quantile"
      object$family$data$correlation <- object$family$fitted.correlation(object)
    }),
    fitted.correlation = .mvt_fitted_correlation, predict = predict,
    rd = rd, residuals = residuals,
    gratia_diagnostics = .mvt_diagnostics(rd, D, min.df),
    sandwich = function(y, X, coef, wt, family, offset = NULL)
      ll(y, X, coef, wt, family, offset, deriv = 1L, sandwich = TRUE)$lbb,
    available.derivs = 1L, d2link = 1, d3link = 1, d4link = 1, ls = 1,
    scale = 1, discrete.ok = FALSE, no.r.sq = TRUE),
    class = c("general.family", "extended.family", "family"))
  .inlaws_general_family(family)
}

.mvt_fitted_correlation <- function(object) {
  family <- object$family
  L <- .logistic_normal_chol(object$linear.predictors[1L, family$correlations],
    family$component.count)
  R <- tcrossprod(L)
  parts <- family$data$component.names
  dimnames(R) <- list(parts, parts)
  R
}

.mvt_initial <- function(y, X, wt, offset, E, min.df) {
  jj <- attr(X, "lpi")
  active <- if (is.null(wt)) seq_len(nrow(y)) else which(wt > 0)
  sqrt_wt <- if (is.null(wt)) rep.int(1, length(active)) else sqrt(wt[active])
  off <- .dirichlet_eta(X, numeric(ncol(X)), offset)[active, , drop = FALSE]
  fit_block <- function(j, target) {
    k <- jj[[j]]
    if (!length(k)) return(numeric())
    x <- X[active, k, drop = FALSE]
    penalized_design <- rbind(x * sqrt_wt, E[, k, drop = FALSE])
    rhs <- c((target - off[, j]) * sqrt_wt, numeric(nrow(E)))
    beta <- qr.coef(qr(penalized_design), rhs)
    beta[!is.finite(beta)] <- 0
    beta
  }
  D <- ncol(y)
  means <- seq_len(D)
  scales <- D + means
  df <- 2L * D + 1L
  start <- numeric(ncol(X))
  residual <- y[active, , drop = FALSE] - off[, means, drop = FALSE]
  for (j in means) {
    k <- jj[[j]]
    start[k] <- fit_block(j, y[active, j])
    residual[, j] <- residual[, j] - drop(X[active, k, drop = FALSE] %*% start[k])
  }

  # Start with a shrunk empirical correlation and moderately heavy tails.
  adjusted <- residual * exp(-off[, scales, drop = FALSE])
  empirical <- crossprod(adjusted * (sqrt_wt / sqrt(sum(sqrt_wt^2))))
  sd <- sqrt(pmax(diag(empirical), .Machine$double.eps))
  correlation <- empirical / outer(sd, sd)
  diag(correlation) <- 1
  L <- t(chol(0.9 * correlation + 0.1 * diag(D)))
  unit <- t(L / diag(L))
  theta <- unit[upper.tri(unit)]
  df_excess <- 5
  target <- c(log(sd) + log1p(-2 / (min.df + df_excess)) / 2, log(df_excess), theta)
  for (j in seq_along(target) + D) {
    total <- target[j - D]
    if (j %in% scales) total <- total + off[, j]
    start[jj[[j]]] <- fit_block(j, total)
  }
  start
}
