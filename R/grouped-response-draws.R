#' Simulate grouped counts at coefficient draws
#'
#' Draw responses from [beta_binomial()], [zibeta_binomial()], [multinomial()],
#' [multinomial_logistic_normal()] or [dirmult()] with one trial total per
#' prediction row. For [multinomial_long()] and [dirmult_long()], supply
#' one total per group.
#'
#' @param object A fitted `gam` using one of these families.
#' @param draws Finite numeric matrix, one coefficient vector per row. Supply
#'   columns in the order of `coef(object)` or name them by coefficient.
#' @param newdata Optional prediction data frame. Without it, predictions use
#'   the fitted rows, excluding observations omitted during fitting.
#' @param group,category For long families, identifiers for each row of
#'   `newdata`. Supply every category once in each group.
#' @param totals Nonnegative integer counts, one per prediction row or, for
#'   long families, one per group in order of first appearance. Required
#'   with `newdata`. Otherwise the observed totals are used unless overridden.
#'
#' @details Use posterior coefficient draws for posterior predictive samples.
#'   Repeating the fitted coefficients instead isolates response variability.
#'   Case weights affect estimation only. The raw generator interface used by
#'   gratia 0.12.1 cannot pass trial totals separately from case weights.
#'   This function uses the joint generators from the
#'   [family diagnostics][family_diagnostics] and applies formula offsets
#'   once. Predictions condition on the effects represented in each
#'   coefficient vector. For [multinomial_logistic_normal()], each draw
#'   first samples new latent proportions and then a multinomial count
#'   vector for each row. Set the random seed before calling.
#'
#'   For Dirichlet-multinomial counts, a finite log concentration can
#'   overflow or underflow when exponentiated. At overflow, the draw uses
#'   the limiting multinomial distribution. At underflow, one category
#'   sampled according to the mean probabilities receives the whole total.
#'   These limits apply separately to each group and draw. See
#'   [dirmult_long()] for cautions about inference near the boundaries.
#'
#' @return For beta-binomial families, a matrix of successes with observations
#'   in rows and draws in columns. For multinomial and Dirichlet-multinomial
#'   families, an array indexed by observation, category and draw. Missing
#'   predictor values give missing draws for that row. Long families require
#'   complete predictions and return a matrix with a row per input row and
#'   a column per draw. Each group sums to its specified total.
#' @export
#' @examples
#' set.seed(522)
#' d <- data.frame(x = runif(120))
#' d$y <- rbinom(120, 10, rbeta(120, 2 + d$x, 4))
#' fit <- mgcv::gam(list(cbind(y, 10 - y) ~ x, ~ 1),
#'                  family = beta_binomial(), method = "REML", data = d)
#' draws <- rbind(coef(fit), coef(fit))
#' grouped_response_draws(fit, draws, d[3:1, ], totals = c(5, 10, 20))
#'
#' # Interleave two samples and draw counts at new totals.
#' x <- data.frame(site = rep(1:4, 3), taxon = factor(rep(letters[1:3], each = 4)),
#'                 count = c(2, 1, 3, 0, 0, 2, 1, 3, 4, 1, 2, 2))
#' m <- mgcv::gam(count ~ taxon, family = multinomial_long(x$site, x$taxon),
#'                data = x, method = "REML")
#' nd <- x[x$site <= 2, c("site", "taxon")]
#' sim <- grouped_response_draws(m, rbind(coef(m), coef(m)), newdata = nd,
#'                               group = nd$site, category = nd$taxon,
#'                               totals = c(15, 20))
#' rowsum(sim, nd$site, reorder = FALSE)
grouped_response_draws <- function(object, draws, newdata = NULL, totals = NULL,
                                   group = NULL, category = NULL) {
  f <- object$family
  if (!inherits(object, "gam") || !is.function(f$gratia_diagnostics) ||
      !f$family %in% c("betabinomial", "zibeta_binomial", "multinomial",
                       "multinomial_logistic_normal", "dirmult",
                       "multinomial_long", "dirmult_long"))
    stop("Expected an inlaws grouped count model", call. = FALSE)
  b <- stats::coef(object)
  if (!is.matrix(draws) || !is.numeric(draws) || !nrow(draws) ||
      ncol(draws) != length(b) || any(!is.finite(draws)))
    stop("Supply a finite matrix of coefficient draws, one draw per row", call. = FALSE)
  if (!is.null(colnames(draws))) {
    if (anyNA(names(b)) || any(!nzchar(names(b))) || anyDuplicated(names(b)) ||
        anyDuplicated(colnames(draws)) || !setequal(names(b), colnames(draws)))
      stop("Column names of draws must match the fitted coefficients exactly once",
           call. = FALSE)
    if (!identical(colnames(draws), names(b))) draws <- draws[, names(b), drop = FALSE]
  }

  if (is.function(f$gratia_grouped)) {
    context <- f$gratia_grouped(object, newdata, group, category, totals)
    n <- if (is.null(newdata)) NROW(object$y) else nrow(newdata)
    return(vapply(seq_len(nrow(draws)), function(i) context$draw(draws[i, ]), numeric(n)))
  }
  if (!is.null(group) || !is.null(category))
    stop("Only supply group and category with a long family", call. = FALSE)

  binary <- f$family %in% c("betabinomial", "zibeta_binomial")
  training <- is.null(newdata)
  if (training) {
    if (is.null(totals)) totals <- if (binary) f$trials else rowSums(object$y)
    n <- NROW(object$linear.predictors)
  } else {
    if (!is.data.frame(newdata) || !nrow(newdata))
      stop("Supply a nonempty newdata data frame", call. = FALSE)
    if (is.null(totals)) stop("Supply totals in newdata row order", call. = FALSE)
    n <- nrow(newdata)
  }
  if (!is.numeric(totals) || !is.null(dim(totals)) || length(totals) != n ||
      any(!is.finite(totals) | totals < 0 | totals > 2^53 | totals != floor(totals)))
    stop("Supply one nonnegative integer per row in totals, at most 2^53", call. = FALSE)
  nc <- if (binary) 2L else ncol(object$y)
  result <- if (binary) matrix(NA_real_, n, nrow(draws)) else
    array(NA_real_, c(n, nc, nrow(draws)), dimnames = list(NULL, colnames(object$y), NULL))
  if (training) {
    object$na.action <- NULL
    X <- stats::predict(object, type = "lpmatrix")
    base <- as.matrix(object$linear.predictors)
  } else {
    # predict.gam omits missing rows before evaluating smooths. Some
    # smooths cannot construct a matrix with zero prediction rows.
    vars <- all.vars(object$pred.formula)
    if (length(vars) && all(vars %in% names(newdata)) &&
        !any(stats::complete.cases(newdata[vars]))) return(result)
    X <- stats::predict(object, newdata, type = "lpmatrix", na.action = stats::na.pass)
    base <- as.matrix(stats::predict(object, newdata, type = "link", na.action = stats::na.pass))
  }
  jj <- attr(X, "lpi")
  if (is.null(jj) && f$nlp == 1L) jj <- list(seq_along(b))
  if (nrow(X) != n || nrow(base) != n || length(jj) != f$nlp || ncol(base) != f$nlp)
    stop("Prediction rows or linear predictors do not match the model", call. = FALSE)
  keep <- which(stats::complete.cases(base, X))
  if (!length(keep)) return(result)
  # The diagnostic factory takes totals from row sums and ignores the
  # allocation across categories when generating new observations.
  counts <- matrix(0, length(keep), nc)
  counts[, 1L] <- totals[keep]
  for (i in seq_len(nrow(draws))) {
    # Adding X times the coefficient change retains offsets and shared terms.
    eta <- base[keep, , drop = FALSE]
    change <- draws[i, ] - b
    for (j in seq_along(jj)) {
      k <- jj[[j]]
      eta[, j] <- eta[, j] + drop(X[keep, k, drop = FALSE] %*% change[k])
    }
    if (f$family == "multinomial_logistic_normal") {
      # Sample the logits directly without integrating the marginal moments.
      sample <- .mln_rd(mu = eta, wt = totals[keep], scale = 1, family = f)
    } else {
      mu <- eta
      if (binary) for (j in seq_along(jj)) mu[, j] <- f$linfo[[j]]$linkinv(eta[, j])
      sample <- f$gratia_diagnostics(mu, rep(1, length(keep)), 1, counts, eta)$rd()
    }
    if (binary) result[keep, i] <- sample else result[keep, , i] <- sample
  }
  result
}
