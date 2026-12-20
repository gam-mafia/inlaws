#' Count compositions and compare grouped count models
#'
#' Use one complete count vector as the sampling unit for [multinomial()],
#' [multinomial_long()], [dirmult()] and [dirmult_long()]. The count and
#' BIC use the same convention in either data layout, including for
#' models fitted before these helpers were available.
#'
#' @param object A model fitted with [mgcv::gam()] using one of these families.
#' @param include_zero_weight Logical. Include groups with zero case weight
#'   in the count? The default counts groups contributing to the likelihood.
#' @param ... Additional fitted models to compare using the same observations.
#'
#' @details
#' One composition is a sample of counts conditional on its total. The
#' wide layout has one design row per sample. The long layout has one
#' design row per category in each sample. With \eqn{J} categories, the
#' fixed total leaves \eqn{J - 1} linearly independent contrasts within a
#' sample. Those contrasts may be correlated. They do not give
#' \eqn{J - 1} independent samples.
#'
#' [stats::nobs()] counts positive-weight design rows for these fits.
#' mgcv computes residual degrees of freedom from the design row count
#' and the model's effective degrees of freedom. Neither quantity needs
#' to agree between layouts. These helpers leave the fitted object and
#' its design dimensions unchanged.
#'
#' Use `composition_bic()` when groups are the independent sampling units.
#' It computes \eqn{-2\ell + k\log(n)}, taking the log likelihood
#' \eqn{\ell} and parameter count \eqn{k} from [stats::logLik()] and
#' \eqn{n} from `n_compositions()`. Each positive-weight group counts
#' once, regardless of the total or weight magnitude. Weights still
#' enter the log likelihood. This convention treats weights as case
#' weights, with no replication of the sampling units.
#'
#' Compare fits to the same groups, categories, counts and case weights.
#' The function warns if the counts of positive-weight groups differ.
#' Equal counts alone do not establish that the samples match.
#'
#' @return `n_compositions()` returns the number of groups.
#'   `composition_bic()` returns a number for one fit or a data frame
#'   with columns `n`, `df` and `BIC` for several fits.
#' @examples
#' library("mgcv")
#' d <- data.frame(site = 1:4)
#' d$y <- rbind(c(2, 0, 3), c(5, 1, 4), c(1, 4, 1), c(3, 2, 2))
#' wide <- gam(list(y ~ 1, ~ 1), data = d, method = "REML",
#'             family = multinomial(2))
#' rows <- data.frame(site = rep(d$site, 3),
#'                    taxon = factor(rep(letters[1:3], each = 4)),
#'                    count = c(d$y))
#' long <- gam(count ~ taxon, data = rows, method = "REML",
#'             family = multinomial_long(rows$site, rows$taxon))
#' n_compositions(long)
#' composition_bic(wide, long)
#' @export
n_compositions <- function(object, include_zero_weight = FALSE) {
  if (!inherits(object, "gam") || !object$family$family %in%
      c("multinomial", "dirmult", "multinomial_long", "dirmult_long"))
    stop("Supply an inlaws multinomial or Dirichlet-multinomial GAM", call. = FALSE)
  if (!isTRUE(include_zero_weight) && !isFALSE(include_zero_weight))
    stop("include_zero_weight must be TRUE or FALSE", call. = FALSE)
  w <- object$prior.weights
  if (length(w) != NROW(object$y) || !length(w))
    stop("The fitted response and case weights must be available", call. = FALSE)
  if (object$family$family %in% c("multinomial_long", "dirmult_long")) {
    # The family validates a common weight across all category rows.
    w <- w[object$family$index$row[, 1L]]
  }
  if (include_zero_weight) length(w) else sum(w > 0)
}

#' @rdname n_compositions
#' @export
composition_bic <- function(object, ...) {
  models <- list(object, ...)
  n <- vapply(models, n_compositions, 0)
  ll <- lapply(models, stats::logLik)
  df <- vapply(ll, attr, 0, which = "df")
  bic <- -2 * vapply(ll, as.numeric, 0) + log(n) * df
  if (length(models) == 1L) return(bic)
  if (any(n != n[1L]))
    warning("Models have different numbers of positive-weight compositions.",
            call. = FALSE)
  calls <- as.list(substitute(list(object, ...)))[-1L]
  labels <- vapply(calls, deparse1, "")
  data.frame(n = n, df = df, BIC = bic, row.names = make.unique(labels))
}
