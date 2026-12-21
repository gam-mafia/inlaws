#' Multinomial logistic-normal additive models for grouped counts
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Model how a total is divided among categories with [mgcv::gam()]. The
#' underlying proportions can vary between samples with identical predictors.
#' For example, two sites with the same habitat and elevation may have
#' different species compositions even before counting error is considered.
#'
#' @param K Number of categories minus one.
#' @param sigma With `NULL`, estimate the standard deviations (SDs) of the
#'   Gaussian logit deviations using `dispersion`. Supply a nonnegative number
#'   to fix it, or one fixed standard deviation per category in response
#'   column order, including the reference. Zero removes the independent
#'   deviations. With positive `rank` the shared factors remain.
#'   For numerical integration, SDs must be below 10,000. Accuracy can
#'   deteriorate at much smaller values, so check the quadrature order.
#' @param refcat Index or unique name of the reference category. The
#'   default is the first column. Use `K + 1` for the last column. The
#'   covariance and loading helpers use the fitted reference unless you
#'   specify another.
#' @param nodes Number of nodes per quadrature rule for the likelihood,
#'   between 7 and 60. Increase this to assess numerical accuracy.
#' @param dispersion How to pool the estimated SDs. Use `"common"` for
#'   one shared SD, `"category"` for one per category, or a vector of
#'   group numbers in response column order, including the reference.
#'   Use consecutive integers starting at 1. For example, `c(2, 1, 2)`
#'   assigns the first and last categories to the second SD predictor.
#'   Omit this argument for fixed `sigma`.
#' @param rank Number of shared residual factors, from `0` to `5`. The
#'   default retains only independent Gaussian deviations on the logits.
#' @param factor_nodes Number of adaptive quadrature nodes per factor
#'   dimension. The minimum is 5. The maximum is 80 for up to three
#'   factors, 26 for four and 13 for five. The default uses 11 nodes for
#'   one factor and 7 per axis for two to five factors. With two or three
#'   factors it uses 15 when all independent SDs are fixed below 0.05.
#'   Increase to check accuracy.
#' @param anchors Optional for two to five factors. Supply one distinct
#'   non-reference category per factor, as column indices or names in
#'   pivot order. By default the preliminary fit selects these categories.
#'   See *Residual factors*.
#' @param ncv_block_size Target number of rows per block for NCV, QNCV
#'   and REML with BFGS. The default aims for at most 64 MiB per packed
#'   third derivative array in NCV and QNCV. REML uses the same grouping
#'   for integration. Use a positive integer to set the number of rows,
#'   or `Inf` to process all rows together. See below.
#' @param ncv_cache Memory budget in MiB for reusing packed third
#'   derivatives between passes of a blocked NCV or QNCV gradient. By
#'   default (`NULL`), retain at most the first block for factor models
#'   if its derivatives and grid fit in 64 MiB. The default retains no
#'   blocks for `rank = 0`. Supply a nonnegative, finite number to set
#'   the budget for any rank. Zero disables caching.
#' @param sparse_level Optional nested sparse grid. Use level `4` or `5`
#'   for three factors, or `4`, `5` or `6` for four or five factors.
#'   Omit `factor_nodes` when supplying a level.
#'   The default `NULL` uses the product rule. See *Fitting and integration*.
#' @param rotation Orientation of the reported loadings and scores. Use the
#'   same option in both helpers. Choose `"triangular"` (default),
#'   `"principal"`, `"varimax"`, `"procrustes"` or `"raw"`.
#' @param target For `rotation = "procrustes"`, a finite matrix with
#'   one row per category in original response order, including the
#'   reference, and one column per factor. For example, supply the
#'   loadings from another model with the same rank.
#' @param formula Two-sided formula with a matrix response and terms to
#'   repeat for each mean log ratio.
#' @param family A family returned by `multinomial_logistic_normal()`.
#' @param scale One-sided formula repeated for each estimated log SD, or
#'   a list of one-sided formulas in group number order. The default
#'   fits a separate intercept for each estimated log SD.
#' @param object A fitted multinomial logistic-normal GAM.
#' @param newdata Prediction data frame. The default uses the original data.
#' @param y Matrix of counts to score, one row per prediction and one column
#'   per category in the original order. Its row sums give the new totals.
#' @param ... Additional link prediction arguments for [mgcv::predict.gam()].
#'   Omit `type` and `se.fit`.
#'
#' @section Response and formulas:
#' Each row gives the counts from a single sample. Entries must be finite
#' nonnegative integers. Totals must be positive and may differ between rows.
#' Each category must occur in a positive-weight sample. To estimate SDs or loadings
#' at least one such sample must have a total above one. Zeros require no
#' adjustment. Prior weights multiply the integrated row log probabilities.
#'
#' The first `K` formulas model the means of the latent log ratios against
#' `refcat`, in the order of the remaining columns. Put the matrix response
#' on the first formula. With `sigma = NULL` supply one additional formula
#' per log SD. For example, `list(y ~ s(x), ~ z, ~ 1)` under the default fits
#' two different effects for three categories and constant dispersion.
#' The formula helper repeats the same terms with separate coefficients
#' and smoothing parameters. With residual factors it appends
#' `rank * K - rank * (rank - 1) / 2` loading formulas. Each must be a separate
#' intercept (`~ 1`) without offsets. Loadings are ordered by factor,
#' then by mean log ratio, skipping fixed zeros. Use a single formula
#' or a one-element list for two categories with fixed SDs and `rank = 0`.
#'
#' @section Model:
#' Insert a zero at the reference position in the vector of fitted log-ratio
#' means. Add independent mean-zero Gaussian deviations to **all** logits,
#' including the reference. Add the optional factor contribution described
#' below. Apply softmax and draw one multinomial vector
#' given these probabilities and the observed total. Deviations are
#' independent between samples.
#'
#' Without a factor, for common SD `s`, every pairwise log ratio has residual variance
#' `2 * s^2`. Two distinct log ratios against the same reference have
#' covariance `s^2` because both subtract the reference deviation.
#' With unequal SDs, the variance of a log ratio is the sum of its
#' two logit variances. Off-diagonal entries of the log-ratio covariance
#' matrix equal the reference logit variance. Changing the reference
#' leaves the SDs attached to the original categories. The covariance
#' helper expresses this matrix using any reference without refitting.
#' It describes variation in the latent log ratios before counting error.
#'
#' Two categories provide only one log ratio, so only a common SD can
#' be estimated. Even with many categories, few observations of a rare
#' category can give very uncertain SD estimates or estimates near zero.
#' Check the fitted log SDs and their standard errors. Consider grouping
#' categories with similar dispersion while retaining their separate means.
#' For partial pooling of log SD intercepts use [multinomial_logistic_normal_pool()].
#' Setting `sigma = 0` with `rank = 0` recovers the [multinomial()] likelihood.
#'
#' @section Residual factors:
#' Each sample has `rank` independent standard normal scores, independent
#' also of the Gaussian logit deviations. For score vector `u` add
#' `B %*% u` to the mean logits. Loadings in the reference row of `B`
#' are zero. With this row removed, the factor contribution to the
#' log-ratio covariance is `tcrossprod(B[-refcat, , drop = FALSE])`.
#' A single call to `gam()` estimates the loadings jointly with the mean
#' and SD predictors. Both fitting and held-out scoring integrate out
#' the scores. Avoid duplicating them with sample-specific random effects.
#'
#' An orthogonal rotation of the loading columns leaves the model unchanged.
#' For two to five factors, the anchor rows form a lower triangular
#' block. Anchor `j` loads only on the first `j` factors. The default
#' selects linearly independent contrasts by pivoted QR of preliminary
#' loadings, after removing fitted trends and adjusting for counting
#' variation. The anchors stay fixed during smoothing selection.
#' Inspect `fit$family$anchor.categories` for the chosen categories.
#' A near-zero diagonal loading can make the orientation unstable.
#' Check other anchors, particularly when categories are rare.
#'
#' The number of free loadings plus log SD predictors must not exceed
#' the number of distinct log-ratio covariance entries. With two factors
#' this requires at least three categories for fixed SDs, four for a
#' common estimated SD and six for separate category SDs. With one factor
#' and two categories fix `sigma`. With three factors the corresponding
#' minima are four, five and eight categories. Four factors require
#' at least five, six and nine categories and five factors require at
#' least six, seven and ten, respectively. This count alone cannot guarantee
#' identifiability. Compare with lower ranks and check the stability
#' of the fitted covariance and held-out joint probabilities.
#'
#' @section Reporting loadings and scores:
#' For multiple factors the default orientation chooses the sign of each
#' column so that the corresponding anchor's diagonal loading is
#' nonnegative. One factor keeps its fitted sign. Use `"raw"` for
#' the original fitted signs. Changing the reporting reference subtracts
#' its loadings from every row after rotation.
#'
#' Other rotations use loadings centred across all categories, so
#' choosing a different reporting reference leaves the axes unchanged.
#' `"principal"` orders orthogonal axes by decreasing squared singular
#' value. `"varimax"` uses [stats::varimax()] without row normalisation.
#' `"procrustes"` aligns the centred loadings to a centred target by
#' an orthogonal transformation. These operations only affect reporting.
#' If the two principal values are close, the individual axes may
#' vary substantially between fits even with stable covariance.
#'
#' The score helper gives empirical Bayes means and uncertainty for
#' the observed samples, conditional on their counts and the fitted
#' coefficients. It rotates means and their full conditional covariance
#' together. These summaries omit coefficient uncertainty. For new
#' samples, the log mass helper averages over fresh Gaussian scores.
#'
#' @section Fitting and integration:
#' The joint count mass integrates the multinomial mass over the latent
#' Gaussian variation. For total `N` and unnormalised rates `r[j]`,
#' integrate the product of Poisson masses with rates `exp(h) * r[j]`
#' over the real line in `h`, then multiply by `N`. This gamma integral
#' includes the counting constant. Independence lets each Gaussian
#' deviation be integrated separately inside this one-dimensional integral.
#' See [Murray, section 3.1](https://arxiv.org/abs/1701.01503).
#'
#' Adaptive Gauss-Hermite quadrature approximates both levels. With factors,
#' an additional rule averages the conditional joint probabilities over
#' the Gaussian scores. With all independent SDs fixed to zero, only this
#' last integral is needed. The default factor rule uses up to
#' `factor_nodes^rank` points per sample, centred at the conditional mode
#' and scaled using its curvature. Seven nodes per axis give 49, 343,
#' 2401 and 16807 points for two to five factors, respectively. With
#' three or more factors the family can combine batches of nodes to
#' limit temporary storage. Increasing the
#' order can still be expensive. A finite rule can introduce small
#' differences between equivalent rotations. The family
#' integrates derivatives through third order using the same nodes.
#' At the fitted coefficients it checks the log masses with a second
#' quadrature order and warns if a row changes by more than 0.0001.
#' This check cannot guarantee derivative accuracy. For large dispersion
#' or very small totals compare fits, smoothness and predictions at
#' increasing `nodes` and, for positive rank, `factor_nodes`. For near-zero
#' independent dispersion compare with a fit using `sigma = 0`.
#'
#' For three to five factors, `sparse_level` combines nested rules with
#' 1, 3 and 9 nodes per axis. The level limits the sum of the individual
#' axis levels (0, 1 or 2). The number of distinct points with nonzero
#' weights depends on both rank and level.
#'
#' \tabular{rrrr}{
#'   Factors \tab Level 4 \tab Level 5 \tab Level 6 \cr
#'   3 \tab 297  \tab 513  \tab --- \cr
#'   4 \tab 753  \tab 1809 \tab 3537 \cr
#'   5 \tab 1561 \tab 4353 \tab 11673
#' }
#'
#' The grid adapts to each sample using the same mode
#' and curvature as the product rule. The chosen grid applies to the
#' likelihood, its derivatives, neighbourhood scoring and joint log
#' masses. Some weights are negative. If cancellation makes the mass
#' nonpositive or numerically unstable, integration stops. Refit with
#' `sparse_level = NULL` in that case. The sensitivity check always uses
#' a finer product rule for comparison with a sparse grid. With four
#' or five factors, start with level 5 if using a sparse grid. Level 4
#' can affect convergence and smoothness selection even when the log
#' masses agree closely. Check the stability of smoothing parameters and
#' covariance against a product fit, especially when independent logit
#' variation is small. The score helper uses the default
#' positive product rule to keep posterior covariance positive semidefinite.
#' Response means and simulation use their usual integration and sampling
#' procedures for fresh factors.
#'
#' REML uses outer BFGS. For its smoothing parameter gradient the family
#' computes the required traces during integration, avoiding storage of
#' all third derivatives. Extended Fellner-Schall (`optimizer = "efs"`)
#' avoids third derivatives entirely and can help with many categories.
#' For EFS, omit `nei` and estimate all smoothing parameters independently
#' or fix them all.
#'
#' For four or five factors with free smoothing parameters, EFS
#' automatically tries a smaller integration grid to find initial
#' coefficients for the first penalised fit. This pilot uses three points
#' per factor and up to nine per independent integral. It keeps the chosen
#' anchors and initial smoothing parameters. The family uses the proposed
#' coefficients only if they improve the penalised log likelihood on the
#' requested grid. If the pilot fails, the usual starting values apply.
#' All subsequent optimisation uses the requested grid.
#'
#' Supplying `start` to [mgcv::gam()] bypasses this pilot. Different starts
#' can reverse loading signs or lead to different local optima. Compare
#' fitted covariances and smoothing parameters when assessing sensitivity
#' to starting values. The pilot leaves NCV, QNCV, outer BFGS and the
#' separate null fit unchanged.
#'
#' NCV and QNCV require derivatives of the full coefficient Hessian.
#' With 70 categories, two factors, a common SD and 105 observations,
#' the full array of third derivatives takes about 1.17 GiB. By default
#' the family processes five rows at a time in this example. It accumulates
#' Hessian derivatives across blocks, then evaluates gradients for whole
#' neighbourhoods.
#' Each neighbourhood block accommodates at least one deletion set and
#' its prediction rows, even if they exceed `ncv_block_size`.
#'
#' The second pass can reuse derivatives retained by the first pass.
#' It reuses unchanged blocks at any rank. With factors it can also
#' reuse smaller quadrature batches when the rows, order, nodes and log
#' weights agree. It recomputes the remaining derivatives. Increasing
#' `ncv_cache` allows more consecutive blocks to be kept from the start
#' of the data. A larger budget can help when neighbourhoods follow the
#' row order. It has no effect on a single block, REML or EFS.
#' The budget only covers retained numerical arrays for this gradient.
#' Active blocks, quadrature workspaces, the design, the coefficient
#' Hessian and its derivatives need additional memory.
#'
#' NCV and QNCV use BFGS and delete complete count vectors. Supply
#' neighbourhoods indexed by rows of the analysis data after exclusions.
#' For unpenalised NCV on mgcv 1.9-3 and 1.9-4 use
#' `nei = list(jackknife = FALSE)`. ML smoothing selection is unavailable.
#'
#' @section Parallel computation:
#' In [mgcv::gam()], use
#' `control = mgcv::gam.control(nthreads = 4, ncv.threads = 4)`
#' to request up to four threads. `nthreads` controls quadrature and
#' factor calculations during fitting. `ncv.threads` controls those
#' calculations for NCV and QNCV derivatives and the held-out NCV
#' likelihood. The neighbourhood deletion solves remain serial.
#' Both settings default to one, suitable when fitting several models
#' in parallel. Additional threads are most useful for many categories
#' or factors. Small jobs may be faster with one thread.
#'
#' Parallel computation requires an OpenMP-enabled installation. On
#' Linux and macOS the installer compiles, loads and runs a test using
#' R's OpenMP settings. On macOS it also tries Apple Clang and libomp
#' if needed. Windows uses R's OpenMP settings directly. A serial build
#' warns and uses one thread if more are requested. The runtime can use
#' fewer workers than requested. Small batches and independent-logit integration
#' with an individual count above 100,000 can run serially.
#' The model, quadrature rules and summation order are unchanged.
#'
#' @section Prediction and diagnostics:
#' Response predictions average the proportions over fresh Gaussian
#' deviations, in response column order. Multiply by a total to get
#' expected counts. Standard errors use the delta method. The compositional
#' centre applies softmax to the fitted means with deviations set to zero.
#' These two quantities generally differ. Link predictions and `fitted()`
#' retain the log-ratio means and, when estimated, the log SDs in group
#' number order. For `dispersion = "category"`, the log SDs follow the
#' original response column order, including the reference. The free
#' loading predictors follow the mean and log SD predictors.
#'
#' For four or five factors, response moments use a positive Gaussian
#' product over contrasts for up to seven categories. For more categories
#' the family averages over new factors and independent Gaussian errors
#' using 8192 deterministic antithetic Halton points. Sharp binomial
#' margins can also use this rule. Large logit SDs or loadings can reduce
#' accuracy. Check response means against simulation in such cases.
#' These approximations are independent of `factor_nodes` and `sparse_level`.
#'
#' To score a new count vector, use the joint log mass helper. It integrates
#' the count probability at the fitted coefficients over new deviations.
#' A multinomial evaluated at the mean probabilities would miss this source
#' of variation. Use [grouped_response_draws()] to simulate fresh compositions
#' and counts at supplied coefficient draws.
#'
#' Deviance is minus twice the weighted log likelihood. Null deviance
#' uses one unpenalised intercept per predictor, retaining offsets, case
#' weights, fixed SDs and any loading constraints. For factor models a
#' smaller product rule can supply starting values. The reported null
#' deviance and the final convergence check use the requested integration
#' rule. If refinement fails, the null fit restarts on that rule.
#'
#' Deviance residuals are the nonnegative square roots of row contributions.
#' Response and Pearson residuals use the marginal count means and variances.
#' [gratia::appraise()] defaults to randomised quantile residuals based
#' on numerically integrated binomial margins. For larger sets of categories
#' these use deterministic antithetic Halton points. Extreme tail probabilities
#' may be less accurate. The likelihood's `nodes` setting does not control
#' the CDF approximation. Joint simulations preserve each row total.
#' The marginal residuals within a row are dependent.
#'
#' @return `multinomial_logistic_normal()` returns a `general.family`.
#'   The formula helper returns a list of formulas. The centre helper
#'   returns a matrix of proportions. The covariance helper returns an
#'   array indexed by prediction row and the two non-reference categories,
#'   in response order. The loading helper returns a named vector for one
#'   factor or a category-by-factor matrix for multiple factors, with zeros at the
#'   requested reference. The score helper returns a matrix with columns
#'   `mean` and `sd` for one factor. For multiple factors it returns a list
#'   with sample-by-factor matrices `mean` and `sd` and a `covariance`
#'   array indexed by sample, factor and factor. Rows follow analysis
#'   order. Zero-weight samples have missing scores.
#'   The log mass helper returns one unweighted joint log probability per row.
#' @seealso [multinomial()], [dirmult()], [logistic_normal()], [family_diagnostics]
#' @template likelihood-scale
#' @template list-offsets
#' @template ncv-jackknife
#' @export
#' @examples
#' set.seed(78)
#' n <- 65L
#' sites <- data.frame(x = runif(n), z = runif(n))
#' mu <- cbind(0, sin(2 * pi * sites$x), 2 * sites$z - 1)
#' rates <- exp(mu + matrix(rnorm(n * 3, sd = 0.45), n, 3))
#' sites$counts <- t(vapply(seq_len(n), function(i) {
#'   drop(rmultinom(1, size = 15 + i %% 22, prob = rates[i, ]))
#' }, integer(3)))
#' fam <- multinomial_logistic_normal(K = 2)
#' fit <- mgcv::gam(list(counts ~ s(x, k = 5), ~ z, ~ 1),
#'                  data = sites, family = fam, method = "REML")
#' head(predict(fit, type = "response"))
#' head(multinomial_logistic_normal_center(fit))
#' multinomial_logistic_normal_covariance(fit, sites[1, ], refcat = 3)[1, , ]
#' head(multinomial_logistic_normal_log_mass(fit, sites$counts))
#' multinomial_logistic_normal_formula(counts ~ s(x, k = 5), fam)
#'
#' # The first and third categories share an SD that depends on z.
#' grouped <- multinomial_logistic_normal(K = 2, dispersion = c(2, 1, 2))
#' multinomial_logistic_normal_formula(counts ~ x, grouped, scale = list(~ 1, ~ z))
#'
#' # Use a single shared factor with no independent logit deviations.
#' latent <- multinomial_logistic_normal(2, sigma = 0, rank = 1)
#' forms <- multinomial_logistic_normal_formula(counts ~ x + z, latent)
#' one <- mgcv::gam(forms, data = sites, family = latent, method = "REML")
#' multinomial_logistic_normal_loadings(one)
#' head(multinomial_logistic_normal_scores(one))
#' multinomial_logistic_normal_covariance(one, sites[1, ])[1, , ]
#'
#' # Use the same orientation for the loadings and sample scores.
#' two <- multinomial_logistic_normal(2, sigma = 0, rank = 2)
#' forms <- multinomial_logistic_normal_formula(counts ~ x + z, two)
#' ord <- mgcv::gam(forms, data = sites, family = two, method = "REML")
#' ord$family$anchor.categories
#' multinomial_logistic_normal_loadings(ord, rotation = "principal")
#' scores <- multinomial_logistic_normal_scores(ord, rotation = "principal")
#' head(scores$mean)
#' scores$covariance[1, , ]
#'
#' # For six categories, three factors add 12 free loading intercepts.
#' three <- multinomial_logistic_normal(5, rank = 3, anchors = c(2, 4, 6))
#' length(multinomial_logistic_normal_formula(counts ~ s(x, k = 5), three))
#' # Use a nested grid with the same model and anchors.
#' sparse <- multinomial_logistic_normal(5, rank = 3, anchors = c(2, 4, 6),
#'                                        sparse_level = 4)
#' # Five factors for 30 categories with a common estimated log SD.
#' five <- multinomial_logistic_normal(29, rank = 5, sparse_level = 5)
#' length(multinomial_logistic_normal_formula(counts ~ s(x, k = 5), five))
multinomial_logistic_normal <- function(K = 1, sigma = NULL, refcat = 1L, nodes = 15L,
                                        dispersion = "common", rank = 0L,
                                        factor_nodes = NULL,
                                        anchors = NULL, ncv_block_size = NULL,
                                        ncv_cache = NULL, sparse_level = NULL) {
  integer_scalar <- function(x) is.numeric(x) && length(x) == 1L &&
    is.finite(x) && x == floor(x)
  if (!integer_scalar(K) || K < 1L || K >= .Machine$integer.max)
    stop("K must be a positive integer", call. = FALSE)
  K <- as.integer(K)
  if (is.character(refcat)) {
    if (length(refcat) != 1L || is.na(refcat) || !nzchar(refcat))
      stop("refcat must name a response column", call. = FALSE)
  } else {
    refcat <- .mln_reference(refcat, NULL, K + 1L)
  }
  if (!is.null(sigma) && (!is.numeric(sigma) || !is.null(dim(sigma)) ||
      !length(sigma) %in% c(1L, K + 1L) || any(!is.finite(sigma) | sigma < 0)))
    stop("sigma must be NULL, a nonnegative SD or K + 1 nonnegative SDs", call. = FALSE)
  if (any(sigma >= 1e4))
    stop("sigma is too large for numerical integration", call. = FALSE)
  if (!integer_scalar(nodes) || nodes < 7L || nodes > 60L)
    stop("nodes must be an integer between 7 and 60", call. = FALSE)

  if (!integer_scalar(rank) || !rank %in% 0:5 || rank > K)
    stop("rank must be between 0 and 5 and no greater than K", call. = FALSE)
  rank <- as.integer(rank)
  if (!is.null(sparse_level)) {
    if (rank < 3L || !integer_scalar(sparse_level) || !is.null(dim(sparse_level)) ||
        !sparse_level %in% 4:6 || (rank == 3L && sparse_level == 6L))
      stop("sparse_level requires rank 3 (levels 4 or 5) or rank 4 or 5 (levels 4 to 6)",
           call. = FALSE)
    if (!is.null(factor_nodes))
      stop("Omit factor_nodes when using sparse_level", call. = FALSE)
    sparse_level <- as.integer(sparse_level)
  }
  if (is.null(factor_nodes)) {
    factor_nodes <- if (rank < 2L) 11L else if (rank <= 3L && !is.null(sigma) &&
                                               max(sigma) < 0.05) 15L else 7L
  }
  if (!integer_scalar(factor_nodes) || factor_nodes < 5L || factor_nodes > 80L)
    stop("factor_nodes must be an integer between 5 and 80", call. = FALSE)
  # Bound the product grid by the largest existing three-factor rule.
  if (factor_nodes^rank > 80^3)
    stop("For rank ", rank, " use at most ", floor((80^3)^(1 / rank)),
         " factor_nodes per axis or use sparse_level", call. = FALSE)
  if (!is.null(sigma) && !missing(dispersion))
    stop("Omit dispersion when sigma is fixed", call. = FALSE)
  J <- K + 1L
  group <- if (is.null(sigma)) .mln_groups(dispersion, J)
  n.sd <- if (is.null(group)) 0L else max(group)
  if (!is.null(anchors)) {
    if (rank < 2L || length(anchors) != rank || !is.null(dim(anchors)) ||
        anyNA(anchors) || anyDuplicated(anchors) ||
        !(is.character(anchors) || is.numeric(anchors)) ||
        (is.numeric(anchors) && any(!is.finite(anchors) | anchors != floor(anchors) |
                                    anchors < 1L | anchors > J)) ||
        (is.character(anchors) && any(!nzchar(anchors))))
      stop("For rank 2 to 5 supply one distinct non-reference index or name per factor in anchors")
  }
  pivot <- seq_len(rank)
  if (!is.null(anchors) && is.numeric(anchors) && is.numeric(refcat))
    pivot <- .mln_resolve_anchors(anchors, refcat, NULL, J)
  loading.map <- .mln_loading_map(K, rank, pivot)
  if (rank && nrow(loading.map) + n.sd > choose(K + 1L, 2L))
    stop("Too many loadings and SDs for the log-ratio covariance at rank ", rank, ". ",
         "Use fewer dispersion groups or fix sigma.", call. = FALSE)
  p <- K + n.sd + nrow(loading.map)
  if (!is.null(ncv_cache) && (!is.numeric(ncv_cache) || length(ncv_cache) != 1L ||
      !is.null(dim(ncv_cache)) || !is.finite(ncv_cache) || ncv_cache < 0))
    stop("ncv_cache must be NULL or a nonnegative number of MiB", call. = FALSE)
  if (is.null(ncv_block_size)) {
    ncv_block_size <- max(1, floor(64 * 1024^2 / (8 * choose(p + 2, 3))))
  } else if (!is.null(dim(ncv_block_size)) || !is.numeric(ncv_block_size) ||
             length(ncv_block_size) != 1L || is.na(ncv_block_size) ||
             ncv_block_size < 1 || ncv_block_size != floor(ncv_block_size)) {
    stop("ncv_block_size must be a positive integer, Inf or NULL", call. = FALSE)
  }
  family <- structure(list(
    family = "multinomial_logistic_normal", K = K, sigma = sigma,
    n.sd = n.sd, sd.group = group, refcat = refcat, nodes = nodes, rule = .mln_rule(nodes),
    rank = rank, factor_nodes = as.integer(factor_nodes), sparse_level = sparse_level,
    sparse.grid = if (!is.null(sparse_level)) .mln_sparse_rule(sparse_level, rank),
    # Internal switch for paired benchmarks and regression tests.
    efs.pilot = TRUE,
    anchor.request = anchors, anchors = pivot, loading.map = loading.map,
    base.tri = if (rank) .dirmult_tri(K + n.sd),
    nlp = p, link = rep("identity", p),
    linfo = replicate(p, stats::make.link("identity"), simplify = FALSE),
    ll = .mln_ll, ncv = .mln_ncv, ncv.block = ncv_block_size,
    ncv.cache = ncv_cache, nthreads = 1L, ncv.threads = 1L, tri = .dirmult_tri(p),
    available.derivs = 1L, d2link = 1, d3link = 1, d4link = 1, ls = 1,
    discrete.ok = FALSE, no.r.sq = TRUE,
    preinitialize = .mln_prepare, initial = .mln_initial, null.deviance = .mln_null,
    check.integration = .mln_accuracy,
    presetup = expression({
      if (exists("method", inherits = FALSE) && identical(method, "ML"))
        stop("multinomial_logistic_normal requires REML, NCV or QNCV in gam()", call. = FALSE)
    }),
    initialize = expression({
      nobs <- nrow(y)
      n <- rep(1, nobs)
      if (exists("penalized", inherits = FALSE) && !penalized &&
          identical(scoreType, "NCV") && nei$jackknife > 2 &&
          utils::packageVersion("mgcv") < "1.9.5")
        stop("Unpenalized NCV/QNCV requires mgcv 1.9-5 or nei with jackknife = FALSE")
      if (is.null(offset)) offset <- family$training.offset
      if (is.null(start)) {
        start <- family$initial(y, x, weights, offset, E, family)
        # initial.spg also evaluates initialize, before the smoothing
        # parameters have been chosen. Leave its Hessian unchanged.
        if (is.function(family$efs.start) && exists("penalized", inherits = FALSE) &&
            penalized && exists("St", inherits = FALSE))
          start <- tryCatch(family$efs.start(y, x, weights, offset, family, start, St),
                            error = function(e) start)
      }
    }),
    postproc = expression({
      attr(object, "gratia.default_residual_type") <- "quantile"
      object$deviance <- -2 * object$l
      object$null.deviance <- object$family$null.deviance(
        object$y, object$prior.weights, object$family$training.offset, object$family)
      object$family$training.offset <- NULL
      object$family$check.integration(object)
    }),
    predict = .mln_predict, residuals = .mln_residuals),
    class = c("general.family", "extended.family", "family"))
  .inlaws_general_family(.mln_callbacks(family))
}

.mln_parallel <- function() .Call(C_mln_parallel)

# gam.control() rounds thread counts but can return doubles. The native
# routines expect integers. Other callers may supply no control at all.
.mln_threads <- function(n) {
  if (is.null(n)) return(1L)
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) ||
      n < 1 || n > .Machine$integer.max || n != floor(n))
    stop("nthreads and ncv.threads must be positive integers", call. = FALSE)
  as.integer(n)
}

.mln_groups <- function(dispersion, J) {
  if (identical(dispersion, "common")) return(rep.int(1L, J))
  if (identical(dispersion, "category")) dispersion <- seq_len(J)
  if (!is.numeric(dispersion) || !is.null(dim(dispersion)) ||
      length(dispersion) != J || any(!is.finite(dispersion)) ||
      any(dispersion < 1 | dispersion > J | dispersion != floor(dispersion)) ||
      length(unique(dispersion)) != max(dispersion))
    stop('dispersion must be "common", "category" or consecutive group numbers ',
         'starting at 1, one per category', call. = FALSE)
  if (J == 2L && max(dispersion) > 1L)
    stop("Two categories identify only one dispersion. Use a common SD or fixed sigma.",
         call. = FALSE)
  as.integer(dispersion)
}

.mln_callbacks <- function(family) {
  family$gratia_diagnostics <- .mln_diagnostic_factory(
    family[c("K", "refcat", "sigma", "sd.group", "n.sd", "category.names",
             "nodes", "rule", "rank", "factor_nodes", "sparse.grid", "loading.map", "nlp")])
  family
}

# Capture only the distribution parameters, never the setup or training data.
.mln_diagnostic_factory <- function(pars) {
  force(pars)
  function(mu, wt, scale, y, eta = NULL)
    .mln_diagnostics(mu, wt, scale, y, eta, pars)
}

.mln_reference <- function(refcat, labels, J) {
  if (is.character(refcat) && length(refcat) == 1L) {
    ref <- which(labels == refcat)
    if (length(ref) != 1L) stop("refcat must name a unique response column")
    return(ref)
  }
  if (!is.numeric(refcat) || length(refcat) != 1L || !is.finite(refcat) ||
      refcat < 1L || refcat > J || refcat != floor(refcat))
    stop("refcat must name or index a response column", call. = FALSE)
  as.integer(refcat)
}

.mln_prepare <- function(G) {
  # When gam(G = ...) reuses a setup it skips presetup. estimate.gam()
  # has already changed ML to REML before the two preparation hooks run.
  # Check only the original gam() call, never a method in a user's frame.
  caller <- sys.parent(3L)
  if (caller > 0L && identical(sys.function(caller), mgcv::gam) &&
      identical(get0("method", parent.frame(3L), inherits = FALSE), "ML"))
    stop("multinomial_logistic_normal requires REML, NCV or QNCV in gam()")
  family <- G$family
  family$nthreads <- .mln_threads(G$control$nthreads)
  family$ncv.threads <- .mln_threads(G$control$ncv.threads)
  if (max(family$nthreads, family$ncv.threads) > 1L && .mln_parallel() == "serial")
    warning("This build of inlaws has no OpenMP support. ",
            "The family will use one thread.", call. = FALSE)
  y <- G$y
  wt <- G$w
  if (!is.numeric(y) || !is.matrix(y) || ncol(y) != family$K + 1L)
    stop("multinomial_logistic_normal requires a count matrix with K + 1 columns")
  if (any(!is.finite(y) | y < 0 | y != floor(y)))
    stop("Counts must be finite nonnegative integers")
  totals <- rowSums(y)
  if (any(!is.finite(totals) | totals <= 0))
    stop("Row totals must be finite and positive")
  if (any(!is.finite(wt) | wt < 0) || !any(wt > 0))
    stop("Weights must be finite, nonnegative and not all zero")
  if (any(colSums(y[wt > 0, , drop = FALSE]) == 0))
    stop("Every category must occur in positive-weight observations")
  if (family$rank && all(totals[wt > 0] == 1))
    stop("To estimate factor loadings include totals greater than one")
  if (is.null(family$sigma) && all(totals[wt > 0] == 1))
    stop("To estimate dispersion include totals greater than one or supply fixed sigma")
  family$refcat <- .mln_reference(family$refcat, colnames(y), family$K + 1L)
  family$category.names <- colnames(y)
  if (is.null(family$category.names))
    family$category.names <- paste0("p", seq_len(ncol(y)))
  X <- G$X
  offset <- G$offset
  if (family$nlp == 1L && is.null(attr(X, "lpi"))) {
    attr(X, "lpi") <- list(seq_len(ncol(X)))
    offset <- list(offset)
  }
  if (length(attr(X, "lpi")) != family$nlp)
    stop("Supply ", family$K, " log-ratio formulas followed by ",
         family$n.sd, " log SD formulas and ", nrow(family$loading.map),
         " loading intercepts")
  if (family$rank) {
    jj <- attr(X, "lpi")
    for (j in family$K + family$n.sd + seq_len(nrow(family$loading.map))) {
      ix <- jj[[j]]
      if (length(ix) != 1L || sum(unlist(jj) == ix) != 1L ||
          !identical(as.integer(G$assign[[j]]), 0L) || any(X[, ix] != 1) ||
          (length(offset) >= j && any(offset[[j]] != 0)))
        stop("Each factor loading needs a separate intercept (~ 1) without an offset")
    }
  }
  if (family$rank > 1L) {
    # Fix the pivot rows for the entire fit, including neighbourhood
    # deletions and the null comparison. All loading blocks have the same
    # intercept design, so the pilot can choose their order at this point.
    B <- .mln_factor_pilot_matrix(y, wt, family, X, offset)
    pivot <- if (is.null(family$anchor.request)) .mln_factor_anchors(B) else
      .mln_resolve_anchors(family$anchor.request, family$refcat, colnames(y), ncol(y))
    family$anchors <- pivot
    family$anchor.categories <- family$category.names[-family$refcat][pivot]
    family$loading.map <- .mln_loading_map(family$K, family$rank, pivot)
    family$loading.start <- .mln_factor_triangular(B, pivot)[family$loading.map]
  }
  # A single packed third derivative can occupy hundreds of MiB. Check
  # the resolved optimizer here because mgcv can override an EFS request.
  stage <- .mln_stage()
  direct <- stage >= 8L && identical(G$method, "REML") && is.matrix(X) && is.double(X)
  rows <- if (stage >= 4L) min(nrow(y), family$ncv.block) else nrow(y)
  bytes <- 8 * rows * choose(family$nlp + 2L, 3L)
  if (length(G$sp) && !direct && !identical(G$optimizer[1L], "efs") &&
      bytes > 256 * 1024^2)
    warning("One array of third derivatives needs ", ceiling(bytes / 1024^2),
            " MiB. Reduce ncv_block_size or use REML with optimizer = 'efs' ",
            "and no neighbourhood argument.", call. = FALSE)
  # Only EFS needs this start. Recompute the flag when a setup is reused.
  use_pilot <- isTRUE(family$efs.pilot) && family$rank >= 4L && length(G$sp) &&
    identical(G$method, "REML") && identical(G$optimizer[1L], "efs")
  family$efs.start <- if (use_pilot) .mln_efs_start
  family$training.offset <- offset
  out <- list(X = X, offset = offset, family = .mln_callbacks(family))
  if (!is.null(family$sd.pool)) out$Sl <- .mln_pool_penalties(G)
  out
}

.mln_ll <- function(y, X, coef, wt, family, offset = NULL, deriv = 0,
                    d1b = 0, d2b = 0, Hp = NULL, rank = 0, fh = NULL,
                    D = NULL, eta = NULL, ncv = FALSE, sandwich = FALSE) {
  if (deriv > 3L) stop("Use outer BFGS or EFS for multinomial_logistic_normal")
  supplied <- !is.null(eta)
  # gam.fit5 flags the extra NCV pass. Held-out calls already use the
  # thread count supplied to the neighbourhood callback.
  if (ncv && !supplied && !is.null(family$ncv.threads))
    family$nthreads <- family$ncv.threads
  if (!supplied) eta <- .dirichlet_eta(X, coef, offset)
  if (is.null(wt)) wt <- rep(1, nrow(y))
  order <- if (supplied && deriv == 1L) 1L else c(0L, 2L, 3L, 3L)[deriv + 1L]
  stage <- .mln_stage()
  # mgcv requests only traces for the REML gradient. NCV needs the
  # individual Hessian derivatives even when the design is dense.
  direct <- stage >= 8L && deriv == 2L && !ncv && !supplied && !sandwich &&
    is.matrix(X) && is.double(X)
  if (stage >= 4L && order == 3L && !supplied && !sandwich &&
      !is.null(family$ncv.block) && nrow(y) > family$ncv.block)
    return(.mln_block_ll(y, X, eta, wt, family, d1b, deriv, fh, D, ncv, direct))
  metric <- if (direct) .Call(C_mln_trace_metric, X, attr(X, "lpi"), fh)
  z <- .mln_deriv(y, eta, wt, family, order, metric = metric)
  l0 <- numeric(nrow(y))
  active <- wt > 0
  l0[active] <- wt[active] * z$l0[active]
  out <- list(l = z$l, l0 = l0)
  if (!is.finite(z$l) || !deriv) return(out)
  if (!supplied && stage >= 3L) {
    out <- c(out, .mln_gh(X, z, family, d1b, deriv - 1L, fh, D, sandwich))
  } else if (!supplied) {
    tri <- family$tri
    out <- c(out, .inlaws_gamlss_gh(X, attr(X, "lpi"), z$l1, z$l2, tri$i2,
      l3 = z$l3, i3 = tri$i3, d1b = d1b, deriv = deriv - 1L,
      fh = fh, D = D, sandwich = sandwich))
  }
  if (ncv) out[c("l1", "l2", "l3")] <- list(z$l1, z$l2, z$l3)
  out
}

# Pooled counts are positive after validation. No transformation of
# individual sample proportions is needed, even for the starting values.
.mln_intercepts <- function(y, wt, family) {
  pooled <- log(colSums(wt * y))
  ref <- family$refcat
  c(pooled[-ref] - pooled[ref], rep(log(0.5), family$n.sd))
}

.mln_initial <- function(y, X, wt, offset, E, family) {
  jj <- attr(X, "lpi")
  if (is.null(wt)) wt <- rep(1, nrow(y))
  target <- .mln_intercepts(y, wt, family)
  if (family$rank)
    target <- c(target, .mln_factor_start(y, wt, family, X, offset, E))
  H <- if (is.null(E)) matrix(0, ncol(X), ncol(X)) else crossprod(E)
  rhs <- numeric(ncol(X))
  for (j in seq_along(jj)) {
    ix <- jj[[j]]
    part <- X[, ix, drop = FALSE]
    value <- target[j]
    if (length(offset) >= j && !is.null(offset[[j]])) value <- value - offset[[j]]
    H[ix, ix] <- H[ix, ix] + crossprod(part, wt * part)
    rhs[ix] <- rhs[ix] + drop(crossprod(part, wt * value))
  }
  eig <- eigen(H, symmetric = TRUE)
  keep <- eig$values > max(eig$values) * .Machine$double.eps^0.75
  basis <- eig$vectors[, keep, drop = FALSE]
  drop(basis %*% (crossprod(basis, rhs) / eig$values[keep]))
}

.mln_deviance <- function(y, eta, wt, family) {
  if (is.null(wt)) wt <- rep(1, nrow(y))
  l0 <- .mln_deriv(y, eta, wt, family, 0L)$l0
  ifelse(wt > 0, pmax(0, -2 * wt * l0), 0)
}

.mln_null <- function(y, wt, offset, family) {
  b <- .mln_intercepts(y, wt, family)
  if (family$rank) b <- c(b, .mln_factor_start(y, wt, family, offset = offset))
  X <- matrix(0, nrow(y), 0L)
  attr(X, "lpi") <- rep(list(integer()), length(b))
  off <- .dirichlet_eta(X, numeric(), offset)
  # With no extra variation and no offsets the pooled probabilities
  # maximise the multinomial null likelihood, including case weights.
  if (!family$rank && !family$n.sd && all(family$sigma == 0) && all(off == 0))
    return(-2 * .mln_deriv(y, sweep(off, 2L, b, "+"), wt, family, 0L)$l)

  if (family$rank) {
    # Keep the smaller workspace local to this intercept-only fit.
    family$null.fit <- TRUE
    # A poor pilot can give invalid trial parameters or a singular
    # information matrix. Restart on the requested rule in either case.
    value <- tryCatch(.mln_null_refine(y, wt, off, family, b), error = function(e) NULL)
    if (!is.null(value)) return(value)
  }
  fit <- .mln_null_bfgs(y, wt, off, family, b)
  if (fit$convergence) {
    warning("multinomial_logistic_normal intercept-only fit did not converge")
    return(NA_real_)
  }
  2 * fit$value
}

# Initialisation only. Share the smaller positive product rule between
# the unpenalised null fit and the first EFS coefficient solve.
.mln_pilot_rule <- function(family) {
  m <- if (family$rank == 1L) 5L else 3L
  if (.mln_factor_count(family) < 2 * m^family$rank) return(NULL)
  pilot <- family
  pilot$sparse.grid <- pilot$sparse_level <- NULL
  pilot$factor_nodes <- m
  pilot$nodes <- min(family$nodes, 9L)
  pilot$rule <- .mln_rule(pilot$nodes)
  pilot
}

# Obtain a starting vector in gam.fit5's current coordinates. Its
# penalty and design both depend on the initial smoothing parameters.
# The cheap product is never used for the smoothing criterion.
.mln_efs_start <- function(y, X, wt, offset, family, b, S) {
  pilot <- .mln_pilot_rule(family)
  if (is.null(pilot)) return(b)
  penalty <- function(a) sum(a * (S %*% a)) / 2
  objective <- function(a, f)
    .mln_ll(y, X, a, wt, f, offset, deriv = 0L)$l - penalty(a)
  original <- b
  for (iter in seq_len(12L)) {
    z <- .mln_ll(y, X, b, wt, pilot, offset, deriv = 1L)
    value <- z$l - penalty(b)
    if (!is.finite(value)) return(original)
    score <- drop(z$lb - S %*% b)
    info <- S - z$lbb
    # Some loading directions can initially have negative curvature.
    # Scale the coordinates before damping a nonpositive Newton matrix.
    scale <- 1 / sqrt(pmax(abs(diag(info)), 1e-6 * max(abs(info))))
    scaled <- info * tcrossprod(scale)
    eig <- eigen(scaled, symmetric = TRUE)
    direction <- crossprod(eig$vectors, scale * score) / pmax(0.01, eig$values)
    step <- scale * drop(eig$vectors %*% direction)
    if (sum(step * score) < 1e-9 * (1 + abs(value))) break
    step <- step / max(1, max(abs(step)) / 2)
    for (half in 0:6) {
      trial <- b + step
      next_value <- objective(trial, pilot)
      if (is.finite(next_value) && next_value > value) break
      step <- step / 2
    }
    if (!is.finite(next_value) || next_value <= value) break
    b <- trial
  }
  if (identical(original, b)) return(original)
  # Compare both starts on the requested rule with the same penalty.
  proposed <- objective(b, family)
  if (is.finite(proposed) && proposed > objective(original, family)) b else original
}

.mln_null_refine <- function(y, wt, off, family, b) {
  pilot <- .mln_pilot_rule(family)
  if (is.null(pilot)) return(NULL)
  start <- .mln_null_bfgs(y, wt, off, pilot, b, pilot = TRUE)
  if (start$convergence) return(NULL)

  # Refine on the original quadrature using a fixed Newton matrix.
  # Each predictor has one free intercept, so summing the weighted
  # partials over rows gives the intercept score and Hessian directly.
  b <- start$par
  z <- .mln_deriv(y, sweep(off, 2L, b, "+"), wt, family, 2L)
  if (!is.finite(z$l)) return(NULL)
  info <- -colSums(z$l2)
  z$l2 <- NULL
  R <- chol(matrix(info[family$tri$i2], length(b)))
  if (rcond(R) < 1e-6) return(NULL)

  # For R'R = information, ||R'^(-1) score||^2 estimates twice the
  # remaining gain in log likelihood. Scale the tolerance with the
  # case weights. Only take small uphill steps in this local model.
  for (iter in seq_len(6L)) {
    delta <- forwardsolve(t(R), colSums(z$l1))
    if (sum(delta^2) <= 1e-12 * (sum(wt) + abs(z$l))) return(-2 * z$l)
    step <- backsolve(R, delta)
    if (iter == 6L || max(abs(step)) > 0.25) break
    b <- b + step
    previous <- z$l
    z <- .mln_deriv(y, sweep(off, 2L, b, "+"), wt, family, 1L)
    if (!is.finite(z$l) || z$l < previous) return(NULL)
  }
  NULL
}

.mln_null_bfgs <- function(y, wt, off, family, b, pilot = FALSE) {
  # Cache the score when optim requests it immediately after the value.
  last <- z <- NULL
  fn <- function(par) {
    if (!identical(par, last)) {
      eta <- sweep(off, 2L, par, "+")
      z <<- .mln_deriv(y, eta, wt, family, 1L)
      last <<- par
    }
    -z$l
  }
  gr <- function(par) {
    fn(par)
    -colSums(z$l1)
  }
  ctrl <- list(fnscale = sum(wt), maxit = 100L, reltol = 1e-9)
  if (family$n.sd > 1L || family$rank) {
    # Information about a rare category's log SD can be orders of
    # magnitude smaller than for a common category's log ratio. Scale
    # the BFGS steps using local curvature, limiting the largest step.
    initial <- .mln_deriv(y, sweep(off, 2L, b, "+"), wt, family, 2L)
    info <- -colSums(initial$l2[, diag(family$tri$i2), drop = FALSE]) / sum(wt)
    ctrl$parscale <- 1 / sqrt(pmax(0.03, info))
    ctrl$maxit <- max(150L, 2L * length(b))
    ctrl$reltol <- if (pilot) 1e-8 else 1e-11
    # Reuse the initial score if optim asks for the same point.
    last <- b
    z <- initial[c("l", "l1")]
    rm(initial)
  }
  stats::optim(b, fn, gr, method = "BFGS", control = ctrl)
}

#' @rdname multinomial_logistic_normal
#' @export
multinomial_logistic_normal_formula <- function(formula, family, scale = ~ 1) {
  if (!inherits(formula, "formula") || length(formula) != 3L)
    stop("formula must be a two-sided formula with a matrix response")
  if (!inherits(family, "general.family") ||
      !identical(family$family, "multinomial_logistic_normal"))
    stop("family must be a multinomial_logistic_normal family")
  if (!is.null(family$sigma) && !missing(scale))
    stop("Omit scale when sigma is fixed")
  if (inherits(scale, "formula")) scale <- rep(list(scale), family$n.sd)
  if (!is.list(scale) || length(scale) != family$n.sd ||
      !all(vapply(scale, function(x) inherits(x, "formula") && length(x) == 2L,
                  logical(1L))))
    stop("scale must be a one-sided formula or a list of one such formula per SD")
  rhs <- stats::as.formula(as.call(list(as.name("~"), formula[[3L]])),
                           env = environment(formula))
  loading <- stats::as.formula("~ 1", env = environment(formula))
  c(list(formula), rep(list(rhs), family$K - 1L), unname(scale),
    rep(list(loading), nrow(family$loading.map)))
}

# Re-evaluate the marginal mass with a different rule at the fitted
# coefficients. Agreement is a sensitivity check, not an error bound.
.mln_accuracy <- function(object) {
  fam <- object$family
  if (!fam$rank && !is.null(fam$sigma) && all(fam$sigma == 0)) return(invisible(NULL))
  eta <- as.matrix(object$linear.predictors)
  keep <- object$prior.weights > 0
  if (fam$n.sd > 0L) {
    near <- colSums(eta[keep, fam$K + seq_len(fam$n.sd), drop = FALSE] >= log(1e-4)) == 0L
    if (all(near)) {
      alternative <- if (fam$rank) "fixing sigma = 0" else "fitting multinomial()"
      warning("Fitted dispersion is near zero. Consider ", alternative, ".", call. = FALSE)
    } else if (any(near)) {
      warning("Fitted SD near zero for dispersion group(s) ",
              paste(which(near), collapse = ", "), ". Consider pooling groups.",
              call. = FALSE)
    }
  }
  y <- object$y[keep, , drop = FALSE]
  eta <- eta[keep, , drop = FALSE]
  if (fam$rank) {
    b <- matrix(0, fam$K, fam$rank)
    b[fam$loading.map] <- eta[1L, fam$K + fam$n.sd + seq_len(nrow(fam$loading.map))]
    if (max(abs(b)) < 1e-4) {
      warning("Factor loadings are near zero. Compare with rank = 0.", call. = FALSE)
    } else if (fam$rank > 1L) {
      if (min(svd(b, nu = 0, nv = 0)$d) < 1e-4)
        warning("Nearly dependent loading directions. Compare with rank = ",
                fam$rank - 1L, ".", call. = FALSE)
      if (min(abs(diag(b[fam$anchors, , drop = FALSE]))) < 1e-4)
        warning("A diagonal loading is near zero. Check the choice of anchors.", call. = FALSE)
    }
  }
  coarse <- .mln_deriv(y, eta, NULL, fam, 0L)$l0
  # Always check the fitted rule against a positive product grid.
  sparse <- !is.null(fam$sparse.grid)
  fam$sparse.grid <- NULL
  fam$nodes <- if (fam$nodes <= 50L) fam$nodes + 10L else fam$nodes - 10L
  fam$rule <- .mln_rule(fam$nodes)
  if (fam$rank >= 4L) {
    step <- if ((fam$factor_nodes + 2)^fam$rank <= 80^3) 2L else -2L
    fam$factor_nodes <- fam$factor_nodes + step
  } else if (fam$rank)
    fam$factor_nodes <- fam$factor_nodes + if (fam$factor_nodes <= 70L) {
      if (fam$rank > 1L) 4L else 10L
    } else -10L
  check <- .mln_deriv(y, eta, NULL, fam, 0L)$l0
  if (any(!is.finite(coarse)) || any(!is.finite(check)) || any(abs(check - coarse) > 1e-4) || any(coarse > 1e-5))
    warning("Multinomial logistic-normal quadrature is sensitive to node count. ",
            if (sparse) "Compare with a product rule using sparse_level = NULL." else
            if (fam$rank) "Increase nodes and factor_nodes before interpreting the fit." else
              "Check dispersion and refit with more nodes before interpreting the fit.",
            call. = FALSE)
  invisible(NULL)
}

.mln_link <- function(object, newdata, ...) {
  eta <- if (is.null(newdata)) stats::predict(object, type = "link", ...) else
    stats::predict(object, newdata = newdata, type = "link", ...)
  as.matrix(eta)
}

#' @rdname multinomial_logistic_normal
#' @export
multinomial_logistic_normal_covariance <- function(object, newdata = NULL,
                                                   refcat = object$family$refcat, ...) {
  family <- object$family
  if (!inherits(object, "gam") || !identical(family$family, "multinomial_logistic_normal"))
    stop("Expected a multinomial_logistic_normal GAM", call. = FALSE)
  K <- family$K
  ref <- .mln_reference(refcat, family$category.names, K + 1L)
  eta <- .mln_link(object, newdata, ...)
  pars <- .mln_parameters(eta, family)
  v <- pars$sd^2
  labels <- family$category.names[-ref]
  out <- array(v[, ref], c(nrow(eta), K, K),
               dimnames = list(rownames(eta), labels, labels))
  for (j in seq_len(K)) out[, j, j] <- v[, ref] + v[, j + (j >= ref)]
  for (axis in seq_len(family$rank)) {
    a <- if (family$rank == 1L) pars$loading else matrix(pars$loading[, , axis], nrow(eta))
    b <- a[, -ref, drop = FALSE] - a[, ref]
    for (j in seq_len(K)) out[, j, ] <- out[, j, ] + b * b[, j]
  }
  out[!stats::complete.cases(eta), , ] <- NA_real_
  out
}

# A simultaneous orthogonal change of axes acts on the right of both
# the category loadings and row scores. Keep the rank-one fitted signs.
.mln_reporting_axes <- function(object, rotation, target) {
  f <- object$family
  if (!inherits(object, "gam") || !identical(f$family, "multinomial_logistic_normal") ||
      !isTRUE(f$rank > 0L))
    stop("Expected a multinomial_logistic_normal GAM with positive rank", call. = FALSE)
  if (rotation != "procrustes" && !is.null(target))
    stop("Use target only with rotation = 'procrustes'", call. = FALSE)
  B <- matrix(.mln_loading_array(object$linear.predictors[1L, , drop = FALSE], f),
              f$K + 1L, f$rank, dimnames = list(f$category.names, NULL))
  Q <- diag(f$rank)
  if (rotation != "raw") {
    if (f$rank > 1L) {
      pivot <- B[-f$refcat, , drop = FALSE][f$anchors, , drop = FALSE]
      diag(Q) <- ifelse(diag(pivot) < 0, -1, 1)
    }
    Q <- Q %*% .mln_factor_rotation(B %*% Q, rotation, target)
  }
  colnames(Q) <- paste0("factor", seq_len(f$rank))
  list(loadings = B %*% Q, Q = Q)
}

#' @rdname multinomial_logistic_normal
#' @export
multinomial_logistic_normal_loadings <- function(
    object, refcat = object$family$refcat,
    rotation = c("triangular", "principal", "varimax", "procrustes", "raw"),
    target = NULL) {
  B <- .mln_reporting_axes(object, match.arg(rotation), target)$loadings
  f <- object$family
  ref <- .mln_reference(refcat, f$category.names, f$K + 1L)
  B <- sweep(B, 2L, B[ref, ], "-")
  if (f$rank == 1L) return(B[, 1L])
  B
}

#' @rdname multinomial_logistic_normal
#' @export
multinomial_logistic_normal_scores <- function(
    object, rotation = c("triangular", "principal", "varimax", "procrustes", "raw"),
    target = NULL) {
  Q <- .mln_reporting_axes(object, match.arg(rotation), target)$Q
  f <- object$family
  y <- object$y
  keep <- object$prior.weights > 0
  # Use positive weights for posterior covariances even after a sparse fit.
  f$sparse.grid <- NULL
  # Each observed count vector updates its own factor distribution once.
  # Prior weights multiply the log mass after marginalisation.
  z <- .mln_factor_deriv(y[keep, , drop = FALSE],
                         object$linear.predictors[keep, , drop = FALSE],
                         rep(1, sum(keep)), f, 0L, scores = TRUE)$scores
  if (f$rank == 1L) {
    out <- matrix(NA_real_, nrow(y), 2L, dimnames = list(rownames(y), c("mean", "sd")))
    out[keep, ] <- z
    out[, 1L] <- out[, 1L] * Q[1L, 1L]
    return(out)
  }
  labels <- colnames(Q)
  mean <- sd <- matrix(NA_real_, nrow(y), f$rank, dimnames = list(rownames(y), labels))
  V <- array(NA_real_, c(nrow(y), f$rank, f$rank),
             dimnames = list(rownames(y), labels, labels))
  mean[keep, ] <- z$mean %*% Q
  rows <- which(keep)
  for (i in seq_along(rows)) {
    v <- crossprod(Q, z$covariance[i, , ] %*% Q)
    V[rows[i], , ] <- v
    sd[rows[i], ] <- sqrt(pmax(0, diag(v)))
  }
  list(mean = mean, sd = sd, covariance = V)
}

#' @rdname multinomial_logistic_normal
#' @export
multinomial_logistic_normal_center <- function(object, newdata = NULL, ...) {
  family <- object$family
  if (!inherits(object, "gam") || !identical(family$family, "multinomial_logistic_normal"))
    stop("Expected a multinomial_logistic_normal GAM", call. = FALSE)
  eta <- .mln_link(object, newdata, ...)
  p <- .logistic_normal_center(eta[, seq_len(family$K), drop = FALSE], family$refcat)
  dimnames(p) <- list(rownames(eta), family$category.names)
  p
}

#' @rdname multinomial_logistic_normal
#' @export
multinomial_logistic_normal_log_mass <- function(object, y, newdata = NULL, ...) {
  family <- object$family
  if (!inherits(object, "gam") || !identical(family$family, "multinomial_logistic_normal"))
    stop("Expected a multinomial_logistic_normal GAM", call. = FALSE)
  if (!is.matrix(y) || !is.numeric(y) || ncol(y) != family$K + 1L ||
      any(!is.finite(y) | y < 0 | y != floor(y)) ||
      any(!is.finite(rowSums(y)) | rowSums(y) <= 0))
    stop("Supply a matrix of nonnegative integer counts with positive row totals")
  if (!is.null(colnames(y)) && !is.null(colnames(object$y)) &&
      !identical(colnames(y), colnames(object$y)))
    stop("Count columns must be in the original response order")
  eta <- .mln_link(object, newdata, ...)
  if (nrow(y) != nrow(eta)) stop("Supply one count vector per prediction row")
  result <- rep(NA_real_, nrow(y))
  ok <- stats::complete.cases(eta)
  if (any(!is.finite(eta[ok, , drop = FALSE])) ||
      any(eta[ok, family$K + seq_len(family$n.sd), drop = FALSE] >= log(1e4)))
    stop("Link predictions are outside the numerical range for integration")
  if (any(ok)) {
    result[ok] <- .mln_deriv(y[ok, , drop = FALSE], eta[ok, , drop = FALSE],
                             NULL, family, 0L)$l0
  }
  result
}
