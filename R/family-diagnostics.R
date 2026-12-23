#' Response distributions for fitted-model diagnostics
#'
#' Every inlaws family supplies a `gratia_diagnostics(mu, wt, scale, y, eta)`
#' function. It returns available response moments and functions bound to the
#' supplied fitted parameters. No gratia installation is needed to construct or fit a
#' family. The native `rd`, `cdf` and `qf` functions keep their existing arguments.
#'
#'   Inflated-beta callbacks consume link-scale predictor matrices and supply
#'   complete response moments and both endpoint left limits. Deviance
#'   residuals are undefined; use PIT, quantile, response or Pearson diagnostics.
#'
#' @details Count families supply CDF left limits, including at zero and between
#'   integers. Mixture and ordered-beta moments describe the complete response.
#'   Continuous hurdle families include the probability jump at zero. Their
#'   moments and simulations combine the zero and positive components.
#'   Cumulative-link probability functions use the latent predictor `eta` and
#'   its moments describe numeric category values. Adjacent-category diagnostics
#'   use the location and threshold predictors to compute the complete grade
#'   distribution and its moments. Blended GEV, GPD,
#'   generalized gamma and log-logistic families report whether moments exist.
#'   Probability diagnostics remain available when a required moment is undefined.
#'
#'   For [beta_binomial()] and [zibeta_binomial()], model checks use the number
#'   of successes. The trial totals come from the rows used to fit the model or
#'   from a two-column response in `y` that gives successes and failures. For
#'   `zibeta_binomial()`, the chance of observing zero includes zeros from both
#'   parts of the model. The cumulative probability just below zero is zero.
#'   CDFs and quantiles use bounded blocks of beta-binomial probabilities,
#'   including for [dirmult()] and [dirmult_long()] margins. A tail sum requiring more than
#'   one million terms raises an error. Short tails remain available for
#'   larger groups with integer totals up to `2^53`.
#'
#'   For [betals()], [beta_binomial()] and [zibeta_binomial()], simulated QQ
#'   and worm plots compute deviance residuals from each simulated response.
#'   They keep the fitted precision, case weights, trial totals and any
#'   zero-inflation probabilities fixed. For grouped observations the
#'   `diagnostic_residuals(y, type)` callback accepts success counts or
#'   two columns of successes and failures with the same trial totals.
#'
#'   For [beta_nb()], a response residual is the observed count minus the
#'   expected count. A Pearson check in gratia requires finite variance for every
#'   fitted observation (`shape > 1`). Use
#'   `gratia::appraise(fit, type = "quantile")` to check the fit even when
#'   variance is infinite. Probability and simulation checks also work
#'   in that case.
#'
#'   For [bgevlss()], [egpdlss()], [dirichlet()], [dirmult()], [logistic_normal()],
#'   [multinomial_logistic_normal()] and [zoibetals()], `gratia::appraise(fit)`
#'   uses quantile residuals by default.
#'   A deviance contribution for a whole row cannot provide a separate
#'   residual for each component.
#'
#'   Dirichlet and Dirichlet-multinomial diagnostics provide a matrix of marginal
#'   response moments and CDFs, and simulate response columns jointly. They do
#'   not supply a joint inverse CDF. Componentwise Pearson residuals use marginal
#'   variances. Dirichlet deviance residuals are undefined; the componentwise
#'   Dirichlet-multinomial interface also requires PIT, quantile, response or
#'   Pearson residuals. Its existing native row-level deviance remains available
#'   through `residuals()`.
#'
#'   For [multinomial_logistic_normal()], diagnostics use marginal count means,
#'   variances and CDFs that account for variation in the latent proportions
#'   and multinomial sampling. Joint simulations draw new proportions and
#'   preserve the observed row totals.
#'
#'   For [multinomial_long()] and [dirmult_long()], each group contributes
#'   a single deviance residual to `residuals(fit)`. Diagnostic plots use
#'   one value per category in the original row order. The margins are
#'   binomial for multinomial counts and beta-binomial for Dirichlet-multinomial
#'   counts. The former supply signed marginal deviance residuals. The latter
#'   default to randomised quantile residuals in gratia. Both simulate all
#'   categories together at the observed total, preserving dependence.
#'
#'   For [logistic_normal()], diagnostics provide arithmetic response means, marginal
#'   variances and CDFs, and joint simulation. The moments and CDFs for three
#'   or more parts use deterministic numerical integration; two-part CDFs are
#'   evaluated on the logit scale. Componentwise response and Pearson
#'   diagnostics use the arithmetic means and marginal variances. Obtain
#'   row-level Pearson distances with `residuals(fit, type = "pearson")`.
#'
#'   For [mvt()], diagnostics report means, variances, probabilities,
#'   quantiles and residuals for each response column. Simulated reference
#'   plots use draws that preserve the dependence between columns. Response
#'   residuals require degrees of freedom above 1 and Pearson residuals
#'   require degrees of freedom above 2. Probability integral transform
#'   (PIT) and quantile residuals also work when these moments are undefined.
#'
#'   Censored families decode the observed intervals for probability diagnostics.
#'   Traditional simulated QQ and worm references additionally require an
#'   explicit `observe` rule, even when all realised observations are exact:
#'   exact values do not identify unobserved censoring thresholds. Use
#'   `censoring_process()` for common fixed limits, including `lower = 0` and
#'   `upper = Inf` for an uncensored positive response. Custom observation
#'   functions must apply a row-independent rule; stored vectors of row-specific
#'   thresholds are not aligned by this interface. Public response samplers and
#'   posterior draws continue to describe the underlying uncensored response.
#' @seealso [censoring_process()], [grouped_response_draws()] for simulation
#'   with fitted or new group totals at each coefficient draw.
#' @name family_diagnostics
NULL

# gratia can supply one column per draw even for a single predictor.
# Only location-scale families model the second parameter by row.
.inlaws_diagnostic_nuisance <- function(family, mu) {
  if (!inherits(family, "general.family")) return(family$getTheta(TRUE))
  if (!is.matrix(mu) || ncol(mu) != 2L)
    stop(family$family, " diagnostics require two parameter columns.", call. = FALSE)
  mu[, 2L]
}

# These factories capture the constructor's distribution functions, whose
# parameter environments are shared with getTheta()/putTheta(). Rebuilding or
# serializing the family therefore keeps diagnostics and fitting in agreement.
.inlaws_diagnostic_family <- function(family, kind, observe = NULL) {
  force(family); force(kind); force(observe)
  family$gratia_diagnostics <- NULL
  if (!is.null(observe) && !is.function(observe))
    stop("observe must be a function or NULL", call. = FALSE)
  factory <- function(mu, wt, scale, y, eta) {
    if (kind == "hyper_poissonls")
      return(.hp_diagnostics(family, mu, wt, scale, y, eta))
    if (kind == "beta_nb")
      return(.beta_nb_diagnostics(family, mu, wt, scale))
    out <- list()
    count <- kind %in% c("nbls", "cmp", "cmpls", "gpoisson", "pig", "pigls", "mixture")
    censored <- kind %in% c("cgamma", "cgammals", "clognormal", "clognormalls", "cgen_gammalss")
    m <- if (is.matrix(mu)) mu[, 1L] else mu
    if (count || censored || kind %in% c("log_logistic", "log_logisticls")) out$mean <- m
    if (count) {
      # ceil(q)-1 also gives the correct left limit between support values.
      out$cdf_left <- function(q, log_p = FALSE, lower_tail = TRUE) {
        lp <- family$cdf(ceiling(q) - 1, mu, wt, scale, logp = TRUE)
        .inlaws_log_probability(lp, log_p, lower_tail)
      }
      out$variance <- switch(kind,
        nbls = m + m^2 / mu[, 2L],
        cmp = family$variance(m),
        cmpls = vapply(.cmp_moments(m, mu[, 2L], family$control), `[[`, numeric(1), "variance"),
        gpoisson = family$variance(m), pig = family$variance(m),
        pigls = m + mu[, 2L] * m^2,
        mixture = {
          out$cdf <- function(q, log_p = FALSE, lower_tail = TRUE)
            .zinb_cdf(q, mu, family$hurdle, log_p, lower_tail)
          out$cdf_left <- function(q, log_p = FALSE, lower_tail = TRUE)
            out$cdf(ceiling(q) - 1, log_p, lower_tail)
          moments <- .zinb_moments(mu, family$hurdle, if (!missing(eta)) eta)
          out$mean <- moments$mean
          moments$variance
        })
    }
    if (kind == "cumulative_link") {
      pars <- if (is.null(eta)) mu else eta
      out$cdf <- function(q, log_p = FALSE, lower_tail = TRUE)
        family$cdf(q, pars, wt, scale, log.p = log_p, lower.tail = lower_tail)
      out$cdf_left <- function(q, log_p = FALSE, lower_tail = TRUE)
        out$cdf(ceiling(q) - 1, log_p, lower_tail)
      out$qf <- function(p, log_p = FALSE, lower_tail = TRUE)
        family$qf(p, pars, wt, scale, log.p = log_p, lower.tail = lower_tail)
      out$rd <- function() as.numeric(family$rd(pars, wt, scale))
      R <- length(family$getTheta(TRUE)) + 1L
      survival <- matrix(vapply(seq_len(R - 1L), function(k)
        out$cdf(k, lower_tail = FALSE), numeric(length(pars))), nrow = length(pars))
      out$mean <- 1 + rowSums(survival)
      out$variance <- 1 + drop(survival %*% (2 * seq_len(R - 1L) + 1)) - out$mean^2
      out$diagnostic_residuals <- function(y, type) {
        if (type == "response") return(y - out$mean)
        if (type == "pearson") return(sqrt(rep_len(wt, length(y))) * (y - out$mean) / sqrt(out$variance))
        d <- family$dev.resids(y, pars, rep_len(wt, length(y)))
        attr(d, "sign") * sqrt(pmax(0, d))
      }
    }
    if (kind == "ordbeta") {
      th <- family$getTheta(TRUE)
      linear <- if (is.null(eta)) stats::qlogis(mu) else eta
      p <- .ordbeta_components(linear, th)
      out$mean <- p[, 3L] + p[, 2L] * mu
      out$variance <- p[, 3L] + p[, 2L] * (mu^2 + mu * (1 - mu) / (1 + th[1L])) - out$mean^2
      out$cdf_left <- function(q, log_p = FALSE, lower_tail = TRUE) {
        q <- rep_len(q, length(mu))
        lp <- family$cdf(q, mu, wt, scale, logp = TRUE)
        lp[q == 0] <- -Inf
        lp[q == 1] <- stats::plogis(th[3L] - linear[q == 1], log.p = TRUE)
        .inlaws_log_probability(lp, log_p, lower_tail)
      }
    }
    if (censored) {
      out$bounds <- .inlaws_censor_bounds
      # The generic extended-family likelihood evaluates ls(y[i]), losing
      # the censor attribute. Use the same row kernels as aic() on intact
      # intervals, with the nuisance estimate from this fit.
      if (kind %in% c("cgamma", "clognormal")) {
        theta <- family$getTheta()
        out$log_lik <- function(y) {
          ll <- if (kind == "cgamma") {
            .cg_loglik(y, m, theta, deriv = FALSE)[, 1L]
          } else {
            .clnormal_eval(y, m, theta)$ell[, 1L]
          }
          .inlaws_weighted_log_lik(ll, wt)
        }
      }
      out$reference_available <- is.function(observe)
      out$reference_reason <- "Supply the censoring observation process to generate reference residuals."
      if (is.function(observe)) out$observe <- observe
      if (kind != "cgen_gammalss") {
        nuisance <- .inlaws_diagnostic_nuisance(family, mu)
        out$variance <- if (kind %in% c("cgamma", "cgammals"))
          m^2 * nuisance else m^2 * expm1(nuisance^2)
      }
    }
    if (kind %in% c("gen_gammalss", "cgen_gammalss")) {
      out$continuous <- TRUE
      out$mean <- m
      out$variance <- .gen_gamma_variance(mu)
      out$variance_available <- all(mu[, 3L] > .5)
      out$moment_reason <- "Generalized gamma variance requires r > 0.5 (1 + 2*sigma*Q > 0)."
    }
    if (kind == "scatlss") {
      out$continuous <- TRUE
      out$mean <- m
      out$variance <- .scatlss_variance(mu)
    }
    if (kind == "egpdlss") {
      out <- .egpd_moments(mu)
      out$continuous <- TRUE
      out$moment_reason <- "Extended GPD means require shape < 1 and variances require shape < 0.5."
      out$cdf <- function(q, log_p = FALSE, lower_tail = TRUE)
        family$cdf(q, mu, wt, scale, log_p = log_p, lower.tail = lower_tail)
      out$qf <- function(p, log_p = FALSE, lower_tail = TRUE)
        family$qf(p, mu, wt, scale, log.p = log_p, lower.tail = lower_tail)
    }
    if (kind == "gpd") {
      shape <- mu[, 2L]
      out$continuous <- TRUE
      out$mean <- ifelse(shape < 1, m / (1 - shape), NA_real_)
      out$variance <- ifelse(shape < .5, m^2 / ((1 - shape)^2 * (1 - 2 * shape)), Inf)
      out$mean_available <- all(shape < 1)
      out$variance_available <- all(shape < .5)
      out$moment_reason <- "GPD means require shape < 1 and variances require shape < 0.5."
    }
    if (kind %in% c("log_logistic", "log_logisticls")) {
      s <- .inlaws_diagnostic_nuisance(family, mu)
      out$continuous <- TRUE
      out$variance <- .llog_variance(m, s)
      out$variance_available <- all(s < .5)
      out$moment_reason <- "Log-logistic variance requires log-response scale < 0.5."
    }
    if (kind %in% c("weibull", "weibulls")) {
      k <- .inlaws_diagnostic_nuisance(family, mu)
      out$continuous <- TRUE
      out$mean <- m
      out$variance <- exp(.weibull_log_variance(m, k))
      out$cdf <- function(q, log_p = FALSE, lower_tail = TRUE)
        .weibull_probability(q, m, k, lower.tail = lower_tail, log.p = log_p)
      out$qf <- function(p, log_p = FALSE, lower_tail = TRUE)
        .weibull_probability(p, m, k, quantile = TRUE, lower.tail = lower_tail, log.p = log_p)
      out$rd <- function() .weibull_random(m, k)
      out$diagnostic_residuals <- function(y, type)
        .weibull_residuals(y, m, k, wt, type)
    }
    if (kind == "betals") {
      out$continuous <- TRUE
      out$mean <- m
      out$variance <- m * (1 - m) / (1 + mu[, 2L])
      out$diagnostic_residuals <- function(y, type)
        .beta_residual_values(y, mu, wt, type)
    }
    if (kind == "betabinomial") {
      trials <- if (is.matrix(y) && NCOL(y) == 2L) rowSums(y) else family$trials
      if (is.null(trials) || length(trials) != NROW(mu))
        stop("Beta-binomial diagnostics require trial totals in fitting order", call. = FALSE)
      # Preserve matching finite logits when probabilities round to 0 or 1.
      # Precision is independent and can have its own rounding error.
      logit <- stats::qlogis(m)
      if (!missing(eta) && !is.null(eta)) {
        same <- which(stats::plogis(eta[, 1L]) == m)
        logit[same] <- eta[same, 1L]
      }
      out <- .inlaws_bb_distribution(m, mu[, 2L], trials, logit)
      predictors <- cbind(logit, log(mu[, 2L]))
      out$diagnostic_residuals <- function(y, type)
        .beta_residual_values(y, mu, wt, type, trials, predictors)
    }
    if (kind %in% c("dirichlet", "dirmult")) {
      pars <- if (is.null(eta)) mu else eta
      pr <- .dirichlet_parameters(pars)
      # A dominant component can round to one. Sum the remaining
      # components directly for those rows to preserve the complement.
      rest <- 1 - pr$mu
      dominant <- which(pr$mu > 0.5, arr.ind = TRUE)
      if (nrow(dominant)) {
        others <- pr$mu
        others[dominant] <- 0
        rest[dominant] <- rowSums(others)[dominant[, 1L]]
      }
      out$independent <- FALSE
      out$joint_available <- TRUE
      out$dependence_reason <- "Response columns share a fixed row sum."
      out$qf <- NULL # A multivariate distribution has no joint inverse CDF.
      out$mean <- pr$mu
      out$variance <- pr$mu * rest / (1 + pr$phi)
      if (kind == "dirichlet") {
        a <- pr$mu * pr$phi
        b <- rest * pr$phi
        out$continuous <- TRUE
        out$cdf <- function(q, log_p = FALSE, lower_tail = TRUE)
          stats::pbeta(q, a, b, log.p = log_p, lower.tail = lower_tail)
        out$rd <- function() family$rd(pars, wt, scale)
      } else {
        if (!is.matrix(y) || NROW(y) != NROW(mu) || NCOL(y) != NCOL(pr$mu))
          stop("Dirichlet-multinomial diagnostics require the response count matrix", call. = FALSE)
        if (any(!is.finite(pars[, NCOL(pars)])) || any(!is.finite(pr$mu)))
          stop("Dirichlet-multinomial diagnostics require finite log concentration and valid probabilities",
               call. = FALSE)
        total <- rowSums(y)
        out$mean <- pr$mu * total
        out$variance <- pr$mu * rest * total * (1 + (total - 1) / (1 + pr$phi))
        cdf <- .inlaws_dirmult_cdf(pr, rest, total)
        out$cdf <- function(q, log_p = FALSE, lower_tail = TRUE)
          matrix(cdf(q, log_p, lower_tail), NROW(mu))
        out$cdf_left <- function(q, log_p = FALSE, lower_tail = TRUE)
          matrix(cdf(ceiling(q) - 1, log_p, lower_tail), NROW(mu))
        out$rd <- function() {
          probabilities <- .inlaws_dirmult_probabilities(pr$mu, pr$logmu, pr$phi)
          dimnames(probabilities) <- dimnames(y)
          .inlaws_multinomial_draw(probabilities, total)
        }
      }
      out$diagnostic_residuals <- function(y, type) {
        if (type == "response") return(y - out$mean)
        if (type == "pearson") return((y - out$mean) / sqrt(out$variance))
        stop(if (kind == "dirichlet") "Dirichlet deviance residuals are undefined" else
          "Componentwise Dirichlet-multinomial deviance residuals are unavailable; use PIT, quantile, response or Pearson residuals", call. = FALSE)
      }
    }
    out
  }
  family$gratia_diagnostics <- factory
  family
}

# Only for unweighted log densities or masses. Clear excluded rows before
# multiplication so a zero-probability observation cannot produce 0 * -Inf.
.inlaws_weighted_log_lik <- function(log_prob, wt) {
  if (is.null(wt)) return(log_prob)
  if (length(wt) != length(log_prob)) wt <- rep_len(wt, length(log_prob))
  log_prob[wt == 0] <- 0
  wt * log_prob
}

.inlaws_log_probability <- function(lp, log_p, lower_tail) {
  if (!lower_tail) lp <- log(-expm1(lp))
  if (log_p) lp else exp(lp)
}

.inlaws_censor_bounds <- function(y) {
  if (is.matrix(y)) { value <- y[, 1L]; limit <- y[, 2L] } else {
    value <- as.numeric(y); limit <- attr(y, "censor")
    if (is.null(limit)) limit <- value
  }
  list(lower = pmin(value, limit), upper = pmax(value, limit))
}

# Use the log-tail recurrence and inverse with no structural zeros. Keep
# the unweighted log mass private to the zero-inflated family.
.inlaws_bb_distribution <- function(p, phi, trials, logit = stats::qlogis(p)) {
  if (length(trials) != length(p))
    stop("Beta-binomial diagnostics require one trial total per observation", call. = FALSE)
  d <- .zibb_distribution(p, phi, 0, trials, cbind(logit, log(phi), -Inf))
  d[c("mean", "variance", "cdf", "cdf_left", "qf", "rd")]
}

.inlaws_dirmult_cdf <- function(pr, rest, total) {
  phi <- rep(pr$phi, ncol(pr$mu))
  trials <- rep(total, ncol(pr$mu))
  regular <- is.finite(phi) & phi > 0
  if (any(regular)) {
    bb <- .inlaws_bb_distribution(pr$mu[regular], phi[regular], trials[regular],
      pr$logmu[regular] - log(rest[regular]))$cdf
    if (all(regular)) return(bb)
  }

  # At infinite concentration the margins are binomial. At zero they
  # are the total times Bernoulli(p). A zero total stays a point mass.
  n <- trials[!regular]
  if (any(!is.finite(n) | n < 0 | n != floor(n) | n > 2^53))
    stop("Dirichlet-multinomial diagnostics require integer totals up to 2^53", call. = FALSE)
  scale <- ifelse(phi[!regular] == 0, pmax(1, n), 1)
  limit <- .multinomial_margin_cdf(pr$mu[!regular], rest[!regular], n / scale)
  function(q, log_p = FALSE, lower_tail = TRUE) {
    q <- rep_len(floor(q), length(phi))
    result <- numeric(length(phi))
    if (any(regular)) result[regular] <- bb(q[regular], log_p, lower_tail)
    result[!regular] <- limit(q[!regular] / scale, log_p, lower_tail)
    result
  }
}

.inlaws_dirmult_probabilities <- function(p, logp, phi) {
  # Overflow of exp(log concentration) removes the Dirichlet variation
  # for just those groups. Underflow uses the single winner below.
  draw <- is.finite(phi)
  if (all(draw)) return(.inlaws_dirichlet_draw(p * phi, logp))
  if (any(draw))
    p[draw, ] <- .inlaws_dirichlet_draw(p[draw, , drop = FALSE] * phi[draw],
      logp[draw, , drop = FALSE])
  p
}

.inlaws_dirichlet_draw <- function(a, log_mu) {
  # Gamma(a + 1) * U^(1/a) on the log scale avoids underflow at small shapes.
  g <- log(stats::rgamma(length(a), a + 1))
  log_u <- matrix(log(stats::runif(length(a))), NROW(a))
  z <- g + log_u / a
  # At subnormal concentration all log draws can overflow to -Inf.
  # The largest component then rounds to one. Compare -log(U) / mu
  # in log space, cancelling the common concentration before division.
  lost <- which(rowSums(z == -Inf) == ncol(z))
  if (length(lost)) {
    winner <- max.col(log_mu[lost, , drop = FALSE] -
                        log(-log_u[lost, , drop = FALSE]), ties.method = "first")
    z[cbind(lost, winner)] <- 0
  }
  z <- exp(z - apply(z, 1L, max))
  z / rowSums(z)
}

#' A fixed censoring rule for diagnostic simulations
#'
#' @param lower,upper Scalar limits shared by all observations. Values below
#'   `lower` are left censored; values above `upper` are right censored.
#' @return A function encoding a simulated vector with a `censor` attribute.
#' @details Pass this function as `observe` to a censored family constructor.
#'   The same scalar limits are applied after subsetting and missing-row removal.
#'   Row-specific limits are not supported by this helper. Without a known rule,
#'   censored families retain interval PIT/quantile diagnostics but cannot generate
#'   traditional distribution-based QQ or worm reference residuals. The rule is
#'   used only for diagnostic references, not public or posterior response draws.
#' @export
#' @examples
#' f <- cgamma(theta = 0.6, observe = censoring_process(lower = 0.4))
#' f$gratia_diagnostics(rep(2, 3), 1, 1, c(1, 2, 3), NULL)$observe(c(.1, 1, 2))
censoring_process <- function(lower = 0, upper = Inf) {
  if (!is.numeric(lower) || !is.numeric(upper) || length(lower) != 1L ||
      length(upper) != 1L || is.na(lower) || is.na(upper) || lower < 0 || lower >= upper)
    stop("censoring limits must be ordered nonnegative scalars", call. = FALSE)
  force(lower); force(upper)
  function(y) {
    value <- pmin(upper, pmax(lower, y))
    structure(value, censor = ifelse(y < lower, -Inf, ifelse(y > upper, Inf, y)))
  }
}
