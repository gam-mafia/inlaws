.mvt_parameters <- function(eta, D, min.df) {
  df_col <- 2L * D + 1L
  if (!is.matrix(eta) || !is.numeric(eta) || ncol(eta) != df_col + choose(D, 2L) ||
      any(!is.finite(eta))) {
    stop("mvt distribution callbacks require a finite matrix of link predictors", call. = FALSE)
  }
  components <- seq_len(D)
  df_eta <- eta[, df_col]
  excess <- exp(df_eta)
  df <- min.df + excess
  if (any(df <= 0))
    stop("mvt degrees of freedom are below numerical range", call. = FALSE)

  # Work with the gap to each moment threshold before adding the lower bound.
  # This preserves moment existence when rounded df equals the threshold.
  mean_exists <- min.df >= 1 | excess > 1 - min.df
  log_gap <- if (min.df == 2) df_eta else log(pmax(0, excess + (min.df - 2)))
  log_ratio <- log(2) - log_gap
  log_variance_factor <- pmax(0, log_ratio) + log1p(exp(-abs(log_ratio)))
  list(location = eta[, components, drop = FALSE],
       log_scale = eta[, D + components, drop = FALSE],
       theta = eta[, -seq_len(df_col), drop = FALSE],
       df = df, mean_exists = mean_exists,
       log_variance_factor = log_variance_factor)
}

.mvt_rng <- function(D, min.df, component.names = NULL) {
  force(D); force(min.df); force(component.names)
  function(mu, wt = 1, scale = 1) {
    included <- if (is.matrix(mu)) rowSums(!is.na(mu)) > 0L else TRUE
    eta <- if (all(included)) mu else mu[included, , drop = FALSE]
    pars <- .mvt_parameters(eta, D, min.df)
    n <- nrow(eta)
    draw <- matrix(NA_real_, nrow(mu), D, dimnames = list(rownames(mu), component.names))
    if (!n) return(draw)
    noise <- latent <- matrix(stats::rnorm(n * D), nrow = n, ncol = D)
    at <- 0L
    for (i in seq.int(2L, D)) {
      j <- seq_len(i - 1L)
      row <- .logistic_normal_row_norm(pars$theta[, at + j, drop = FALSE])
      noise[, i] <- latent[, i] * exp(-row$log_norm) +
        rowSums(latent[, j, drop = FALSE] * row$normalized)
      at <- at + i - 1L
    }
    # A common chi-square draw within each row gives the joint Student-t.
    finite <- is.finite(pars$df)
    df <- pars$df[finite]
    radial <- numeric(n)
    radial[finite] <- (log(df) - log(stats::rchisq(length(df), df))) / 2
    draw[included, ] <- pars$location + noise * exp(pars$log_scale + radial)
    draw
  }
}

.mvt_probability_input <- function(x, location) {
  n <- nrow(location)
  D <- ncol(location)
  if (!is.numeric(x) || (!is.null(dim(x)) && !identical(dim(x), dim(location))) ||
      !length(x) %in% c(1L, n, n * D)) {
    stop("supply a scalar, one value per row, or one value per response entry", call. = FALSE)
  }
  matrix(rep_len(x, n * D), nrow = n, ncol = D, dimnames = dimnames(location))
}

.mvt_component_residuals <- function(y, pars, wt, type) {
  type <- match.arg(type, c("deviance", "pearson", "response"))
  if (type == "deviance") {
    stop("mvt deviance residuals are undefined; use response, Pearson or quantile residuals", call. = FALSE)
  }
  r <- y - pars$location
  if (type == "response") {
    r[!pars$mean_exists, ] <- NA_real_
    return(r)
  }
  wt <- if (is.null(wt)) rep.int(1, nrow(r)) else rep_len(wt, nrow(r))
  r <- r * exp(log(wt) / 2 - pars$log_scale - pars$log_variance_factor / 2)
  r[!is.finite(pars$log_variance_factor), ] <- NA_real_
  r[wt == 0, ] <- 0
  r
}

.mvt_residuals <- function(y, eta, wt, D, min.df, type) {
  pars <- .mvt_parameters(eta, D, min.df)
  colnames(pars$location) <- colnames(y)
  .mvt_component_residuals(y, pars, wt, type)
}

.mvt_diagnostics <- function(rd, D, min.df) {
  force(rd); force(D); force(min.df)
  function(mu, wt, scale, y, eta) {
    if (is.null(eta)) eta <- mu
    pars <- .mvt_parameters(eta, D, min.df)
    if (!is.null(wt)) wt <- rep_len(wt, nrow(eta))
    colnames(pars$location) <- colnames(y)
    mean <- pars$location
    mean[!pars$mean_exists, ] <- NA_real_
    variance <- exp(2 * pars$log_scale + pars$log_variance_factor)
    variance[!pars$mean_exists, ] <- NA_real_
    dimnames(variance) <- dimnames(mean)
    probability <- function(q, log_p = FALSE, lower_tail = TRUE) {
      q <- .mvt_probability_input(q, pars$location)
      z <- (q - pars$location) * exp(-pars$log_scale)
      q[] <- stats::pt(z, pars$df, log.p = log_p, lower.tail = lower_tail)
      q
    }
    list(mean = mean, variance = variance,
         mean_available = all(pars$mean_exists),
         variance_available = all(is.finite(variance)),
         moment_reason = "Student-t means require df > 1 and finite variances require df > 2.",
         independent = FALSE, joint_available = TRUE, continuous = TRUE,
         dependence_reason = "Components share a common Student-t mixing variable within each row.",
         cdf = probability, cdf_left = probability,
         bounds = function(y) list(lower = y, upper = y),
         qf = function(p, log_p = FALSE, lower_tail = TRUE) {
           p <- .mvt_probability_input(p, pars$location)
           z <- p
           z[] <- stats::qt(p, pars$df, log.p = log_p, lower.tail = lower_tail)
           pars$location + z * exp(pars$log_scale)
         },
         rd = function() rd(eta, wt, scale),
         log_lik = function(y) {
           if (!is.matrix(y) || !is.numeric(y) || !identical(dim(y), dim(mean)) ||
               any(!is.finite(y))) {
             stop("mvt log likelihood requires a finite response matrix matching the predictors", call. = FALSE)
           }
           .mvt_derivatives(y, eta, wt, NULL, min.df, 0L)$l0
         },
         diagnostic_residuals = function(y, type)
           .mvt_component_residuals(y, pars, wt, type))
  }
}
