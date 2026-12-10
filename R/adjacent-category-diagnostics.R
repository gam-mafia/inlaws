.acat_response_functions <- function(design) {
  force(design)
  R <- nrow(design)
  log_probabilities <- function(mu) {
    if (is.null(dim(mu)) && R == 2L) mu <- as.matrix(mu)
    if (!is.matrix(mu) || !is.numeric(mu) || is.complex(mu) || ncol(mu) != R - 1L)
      stop("adjacent_category requires R - 1 columns of link predictors", call. = FALSE)
    .acat_log_prob(mu, design)
  }

  probabilities <- function(mu) exp(log_probabilities(mu))
  predict <- function(family, se = FALSE, eta = NULL, y = NULL, X = NULL,
                      beta = NULL, off = NULL, Vb = NULL) {
    if (is.null(eta)) eta <- .acat_eta(X, beta, off) else se <- FALSE
    prob <- probabilities(eta)
    if (!se) return(list(fit = prob))
    jj <- .acat_lpi(X)
    ans <- prob * 0
    for (k in seq_len(R)) {
      gradient <- matrix(0, nrow(X), ncol(X))
      for (j in seq_along(jj)) {
        # Subtract category scores before averaging to preserve small gradients
        # when a category has a probability close to one.
        dp <- prob[, k] * drop(prob %*% (design[k, j] - design[, j]))
        ix <- jj[[j]]
        gradient[, ix] <- gradient[, ix, drop = FALSE] + X[, ix, drop = FALSE] * dp
      }
      ans[, k] <- sqrt(pmax(0, rowSums((gradient %*% Vb) * gradient)))
    }
    list(fit = prob, se.fit = ans)
  }

  cdf <- function(q, mu, wt = 1, scale = 1, lower.tail = TRUE, log.p = FALSE,
                  logp = log.p) {
    .acat_cdf(q, .acat_log_cumulative(log_probabilities(mu)), logp, lower.tail)
  }
  qf <- function(p, mu, wt = 1, scale = 1, lower.tail = TRUE, log.p = FALSE) {
    .acat_qf(p, .acat_log_cumulative(log_probabilities(mu)), log.p, lower.tail)
  }
  rd <- function(mu, wt = 1, scale = 1) {
    # gratia's simulation method can supply response predictions directly.
    if (is.matrix(mu) && ncol(mu) == R) {
      valid <- stats::complete.cases(mu)
      if (!is.numeric(mu) || is.complex(mu) || any(mu < 0, na.rm = TRUE) ||
          any(abs(rowSums(mu[valid, , drop = FALSE]) - 1) > sqrt(.Machine$double.eps)))
        stop("adjacent_category requires valid category probabilities", call. = FALSE)
      return(.acat_draw(mu))
    }
    .acat_draw(probabilities(mu))
  }

  residuals <- function(object, type = "deviance", ...) {
    type <- match.arg(type, c("deviance", "pearson", "scaled.pearson", "working", "response"))
    if (type == "working") return(object$residuals)
    log_prob <- log_probabilities(object$fitted.values)
    .acat_residuals(object$y, object$prior.weights, type, log_prob)
  }
  gratia_diagnostics <- function(mu, wt, scale, y, eta) {
    log_prob <- log_probabilities(if (is.null(eta)) mu else eta)
    tails <- .acat_log_cumulative(log_prob)
    moments <- .acat_moments(log_prob)
    cdf <- function(q, log_p = FALSE, lower_tail = TRUE) .acat_cdf(q, tails, log_p, lower_tail)
    list(mean = moments$mean, variance = moments$variance, continuous = FALSE,
         cdf = cdf,
         cdf_left = function(q, log_p = FALSE, lower_tail = TRUE)
           cdf(ceiling(q) - 1, log_p, lower_tail),
         qf = function(p, log_p = FALSE, lower_tail = TRUE) .acat_qf(p, tails, log_p, lower_tail),
         rd = function() .acat_draw(moments$prob),
         diagnostic_residuals = function(y, type) .acat_residuals(y, wt, type, log_prob, moments))
  }
  list(predict = predict, probabilities = probabilities, cdf = cdf, qf = qf, rd = rd,
       residuals = residuals, gratia_diagnostics = gratia_diagnostics)
}

.acat_log_cumulative <- function(log_prob) {
  R <- ncol(log_prob)
  lower <- upper <- matrix(-Inf, nrow(log_prob), R + 1L)
  for (j in seq_len(R)) {
    k <- R - j + 1L
    lower[, j + 1L] <- .gpoisson_logadd(lower[, j], log_prob[, j])
    upper[, k] <- .gpoisson_logadd(upper[, k + 1L], log_prob[, k])
  }
  # Sum the smaller tail directly and recover the other without rounding
  # probabilities close to one before taking their logarithms.
  lo <- which(lower < upper)
  hi <- which(upper <= lower)
  upper[lo] <- log(-expm1(lower[lo]))
  lower[hi] <- log(-expm1(upper[hi]))
  missing <- is.na(log_prob[, 1L])
  lower[missing, ] <- upper[missing, ] <- NA_real_
  list(lower = lower, upper = upper)
}

.acat_probability_rows <- function(x, n) {
  if (!is.numeric(x) || is.complex(x) || NCOL(x) != 1L)
    stop("supply a numeric vector of category values or probabilities", call. = FALSE)
  x <- as.numeric(x)
  nx <- length(x)
  if (nx && n && nx != 1L && n != 1L && nx != n)
    stop("supply a scalar, one value per predictor row, or one predictor row", call. = FALSE)
  len <- if (!nx || !n) 0L else max(nx, n)
  list(x = rep_len(x, len), row = rep_len(seq_len(n), len))
}

.acat_cdf <- function(q, tails, log_p, lower_tail) {
  tail <- if (lower_tail) tails$lower else tails$upper
  z <- .acat_probability_rows(q, nrow(tail))
  at <- pmin(ncol(tail) - 1L, pmax(0, floor(z$x))) + 1L
  lp <- tail[cbind(z$row, at)]
  if (log_p) lp else exp(lp)
}

.acat_qf <- function(p, tails, log_p, lower_tail) {
  tail <- if (lower_tail) tails$lower else tails$upper
  R <- ncol(tail) - 1L
  z <- .acat_probability_rows(p, nrow(tail))
  p <- z$x
  bad <- which(if (log_p) p > 0 else p < 0 | p > 1)
  if (length(bad)) warning("NaNs produced", call. = FALSE)
  p[bad] <- NaN
  cuts <- tail[z$row, seq.int(2L, R), drop = FALSE]
  if (!log_p) cuts <- exp(cuts)
  ans <- 1L + rowSums(if (lower_tail) cuts < p else cuts > p)
  endpoints <- if (log_p) c(-Inf, 0) else c(0, 1)
  if (!lower_tail) endpoints <- rev(endpoints)
  ans[which(!is.na(ans) & p == endpoints[1L])] <- 1L
  ans[which(!is.na(ans) & p == endpoints[2L])] <- R
  ans[is.na(p)] <- p[is.na(p)]
  ans
}

.acat_draw <- function(prob) {
  included <- which(stats::complete.cases(prob))
  u <- stats::runif(length(included))
  draw <- rep(NA_integer_, nrow(prob))
  cumulative <- numeric(length(u))
  grade <- rep.int(1L, length(u))
  for (j in seq_len(ncol(prob) - 1L)) {
    cumulative <- cumulative + prob[included, j]
    grade <- grade + (u > cumulative)
  }
  draw[included] <- grade
  draw
}

.acat_moments <- function(log_prob) {
  prob <- exp(log_prob)
  categories <- seq_len(ncol(prob))
  mode <- max.col(prob, ties.method = "first")
  centered <- matrix(rep(categories, each = nrow(prob)), nrow(prob), length(categories)) - mode
  shift <- rowSums(prob * centered)
  variance <- rowSums(prob * (centered - shift)^2)
  list(mean = mode + shift, variance = variance, mode = mode, shift = shift, prob = prob)
}

.acat_residuals <- function(y, wt, type, log_prob, moments = .acat_moments(log_prob)) {
  type <- match.arg(type, c("deviance", "pearson", "scaled.pearson", "response"))
  r <- y - moments$mode - moments$shift
  if (type == "response") return(r)
  wt <- if (is.null(wt)) rep.int(1, length(y)) else rep_len(wt, length(y))
  if (type == "deviance") {
    lp <- log_prob[cbind(seq_along(y), y)]
    # At E(Y) the positive sign preserves the squared deviance contribution.
    r <- ifelse(r < 0, -1, 1) * sqrt(-2 * (wt * lp))
  } else {
    at_mean <- which(r == 0 & moments$variance == 0)
    r <- sqrt(wt) * r / sqrt(moments$variance)
    r[at_mean] <- 0
  }
  r[which(wt == 0)] <- 0
  r
}
