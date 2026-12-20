.multinomial_margin_residuals <- function(y, pr, total, wt, type) {
  complement <- -expm1(pr$logp)
  failures <- total - y
  centered <- y * complement - failures * pr$p
  if (type == "response") return(centered)

  if (type == "pearson") {
    residual <- centered / sqrt(total * pr$p * complement)
    residual[centered == 0] <- 0
  } else {
    # Evaluate a binomial margin using failure counts when failures are rarer.
    observed <- ifelse(pr$p > 0.5, failures, y)
    rare <- pmin(pr$p, complement)
    fitted <- stats::dbinom(observed, total, rare, log = TRUE)
    saturated <- stats::dbinom(observed, total, observed / pmax(1, total), log = TRUE)
    residual <- sign(centered) * sqrt(pmax(0, 2 * (saturated - fitted)))
  }
  wt <- if (is.null(wt)) rep(1, nrow(y)) else rep_len(wt, nrow(y))
  residual <- sqrt(wt) * residual
  residual[wt == 0, ] <- 0
  residual
}

.inlaws_multinomial_draw <- function(p, total) {
  nx <- nrow(p)
  nc <- ncol(p)
  # Sequential conditional binomials sample a joint multinomial vector.
  # rbinom() also supports totals above .Machine$integer.max.
  draw <- p
  remaining <- total
  for (j in seq_len(nc - 1L)) {
    current <- p[, j]
    later <- rowSums(p[, seq.int(j + 1L, nc), drop = FALSE])
    probability <- numeric(nx)
    available <- current + later > 0
    probability[available] <- pmin(current, later)[available] /
      (current + later)[available]
    count <- stats::rbinom(nx, remaining, probability)
    draw[, j] <- ifelse(current > later, remaining - count, count)
    remaining <- remaining - draw[, j]
  }
  draw[, nc] <- remaining
  draw
}

.multinomial_margin_cdf <- function(p, complement, size) {
  reflected <- p > 0.5
  rare <- pmin(p, complement)
  function(q, log_p = FALSE, lower_tail = TRUE) {
    q <- rep_len(floor(q), length(p))
    value <- p
    direct <- !reflected
    value[direct] <- stats::pbinom(q[direct], size[direct], rare[direct],
      log.p = log_p, lower.tail = lower_tail)
    # Reflect the binomial to avoid rounding a probability near one to one.
    value[reflected] <- stats::pbinom(size[reflected] - q[reflected] - 1,
      size[reflected], rare[reflected], log.p = log_p, lower.tail = !lower_tail)
    value
  }
}

.multinomial_diagnostics <- function(mu, wt, scale, y, eta) {
  pr <- .multinomial_prob(as.matrix(if (is.null(eta)) mu else eta))
  if (!is.matrix(y) || !identical(dim(y), dim(pr$p)))
    stop("Multinomial diagnostics require the response count matrix", call. = FALSE)
  total <- rowSums(y)
  p <- pr$p
  dimnames(p) <- dimnames(y)
  complement <- -expm1(pr$logp)
  cdf <- .multinomial_margin_cdf(p, complement, rep(total, ncol(p)))
  rd <- function() .inlaws_multinomial_draw(p, total)
  list(mean = total * p, variance = total * p * complement, continuous = FALSE,
    cdf = cdf, cdf_left = function(q, log_p = FALSE, lower_tail = TRUE)
      cdf(ceiling(q) - 1, log_p, lower_tail),
    qf = NULL, rd = rd, independent = FALSE, joint_available = TRUE,
    dependence_reason = "Response columns share a fixed row sum.",
    diagnostic_residuals = function(y, type) {
      type <- match.arg(type, c("deviance", "pearson", "response"))
      .multinomial_margin_residuals(y, pr, total, wt, type)
    })
}
