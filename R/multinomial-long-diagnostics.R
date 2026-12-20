# The likelihood uses a single weight for each complete count vector.
.ml_diagnostic_weights <- function(wt, index) {
  if (is.null(wt)) wt <- 1
  if (length(wt) == 1L) return(rep(wt, nrow(index$row)))
  if (length(wt) != length(index$cell))
    stop("Expected one weight per long response row", call. = FALSE)
  wt[index$row[, 1L]]
}

.multinomial_long_diagnostics <- function(index) {
  n <- length(index$cell)
  long <- function(x) x[index$cell]
  query <- function(q) .ml_matrix(rep_len(q, n), index)
  counts <- function(y) {
    if (length(y) != n)
      stop("Expected one count per long response row", call. = FALSE)
    .ml_matrix(as.numeric(y), index)
  }
  function(mu, wt, scale, y, eta) {
    if (is.null(eta)) eta <- mu
    if (length(eta) != n)
      stop("Expected one logit per long response row", call. = FALSE)
    logits <- .ml_logits(as.numeric(eta), index)
    wide <- .multinomial_diagnostics(logits, .ml_diagnostic_weights(wt, index),
                                      scale, counts(y), logits)

    # Simulate each group jointly before restoring the original row order.
    # For gratia, all residuals (including deviance) describe count margins.
    list(mean = long(wide$mean), variance = long(wide$variance), continuous = FALSE,
      cdf = function(q, log_p = FALSE, lower_tail = TRUE)
        long(wide$cdf(query(q), log_p, lower_tail)),
      cdf_left = function(q, log_p = FALSE, lower_tail = TRUE)
        long(wide$cdf_left(query(q), log_p, lower_tail)),
      qf = NULL, rd = function() long(wide$rd()),
      independent = FALSE, joint_available = TRUE,
      dependence_reason = "Counts within a group share a fixed total.",
      diagnostic_residuals = function(y, type)
        long(wide$diagnostic_residuals(counts(y), type)))
  }
}

.multinomial_long_residuals <- function(object, type = c("deviance", "pearson", "response")) {
  type <- match.arg(type)
  index <- object$family$index
  y <- .ml_matrix(as.numeric(object$y), index)
  eta <- .ml_logits(as.numeric(object$fitted.values), index)
  wt <- .ml_diagnostic_weights(object$prior.weights, index)
  if (type == "deviance") return(sqrt(.multinomial_deviance(y, eta, wt)))
  residual <- .multinomial_margin_residuals(y, .multinomial_prob(eta),
                                            rowSums(y), wt, type)
  residual[index$cell]
}
