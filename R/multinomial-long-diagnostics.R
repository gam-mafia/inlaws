# The likelihood uses a single weight for each complete count vector.
.ml_diagnostic_weights <- function(wt, index) {
  if (is.null(wt)) wt <- 1
  if (length(wt) == 1L) return(rep(wt, nrow(index$row)))
  if (length(wt) != length(index$cell))
    stop("Expected one weight per long response row", call. = FALSE)
  wt[index$row[, 1L]]
}

.long_diagnostics <- function(index, dirmult) {
  factory <- if (dirmult)
    .inlaws_diagnostic_family(list(), "dirmult")$gratia_diagnostics else
    .multinomial_diagnostics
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
    if (NROW(eta) != n || NCOL(eta) != 1L + dirmult)
      stop("Expected one logit and any concentration predictor per long response row",
           call. = FALSE)
    pars <- if (dirmult) .dml_eta(eta, index) else .ml_logits(as.numeric(eta), index)
    w <- .ml_diagnostic_weights(wt, index)
    wide <- factory(pars, w, scale, counts(y), pars)

    # Simulate each group jointly before restoring the original row order.
    # Diagnostic residuals describe count margins. The Dirichlet-multinomial
    # uses quantile residuals by default, as in the wide family.
    list(mean = long(wide$mean), variance = long(wide$variance), continuous = FALSE,
      cdf = function(q, log_p = FALSE, lower_tail = TRUE)
        long(wide$cdf(query(q), log_p, lower_tail)),
      cdf_left = function(q, log_p = FALSE, lower_tail = TRUE)
        long(wide$cdf_left(query(q), log_p, lower_tail)),
      qf = NULL, rd = function() long(wide$rd()),
      independent = FALSE, joint_available = TRUE,
      dependence_reason = "Counts within a group share a fixed total.",
      diagnostic_residuals = function(y, type) {
        res <- wide$diagnostic_residuals(counts(y), type)
        if (dirmult && type == "pearson") res <- sqrt(w) * res
        long(res)
      })
  }
}

.long_residuals <- function(object, type = c("deviance", "pearson", "response")) {
  type <- match.arg(type)
  index <- object$family$index
  y <- .ml_matrix(as.numeric(object$y), index)
  wt <- .ml_diagnostic_weights(object$prior.weights, index)
  if (object$family$nlp == 2L) {
    eta <- .dml_eta(object$fitted.values, index)
    if (type == "deviance") {
      l0 <- .dirmult_deriv(y, eta, deriv = FALSE)$l0
      return(sqrt(pmax(0, -2 * .inlaws_weighted_log_lik(l0, wt))))
    }
    diagnostics <- object$family$gratia_diagnostics(
      object$fitted.values, object$prior.weights, 1, object$y, NULL)
    return(diagnostics$diagnostic_residuals(object$y, type))
  }
  eta <- .ml_logits(as.numeric(object$fitted.values), index)
  if (type == "deviance") return(sqrt(.multinomial_deviance(y, eta, wt)))
  residual <- .multinomial_margin_residuals(y, .multinomial_prob(eta),
                                            rowSums(y), wt, type)
  residual[index$cell]
}
