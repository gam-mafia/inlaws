# Compose CDF differences on the probability-ratio scale. For a finite
# endpoint v, the kth derivative of its CDF is f(v) * h_k(v). Dividing by
# the interval probability before composing avoids underflow in rare grades.
.hurdle_cumulative_derivatives <- function(y, eta, wt, family, order = 4L) {
  n <- length(y)
  wt <- rep_len(if (is.null(wt)) 1 else wt, n)
  active <- which(wt > 0)
  pos <- active[y[active] > 0]
  gate <- eta[active, 2L]
  zero <- y[active] == 0L
  l0 <- numeric(n)
  l0[active] <- stats::plogis(ifelse(zero, gate, -gate), log.p = TRUE)
  eta_pos <- eta[pos, , drop = FALSE]
  grade <- y[pos]
  gaps <- .hurdle_cumulative_gaps(eta_pos, family)
  bounds <- .hurdle_cumulative_boundaries(eta_pos, family, gaps)
  lo <- bounds[cbind(seq_along(pos), grade)]
  hi <- bounds[cbind(seq_along(pos), grade + 1L)]
  lp <- .ocat_log_interval(lo, hi, family$dist)
  l0[pos] <- l0[pos] + lp
  out <- list(l0 = l0 * wt)
  if (!order || any(!is.finite(out$l0))) return(out)

  if (length(pos)) {
    conditional <- .hurdle_cumulative_severity(
      grade, lo, hi, lp, gaps, family, order)
  }
  p <- stats::plogis(gate)
  q <- stats::plogis(-gate)
  v <- p * q
  gate_derivs <- list(ifelse(zero, q, -p), -v, -v * (q - p), -v * (1 - 6 * v))
  for (k in seq_len(order)) {
    packed <- matrix(0, n, choose(family$nlp + k - 1L, k))
    packed[active, family$packing$gate[k]] <- wt[active] * gate_derivs[[k]]
    if (length(pos)) {
      columns <- which(family$jets$degree == k)
      packed[pos, family$packing$severity[[k]]] <- wt[pos] *
        sweep(conditional[, columns, drop = FALSE], 2L,
              family$jets$factorial[columns], `*`)
    }
    out[[paste0("l", k)]] <- packed
  }
  out
}

.hurdle_cumulative_packing <- function(jets, tri) {
  index <- list(NULL, tri$i2, tri$i3, tri$i4)
  severity <- lapply(seq_len(4L), function(k) {
    powers <- jets$powers[jets$degree == k, , drop = FALSE]
    tuples <- t(apply(powers, 1L, function(z) rep(seq_along(z), z)))
    dim(tuples) <- c(nrow(powers), k)
    tuples[tuples > 1L] <- tuples[tuples > 1L] + 1L
    if (k == 1L) as.integer(tuples) else index[[k]][tuples]
  })
  list(severity = severity, gate = c(2L, tri$i2[2L, 2L], tri$i3[2L, 2L, 2L],
                                    tri$i4[2L, 2L, 2L, 2L]))
}

.hurdle_cumulative_severity <- function(y, lo, hi, lp, gaps, family, order) {
  jets <- family$jets
  n <- length(y)
  m <- sum(jets$degree <= order)
  # The two endpoints have identical location derivatives. An estimated
  # log gap contributes exp(log gap) whenever it is below the endpoint.
  endpoint <- function(value, k) {
    z <- matrix(0, n, m)
    z[is.finite(value), 2L] <- -1
    for (j in seq_len(ncol(jets$powers) - 1L)) {
      take <- which(is.finite(value) & k >= j + 1L)
      cols <- which(jets$degree > 0L & jets$degree <= order &
                      jets$powers[, j + 1L] == jets$degree)
      z[take, cols] <- outer(gaps[take, j], 1 / jets$factorial[cols])
    }
    z
  }
  lower <- endpoint(lo, y - 1L)
  upper <- endpoint(hi, y)
  regular <- rep(TRUE, n)
  extreme <- matrix(0, n, m)
  link <- family$cumulative.link
  if (link %in% c("cloglog", "loglog")) {
    # In the extreme-value tails the interval can be represented by just
    # its dominant endpoint, as in cumulative_link(). Differentiating
    # that log tail directly avoids cancellation of large density ratios.
    reflects <- link == "loglog"
    z <- if (reflects) -hi else lo
    other <- if (reflects) -lo else hi
    take <- which(is.finite(z) & exp(z) - exp(other) < -50 &
                    (z >= 0 | is.infinite(other)))
    if (length(take)) {
      regular[take] <- FALSE
      arg <- if (reflects) -upper else lower
      extreme[take, ] <- .dirichlet_compose(arg[take, , drop = FALSE],
        rep(list(-exp(z[take])), order + 1L), jets, order)
    }
  }
  if (!any(regular)) return(extreme)
  tail_derivatives <- function(x) {
    d <- family$dist$d(x)
    ratio <- exp(d$logd - lp[regular])
    h <- d$h[, seq_len(order), drop = FALSE] * ratio
    h[!is.finite(x) | ratio == 0, ] <- 0
    c(list(0), lapply(seq_len(order), function(j) h[, j]))
  }
  up <- .dirichlet_compose(upper[regular, , drop = FALSE],
                           tail_derivatives(hi[regular]), jets, order)
  low <- .dirichlet_compose(lower[regular, , drop = FALSE],
                            tail_derivatives(lo[regular]), jets, order)
  # The Taylor series for the interval probability divided by its value
  # has constant term 1. The log derivatives therefore reduce to those
  # of log at 1, with the constant term set by the stable log likelihood.
  extreme[regular, ] <- .dirichlet_compose(up - low,
    c(list(lp[regular]), as.list((-1)^(seq_len(order) - 1L) *
                                 factorial(seq_len(order) - 1L))),
    jets, order)
  extreme
}
