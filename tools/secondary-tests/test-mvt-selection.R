source(
  system.file("tinytest", "helpers-mvt.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

# Compare full smoothing selection with both deletion criteria. The
# REML fit sets the reference smoothing parameters for the independent
# gradient and deletion calculations below.
fit <- fit_mvt("REML")
for (method in c("NCV", "QNCV")) {
  fit_mvt(method)
}

derivatives <- getFromNamespace(".mvt_derivatives", "inlaws")
fit_gam <- getFromNamespace("gam.fit5", "mgcv")

# Grouped deletions have unequal, reordered, and repeated held-out rows.
# Check smoothing derivatives at fixed log smoothing parameters as well as
# both NCV criteria against explicitly assembled deletion solves.
nei <- list(
  a = c(4, 5, 6, 11, 12, 13, 4, 5, 6, 19, 20, 21),
  ma = c(3, 6, 9, 12),
  d = c(5, 6, 13, 12, 6, 20),
  md = c(2, 4, 5, 6),
  jackknife = FALSE
)
G <- gam(form, data = dat, weights = w, family = fam, fit = FALSE)
Sl <- getFromNamespace("Sl.setup", "mgcv")(G)
X <- getFromNamespace("Sl.initial.repara", "mgcv")(Sl, G$X, both.sides = FALSE)
gamma <- 1.2
control <- gam.control(epsilon = 1e-11)
start <- NULL
fit_at <- function(log_sp, method, deriv = 1L) {
  family <- fam
  family$qapprox <- method == "QNCV"
  score <- if (method == "REML") "REML" else "NCV"
  fit_gam(
    X,
    G$y,
    log_sp,
    Sl,
    weights = G$w,
    offset = G$offset,
    deriv = deriv,
    family = family,
    scoreType = score,
    control = control,
    start = start,
    gamma = gamma,
    nei = nei
  )
}

direction <- c(0.6, -0.8)
log_sp <- log(fit$sp) + 0.35 * direction
step <- 1e-3
base <- fit_at(log_sp, "REML")
start <- base$coefficients
for (method in c("REML", "NCV", "QNCV")) {
  value <- fit_at(log_sp, method)
  score <- if (method == "REML") "REML" else "NCV"
  a <- fit_at(log_sp + step * direction, method)[[score]]
  b <- fit_at(log_sp - step * direction, method)[[score]]
  expect_close(
    sum(direction * value[[paste0(score, "1")]]),
    as.numeric(a - b) / (2 * step),
    1e-5,
    info = method
  )
  if (method == "REML") {
    next
  }

  lp <- value$linear.predictors
  d <- derivatives(G$y, lp, G$w, fam$tri, 3, 2L)
  design <- lapply(seq_len(n), function(i) {
    Z <- matrix(0, fam$nlp, ncol(X))
    jj <- attr(X, "lpi")
    for (j in seq_along(jj)) {
      Z[j, jj[[j]]] <- X[i, jj[[j]]]
    }
    Z
  })
  hessian <- lapply(seq_len(n), function(i) {
    matrix(d$l2[i, fam$tri$i2], fam$nlp)
  })
  beta_score <- Map(
    function(Z, i) drop(crossprod(Z, d$l1[i, ])),
    design,
    seq_len(n)
  )
  beta_hessian <- Map(function(Z, h) crossprod(Z, h %*% Z), design, hessian)
  H <- base$St - Reduce(`+`, beta_hessian)
  held_eta <- lp[nei$d, , drop = FALSE]
  for (i in seq_along(nei$ma)) {
    omitted <- nei$a[(c(0L, nei$ma)[i] + 1L):nei$ma[i]]
    held <- (c(0L, nei$md)[i] + 1L):nei$md[i]
    delta <- solve(
      H + Reduce(`+`, beta_hessian[omitted]),
      Reduce(`+`, beta_score[omitted])
    )
    for (j in held) {
      held_eta[j, ] <- held_eta[j, ] - drop(design[[nei$d[j]]] %*% delta)
    }
  }
  expect_close(attr(value$NCV, "eta.cv"), held_eta, 1e-7, info = method)
  full <- log_density(G$y[nei$d, , drop = FALSE], lp[nei$d, , drop = FALSE])
  if (method == "NCV") {
    held <- log_density(G$y[nei$d, , drop = FALSE], held_eta)
    expected <- -sum(G$w[nei$d] * (gamma * held + (1 - gamma) * full))
  } else {
    changes <- held_eta - lp[nei$d, , drop = FALSE]
    correction <- vapply(
      seq_along(nei$d),
      function(i) {
        row <- nei$d[i]
        v <- changes[i, ]
        sum(v * (d$l1[row, ] + drop(hessian[[row]] %*% v) / 2))
      },
      numeric(1L)
    )
    expected <- -sum(G$w[nei$d] * full + gamma * correction)
  }
  expect_close(as.numeric(value$NCV), expected, 1e-7, info = method)
}

# Estimate the degrees-of-freedom contrast as a coefficient, independently
# of the simultaneous log-scale contrast.
set.seed(189)
n_tail <- 650L
tail_data <- data.frame(
  x = runif(n_tail, -1, 1),
  z = rep(0:1, length.out = n_tail)
)
tail_df <- 3.1 + 5.9 * tail_data$z
tail_noise <- matrix(rnorm(2L * n_tail), n_tail) %*%
  chol(matrix(c(1, 0.4, 0.4, 1), 2L))
tail_location <- with(tail_data, cbind(x, -0.5 * x))
tail_scale <- with(tail_data, cbind(exp(0.3 * x), rep(0.8, n_tail)))
tail_data$y <- tail_location +
  tail_scale * tail_noise / sqrt(rchisq(n_tail, tail_df) / tail_df)
tail_fit <- gam(
  list(y ~ x, ~x, ~x, ~1, ~z, ~1),
  data = tail_data,
  family = mvt(min.df = 2),
  method = "REML"
)
tail_lp <- predict(tail_fit, type = "link")
estimated_df <- 2 + exp(tail_lp[1:2, 5L])
expect_true(all(is.finite(estimated_df)))
expect_true(diff(estimated_df) > 1)
expect_close(
  as.numeric(logLik(tail_fit)),
  sum(log_density(tail_data$y, tail_lp, 2)),
  1e-10
)
