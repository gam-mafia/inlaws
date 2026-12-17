source("helpers-compositions.R", local = TRUE)

source("helpers-logistic-normal.R", local = TRUE)

derivatives <- getFromNamespace(".logistic_normal_derivatives", "inlaws")

# The fully normalized weighted likelihood uses the density on the simplex.
y <- rbind(c(0.26, 0.33, 0.41), c(0.15, 0.64, 0.21), c(0.08, 0.2, 0.72))
z <- alr(y, 2L)
jacobian <- -rowSums(log(y))
eta <- rbind(
  c(0.2, -0.3, log(0.4), log(0.75), 0.9),
  c(-0.1, 0.7, log(0.55), log(0.9), -0.4),
  c(0.5, -0.2, log(0.7), log(0.3), 0.25)
)
weights <- c(0.7, 2, 0)
reference <- vapply(
  seq_len(nrow(y)),
  function(i) {
    sds <- exp(eta[i, 3:4])
    rho <- eta[i, 5L] / sqrt(1 + eta[i, 5L]^2)
    covariance <- outer(sds, sds) * matrix(c(1, rho, rho, 1), 2L)
    residual <- z[i, ] - eta[i, 1:2]
    weights[i] *
      (jacobian[i] -
        log(2 * pi) -
        as.numeric(determinant(covariance, logarithm = TRUE)$modulus) / 2 -
        drop(crossprod(residual, solve(covariance, residual))) / 2)
  },
  numeric(1L)
)
tri <- mgcv::trind.generator(5L)
value <- derivatives(z, jacobian, eta, weights, tri, 0L)
expect_close(as.numeric(value$l0), reference)
expect_close(as.numeric(value$l), sum(reference))

# The penalty derivatives must include mixed partials for entries in the same
# Cholesky row and vanish across distinct rows.
lkj_derivatives <- getFromNamespace(".logistic_normal_lkj", "inlaws")
theta <- c(0.35, 0.8, -0.55)
lkj <- 2.75
raw <- rbind(c(1, 0, 0), c(theta[1L], 1, 0), c(theta[2:3], 1))
correlation <- tcrossprod(raw / sqrt(rowSums(raw^2)))
log_det <- as.numeric(determinant(correlation, logarithm = TRUE)$modulus)
lkj_at <- function(theta, order) lkj_derivatives(theta, 3L, lkj, order)
penalty <- lkj_at(theta, 3L)
expect_close(penalty$l, (lkj - 1) * log_det)
for (j in seq_along(theta)) {
  step <- numeric(length(theta))
  step[j] <- 1e-5
  a <- lkj_at(theta + step, 2L)
  b <- lkj_at(theta - step, 2L)
  expect_close(
    penalty$gradient[j],
    (a$l - b$l) / (2 * step[j]),
    info = paste("predictor", j)
  )
  expect_close(
    penalty$hessian[, j],
    (a$gradient - b$gradient) / (2 * step[j]),
    info = paste("predictor", j)
  )
  expect_close(
    penalty$third[,, j],
    (a$hessian - b$hessian) / (2 * step[j]),
    info = paste("predictor", j)
  )
}

# Check all packed partials through third order, including interactions with
# both the correlation and scale predictors. Use unequal weights across rows.
set.seed(295)
for (m in 1:3) {
  q <- 2L * m + choose(m, 2L)
  tri <- mgcv::trind.generator(q)
  z <- matrix(rnorm(2L * m, sd = 0.8), 2L)
  eta <- matrix(rnorm(2L * q, sd = 0.35), 2L)
  jacobian <- -rowSums(log(inverse_alr(z)))
  evaluate <- function(eta, order) {
    derivatives(z, jacobian, eta, c(0.8, 1.5), tri, order)
  }
  d <- evaluate(eta, 3L)
  h <- 1e-5
  for (j in seq_len(q)) {
    plus <- minus <- eta
    plus[, j] <- plus[, j] + h
    minus[, j] <- minus[, j] - h
    a <- evaluate(plus, 2L)
    b <- evaluate(minus, 2L)
    expect_close(
      d$l1[, j],
      as.numeric(a$l0 - b$l0) / (2 * h),
      info = paste("predictor", j)
    )
    expect_close(
      d$l2[, tri$i2[j, ], drop = FALSE],
      (a$l1 - b$l1) / (2 * h),
      info = paste("predictor", j)
    )
    for (k in seq_len(q)) {
      expect_close(
        d$l3[, tri$i3[j, k, ], drop = FALSE],
        (a$l2[, tri$i2[k, ], drop = FALSE] -
          b$l2[, tri$i2[k, ], drop = FALSE]) /
          (2 * h),
        info = paste("predictors", j, k)
      )
    }
  }
}

# Check the formula helper expands the same location model for each
# log ratio and the requested model for each scale.
family <- logistic_normal(3L, refcat = "b")
simple_form <- logistic_normal_formula(y ~ x, family)
varying_form <- logistic_normal_formula(y ~ x, family, scale = ~x)
expect_identical(
  vapply(simple_form, deparse1, character(1L)),
  c("y ~ x", "~x", "~1", "~1", "~1")
)
expect_identical(
  vapply(varying_form, deparse1, character(1L)),
  c("y ~ x", "~x", "~x", "~x", "~1")
)

# REML with BFGS estimates the two smoothing parameters and
# recovers the centre and the correlation of the non-reference parts.
fit <- gam(
  form,
  data = dat,
  family = family,
  method = "REML",
  optimizer = c("outer", "bfgs")
)
lp <- predict(fit, type = "link")
center <- predict(fit, type = "response", se.fit = TRUE)
expect_identical(fit$method, "REML")
expect_identical(dim(lp), c(n, 5L))
expect_true(sqrt(mean((lp[, 1:2] - mu)^2)) < 0.2)
expect_true(all(center$se.fit > 0))
expect_true(is.finite(as.numeric(logLik(fit))))
expect_close(unname(center$fit), inverse_alr(lp[, 1:2], 2L))
expect_close(
  unname(predict(fit, newdata = dat[1:5, ], type = "response")),
  unname(center$fit[1:5, , drop = FALSE])
)
rho <- lp[1L, 5L] / sqrt(1 + lp[1L, 5L]^2)
expect_close(fit$family$data$correlation, matrix(c(1, rho, rho, 1), 2L))
expect_identical(colnames(fit$family$data$correlation), c("a", "c"))
expect_length(residuals(fit, type = "pearson"), n)

diagnostics <- fit$family$gratia_diagnostics(lp, NULL, 1, fit$y, lp)
expect_true(diagnostics$mean_available)
expect_true(diagnostics$variance_available)
expect_true(!diagnostics$independent)
expect_identical(dim(diagnostics$rd()), c(n, 3L))
expect_close(
  diagnostics$diagnostic_residuals(fit$y, "response"),
  fit$y - diagnostics$mean
)

draw <- fit$family$rd(lp, NULL, 1)
expect_identical(dim(draw), c(n, 3L))
expect_true(all(draw > 0))
expect_close(rowSums(draw), rep(1, n), 1e-13)

# A nonfirst reference is used consistently by both fitted and simulated values.
set.seed(842)
sim_eta <- matrix(
  rep(c(0.4, -0.7, log(0.5), log(0.8), 0.6), each = 5000L),
  5000L
)
log_ratios <- alr(fit$family$rd(sim_eta, NULL, 1), 2L)
expect_close(colMeans(log_ratios), c(.4, -.7), .03)
expect_close(
  cov(log_ratios),
  matrix(c(.25, .4 * .6 / sqrt(1 + .6^2), .4 * .6 / sqrt(1 + .6^2), .64), 2L),
  .03
)

# The two-part reduction agrees with a Gaussian likelihood on the sole log
# ratio, and prior weights act as likelihood multipliers.
small <- dat
small$y <- dat$y[, c(1, 3)] / rowSums(dat$y[, c(1, 3)])
small$z <- drop(alr(small$y))
simple <- gam(
  list(y ~ x, ~1),
  data = small,
  family = logistic_normal(),
  method = "REML"
)
gaussian <- lm(z ~ x, data = small)
expect_close(unname(coef(simple)[1:2]), unname(coef(gaussian)), 2e-5)
sigma_ml <- sqrt(mean(residuals(gaussian)^2))
expect_close(unname(exp(coef(simple)[3L])), sigma_ml, 2e-5)
expect_close(
  as.numeric(logLik(simple)),
  sum(dnorm(small$z, fitted(gaussian), sigma_ml, log = TRUE)) -
    sum(log(small$y)),
  2e-5
)

# Integer case weights should reproduce both the likelihood and
# coefficients after duplicating rows, with every offset preserved.
dat$w <- rep(c(0, 1, 2), length.out = n)
linear <- list(y ~ x + offset(o1), ~ x + offset(o2), ~ offset(os), ~1, ~1)
weighted <- gam(
  linear,
  data = dat,
  weights = w,
  family = logistic_normal(3L, 2L),
  method = "REML"
)
replicated <- gam(
  linear,
  data = dat[rep(seq_len(n), dat$w), ],
  family = logistic_normal(3L, "b"),
  method = "REML"
)
expect_close(unname(coef(weighted)), unname(coef(replicated)), 2e-5)
expect_close(as.numeric(logLik(weighted)), as.numeric(logLik(replicated)), 2e-6)

# A stronger LKJ penalty shrinks the residual correlation. The reported
# likelihood and AIC continue to use the normalized data likelihood.
regularized <- gam(
  form,
  data = dat,
  family = logistic_normal(3L, 2L, lkj = 30),
  method = "REML",
  optimizer = c("outer", "bfgs")
)
expect_identical(regularized$method, "REML")
expect_true(
  abs(regularized$family$data$correlation[2L, 1L]) <
    abs(fit$family$data$correlation[2L, 1L])
)
regularized_eta <- predict(regularized, type = "link")
regularized_data_loglik <- derivatives(
  alr(dat$y, 2L),
  -rowSums(log(dat$y)),
  regularized_eta,
  rep(1, n),
  NULL,
  0L
)$l
reported <- logLik(regularized)
expect_close(as.numeric(reported), regularized_data_loglik)
expect_close(
  as.numeric(AIC(regularized)),
  -2 * regularized_data_loglik + 2 * attr(reported, "df")
)

# Check the derivatives at the REML solution. Full NCV and QNCV
# smoothing parameter selection with each penalty runs weekly.
X <- predict(fit, type = "lpmatrix")
beta <- coef(fit)
db <- matrix(seq(-0.15, 0.15, length.out = length(beta)), ncol = 1L)
offset <- list(dat$o1, dat$o2, dat$os, numeric(n), numeric(n))
weights <- seq(0.7, 1.3, length.out = n)
score <- function(step, want_gradient, family) {
  b <- beta + step * db[, 1L]
  ll <- family$ll(
    fit$y,
    X,
    b,
    weights,
    family,
    offset = offset,
    deriv = if (want_gradient) 3L else 1L,
    d1b = db,
    ncv = TRUE
  )
  ll$gamma <- 1.3
  H <- -ll$lbb + diag(10, length(b))
  family$ncv(
    X,
    fit$y,
    weights,
    nei,
    b,
    family,
    ll,
    R = chol(H),
    offset = offset,
    dH = ll$d1H,
    db = db,
    deriv = want_gradient
  )
}

# Assemble observation-level beta derivatives independently of the callback.
z <- alr(dat$y, 2L)
jacobian <- -rowSums(log(dat$y))
tri <- mgcv::trind.generator(5L)
d <- derivatives(z, jacobian, lp, weights, tri, 2L)
indices <- attr(X, "lpi")
design <- lapply(seq_len(n), function(i) {
  rows <- matrix(0, 5L, ncol(X))
  for (j in seq_len(nrow(rows))) {
    rows[j, indices[[j]]] <- X[i, indices[[j]]]
  }
  rows
})
hessians <- Map(
  function(A, i) {
    curvature <- matrix(d$l2[i, as.vector(tri$i2)], 5L)
    crossprod(A, curvature %*% A)
  },
  design,
  seq_len(n)
)
scores <- Map(function(A, i) crossprod(A, d$l1[i, ]), design, seq_len(n))
loglik_hessian <- Reduce(`+`, hessians)
full_score <- -sum(d$l0[nei$d])

# For D = 3, log(det(R)) = -log(1 + theta^2). The penalty is applied
# once to the full coefficient likelihood, with curvature retained when
# observations are deleted. Neither held-out score includes the penalty.
theta <- lp[1L, 5L]
theta_design <- design[[1L]][5L, ]
for (lkj in c(1, 30)) {
  prior <- paste("LKJ shape", lkj)
  family <- if (lkj == 1) fit$family else regularized$family
  strength <- lkj - 1
  penalty <- -strength * log1p(theta^2)
  penalty_gradient <- -2 * strength * theta / (1 + theta^2) * theta_design
  penalty_hessian <- -2 *
    strength *
    (1 - theta^2) /
    (1 + theta^2)^2 *
    tcrossprod(theta_design)
  ll <- family$ll(
    fit$y,
    X,
    beta,
    weights,
    family,
    offset = offset,
    deriv = 1L,
    ncv = TRUE
  )
  expect_close(ll$l, d$l + penalty, info = prior)
  expect_close(ll$l0, d$l0, info = prior)
  expect_close(ll$l1, d$l1, info = prior)
  expect_close(ll$l2, d$l2, info = prior)
  expect_close(
    as.numeric(ll$lb),
    as.numeric(Reduce(`+`, scores)) + penalty_gradient,
    info = prior
  )
  expect_close(ll$lbb, loglik_hessian + penalty_hessian, info = prior)
  supplied <- family$ll(
    fit$y,
    X,
    beta,
    weights,
    family,
    eta = lp,
    deriv = 1L,
    ncv = TRUE
  )
  expect_close(supplied$l, d$l, info = prior)
  expect_close(supplied$l0, d$l0, info = prior)
  expect_close(supplied$l1, d$l1, info = prior)
  expect_close(supplied$l2, d$l2, info = prior)

  H <- diag(10, ncol(X)) - loglik_hessian - penalty_hessian
  V <- chol2inv(chol(H))
  trace_derivative <- family$ll(
    fit$y,
    X,
    beta,
    weights,
    family,
    offset = offset,
    deriv = 2L,
    d1b = db,
    fh = V
  )$d1H
  curvature_at <- function(step) {
    family$ll(
      fit$y,
      X,
      beta + step * db[, 1L],
      weights,
      family,
      offset = offset,
      deriv = 1L
    )$lbb
  }
  numeric_trace <- sum(V * (curvature_at(1e-4) - curvature_at(-1e-4))) / 2e-4
  expect_close(as.numeric(trace_derivative), numeric_trace, info = prior)

  expected_eta <- matrix(0, length(nei$d), ncol(lp))
  for (i in seq_along(nei$ma)) {
    omitted <- nei$a[(c(0L, nei$ma)[i] + 1L):nei$ma[i]]
    pos <- (c(0L, nei$md)[i] + 1L):nei$md[i]
    step <- solve(
      H + Reduce(`+`, hessians[omitted]),
      Reduce(`+`, scores[omitted])
    )
    for (j in pos) {
      row <- nei$d[j]
      expected_eta[j, ] <- lp[row, ] - drop(design[[row]] %*% step)
    }
  }
  delta <- expected_eta - lp[nei$d, , drop = FALSE]
  quadratic_change <- vapply(
    seq_along(nei$d),
    function(i) {
      row <- nei$d[i]
      curvature <- matrix(d$l2[row, as.vector(tri$i2)], 5L)
      sum(delta[i, ] * d$l1[row, ]) +
        drop(crossprod(delta[i, ], curvature %*% delta[i, ])) / 2
    },
    numeric(1L)
  )
  held_score <- -derivatives(
    z[nei$d, , drop = FALSE],
    jacobian[nei$d],
    expected_eta,
    weights[nei$d],
    tri,
    0L
  )$l

  for (method in c("NCV", "QNCV")) {
    family$qapprox <- method == "QNCV"
    value <- score(0, TRUE, family)
    difference <- (score(1e-4, FALSE, family)$NCV -
      score(-1e-4, FALSE, family)$NCV) /
      2e-4
    expect_close(
      as.numeric(value$NCV1),
      as.numeric(difference),
      1e-5,
      info = method
    )
    expect_close(attr(value$NCV, "eta.cv"), expected_eta, 1e-5, info = method)
    expected_score <- if (family$qapprox) {
      full_score - 1.3 * sum(quadratic_change)
    } else {
      (1 - 1.3) * full_score + 1.3 * held_score
    }
    expect_close(as.numeric(value$NCV), expected_score, 1e-5, info = method)
    expect_identical(dim(value$Vg), c(1L, 1L), info = method)
  }
}

# Validate reference categories, positive compositions and the
# requirement that the correlation predictor be constant.
for (bad in list(0, 1, 2.5, NA_real_, Inf, c(2, 3), "3")) {
  expect_error(
    logistic_normal(bad),
    "integer|component|part",
    info = paste("invalid", paste(bad, collapse = ", "))
  )
}
for (bad in list(-1, 0.8, NA_real_, Inf, numeric(), c(1, 2), "2")) {
  expect_error(
    logistic_normal(lkj = bad),
    "lkj",
    info = paste("invalid", paste(bad, collapse = ", "))
  )
}
expect_error(logistic_normal(3L, 4L), "refcat|reference")
expect_error(
  gam(linear, data = dat, family = logistic_normal(3L, "missing")),
  "refcat|reference"
)
expect_error(
  gam(form[-5L], data = dat, family = logistic_normal(3L)),
  "formula|predictor"
)
bad <- dat
bad$y[1L, ] <- c(0, 0.3, 0.7)
expect_error(
  gam(linear, data = bad, family = logistic_normal(3L)),
  "positive|between|zero"
)
bad$y <- 0.9 * dat$y
expect_error(
  gam(linear, data = bad, family = logistic_normal(3L)),
  "sum to one|sum to 1"
)
bad$y <- dat$y[, 1:2]
expect_error(
  gam(linear, data = bad, family = logistic_normal(3L)),
  "columns|components|parts"
)
bad <- linear
bad[[5L]] <- ~x
expect_error(
  gam(bad, data = dat, family = logistic_normal(3L, 2L)),
  "intercept|correlation"
)
