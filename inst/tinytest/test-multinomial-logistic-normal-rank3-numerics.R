source("helpers.R", local = TRUE)
deriv <- getFromNamespace(".mln_deriv", "inlaws")
factor_deriv <- getFromNamespace(".mln_factor_deriv", "inlaws")

# For four categories the three log-ratio errors are jointly Gaussian.
# Integrate the full contrast covariance on a fixed grid, without using
# either the factor quadrature or the Poisson representation of the mass.
check_mass <- function() {
  axis <- seq(-8, 8, by = 0.4)
  z <- as.matrix(expand.grid(axis, axis, axis))
  mass <- dnorm(z[, 1L]) * dnorm(z[, 2L]) * dnorm(z[, 3L]) * 0.4^3
  y <- c(0, 4, 3, 7)
  mu <- c(-0.2, 0, 0.2, 0.5)
  sd <- c(0.13, 0.19, 0.22, 0.15)
  load <- rbind(c(0.18, 0.05, 0.08), c(-0.15, 0.23, -0.02),
                c(0.08, -0.12, 0.17), c(0, -0.02, -0.18))
  for (ref in c(1L, 3L)) {
    A <- diag(4L)[-ref, ]
    A[, ref] <- -1
    B <- A %*% load
    V <- tcrossprod(B) + A %*% diag(sd^2) %*% t(A)
    e <- z %*% chol(V)
    mean <- drop(A %*% mu)
    logits <- sweep(e, 2L, mean, "+")
    likelihood <- exp(lgamma(sum(y) + 1) - sum(lgamma(y + 1)) +
      drop(logits %*% y[-ref]) - sum(y) * log1p(rowSums(exp(logits))))
    value <- sum(mass * likelihood)
    post <- mass * likelihood / value

    # Impose a different triangular orientation on the loading rows.
    pivot <- c(3L, 1L, 2L)
    B <- t(chol(tcrossprod(B[pivot, ])))[order(pivot), ]
    f <- multinomial_logistic_normal(3, rank = 3, sigma = sd, refcat = ref,
      anchors = (1:4)[-ref][pivot], nodes = 19L, factor_nodes = 11L)
    map <- unname(which(B != 0, arr.ind = TRUE))
    expect_identical(f$loading.map, map)
    eta <- rbind(c(mean, B[map]))
    fit <- factor_deriv(rbind(y), eta, 1, f, 1L, scores = TRUE)
    expect_reference_equal(fit$l, log(value), 1e-9)
    if (ref == 1L) baseline <- fit$l else
      expect_reference_equal(fit$l, baseline, 1e-9)

    # Given e, the mean score is q = V^-1 e and the conditional factor
    # mean is B' q. Average the Gaussian scores and moments over e | y.
    q <- e %*% solve(V)
    gradient <- (crossprod(q, post * q) - solve(V)) %*% B
    score <- c(colSums(post * q), gradient[map])
    expect_reference_equal(fit$l1[1L, ], score, 1e-9)

    # A sparse fit uses exactly the same reference contrasts and pilot.
    for (level in 4:5) {
      sparse <- multinomial_logistic_normal(3, rank = 3, sigma = sd, refcat = ref,
        anchors = (1:4)[-ref][pivot], nodes = 19L, sparse_level = level)
      alt <- factor_deriv(rbind(y), eta, 1, sparse, 1L)
      expect_max_error(alt$l, log(value), 2e-6)
      expect_max_error(alt$l1[1L, ], score, 2e-5)
    }
    conditional <- q %*% B
    m <- colSums(post * conditional)
    centred <- sweep(conditional, 2L, m, "-")
    S <- diag(3L) - crossprod(B, solve(V, B)) + crossprod(centred, post * centred)
    expect_reference_equal(fit$scores$mean[1L, ], m, 1e-9)
    expect_reference_equal(fit$scores$covariance[1L, , ], S, 1e-9)
  }
}
check_mass()

# Differentiate the preceding order in predictor j, including third
# derivatives that involve all three loading columns.
check_differences <- function(y, eta, wt, f, columns = seq_len(f$nlp)) {
  z <- deriv(y, eta, wt, f, 3L)
  tri <- mgcv::trind.generator(f$nlp, reverse = FALSE)
  h <- 1e-5
  for (j in columns) {
    step <- eta * 0
    step[, j] <- h
    plus <- deriv(y, eta + step, wt, f, 2L)
    minus <- deriv(y, eta - step, wt, f, 2L)
    label <- paste(f$nlp, "predictors, column", j)
    expect_reference_equal(z$l1[, j], wt * (plus$l0 - minus$l0) / (2 * h),
                           1e-8, label)
    expect_reference_equal(z$l2[, tri$i2[j, ]], (plus$l1 - minus$l1) / (2 * h),
                           2e-8, label)
    expect_reference_equal(z$l3[, tri$i3[j, , ]],
                           (plus$l2 - minus$l2)[, tri$i2] / (2 * h), 5e-8, label)
  }
}

f <- multinomial_logistic_normal(3, rank = 3, sigma = 0, factor_nodes = 15L)
eta <- rbind(c(0.1, -0.5, 0.3, 0.22, -0.18, 0.11, 0.2, 0.14, 0.25))
y <- rbind(c(3, 0, 2, 6))
wt <- 1.3
check_differences(y, eta, wt, f)

# A zero third loading leaves the first two axes unchanged. The third
# factor retains a standard normal posterior independent of the others.
eta[, 9L] <- 0
tri <- f$tri
two <- multinomial_logistic_normal(3, rank = 2, sigma = 0, factor_nodes = 15L)
reduced <- deriv(y, eta[, 1:8, drop = FALSE], wt, two, 3L)
full <- factor_deriv(y, eta, wt, f, 3L, scores = TRUE)
expect_reference_equal(full$l, reduced$l, 1e-11)
expect_reference_equal(full$l1[1L, 1:8], reduced$l1[1L, ], 1e-11)
expect_reference_equal(full$l2[1L, tri$i2[1:8, 1:8]], reduced$l2[1L, two$tri$i2], 1e-11)
expect_reference_equal(full$l3[1L, tri$i3[1:8, 1:8, 1:8]],
                       reduced$l3[1L, two$tri$i3], 1e-11)
expect_reference_equal(full$scores$mean[1L, 3L], 0, 1e-11)
expect_reference_equal(full$scores$covariance[1L, 3L, ], c(0, 0, 1), 1e-11)

# Include a log SD, free non-anchor rows and a partial final batch
# of factor nodes. Check the packed arrays and direct REML contractions
# against the R implementation using the same quadrature nodes.
check_native <- function() {
  previous <- options(inlaws.mln.stage = 0L)
  on.exit(options(previous))
  f <- multinomial_logistic_normal(5, rank = 3, refcat = 2,
    anchors = c(4, 5, 1), nodes = 9L, factor_nodes = 5L)
  y <- rbind(c(3, 2, 0, 6, 4, 0), c(0, 3, 6, 2, 1, 4))
  wt <- c(0.6, 1.4)
  p <- f$nlp
  eta <- matrix(0.32 * sin(seq_len(2 * p)), 2L)
  eta[, 6L] <- log(c(0.3, 0.4))
  ref <- deriv(y, eta, wt, f, 3L)
  options(inlaws.mln.stage = 8L)
  fit <- deriv(y, eta, wt, f, 3L)
  for (key in c("l", "l0", "l1", "l2", "l3"))
    expect_reference_equal(fit[[key]], ref[[key]], 2e-9, key)

  metric <- matrix(cos(seq_len(2 * choose(p + 1L, 2L))), 2L)
  direct <- deriv(y, eta, wt, f, 3L, metric = metric)
  # The 18 predictors give enough packed triples for two workers.
  f$nthreads <- 2L
  expect_identical(deriv(y, eta, wt, f, 3L), fit)
  expect_identical(deriv(y, eta, wt, f, 3L, metric = metric), direct)
  for (i in 1:2) {
    third <- matrix(ref$l3[i, f$tri$i3], p)
    expected <- third %*% metric[i, f$tri$i2]
    expect_reference_equal(direct$contracted[i, ], drop(expected), 2e-9)
  }

  # Differentiate with respect to the estimated log SD at a finer rule.
  mixed <- multinomial_logistic_normal(5, rank = 3, refcat = 2,
    anchors = c(4, 5, 1), nodes = 19L, factor_nodes = 11L)
  check_differences(y, eta, wt, mixed, columns = 6L)
}
check_native()
