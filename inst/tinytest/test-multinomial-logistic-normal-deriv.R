source("helpers.R", local = TRUE)

derivatives <- getFromNamespace(".mln_deriv", "inlaws")
multinomial_deriv <- getFromNamespace(".multinomial_deriv", "inlaws")

# Integrate the conditional mass directly against a standard normal density.
# The difference of two independent logit deviations has variance 2 * sd^2.
normal_mean <- function(f) {
  stats::integrate(function(z) stats::dnorm(z) * f(z), -10, 10,
                   rel.tol = 1e-10, abs.tol = 1e-14)$value
}
y <- rbind(c(0, 1), c(8, 2), c(300, 0), c(550, 450))
mu <- c(0.2, -0.75, -4, -0.1)
sd_logit <- c(0.35, 0.6, 0.7, 0.45)
eta <- cbind(mu, log(sd_logit))
w <- c(0.5, 2, 1, 0.75)
# Differentiating the normal density gives scores equal to the posterior
# means of z / sd and z^2 - 1 for the mean and log scale respectively.
target <- t(vapply(seq_len(nrow(y)), function(i) {
  scale <- sqrt(2) * sd_logit[i]
  mass <- function(z) {
    p <- stats::plogis(mu[i] + scale * z)
    stats::dbinom(y[i, 2L], sum(y[i, ]), p)
  }
  value <- normal_mean(mass)
  c(log(value),
    normal_mean(function(z) mass(z) * z / scale) / value,
    normal_mean(function(z) mass(z) * (z^2 - 1)) / value)
}, numeric(3L)))
family <- multinomial_logistic_normal(nodes = 35L)
z <- derivatives(y, eta, w, family, order = 1L)
expect_reference_equal(z$l0, target[, 1L], tolerance = 1e-8)
expect_reference_equal(z$l, sum(w * target[, 1L]), tolerance = 1e-8)
expect_reference_equal(z$l1, w * target[, 2:3], tolerance = 2e-8)

# Enumerate all outcomes at small totals using the default quadrature.
# With exchangeable logits the expected probabilities are exactly 1/3.
# A joint mixture puts more mass on a unanimous sample than a multinomial
# at those expected probabilities for N > 1.
for (N in c(1:3, 5L)) {
  counts <- as.matrix(expand.grid(a = 0:N, b = 0:N))
  counts <- counts[rowSums(counts) <= N, ]
  counts <- cbind(counts, N - rowSums(counts))
  eta <- matrix(c(0, 0, log(0.5)), nrow(counts), 3L, byrow = TRUE)
  z <- derivatives(counts, eta, rep(1, nrow(counts)),
                   multinomial_logistic_normal(2), order = 1L)
  mass <- exp(z$l0)
  expect_true(abs(sum(mass) - 1) < 1e-6, info = paste("total", N))
  expect_true(all(abs(colSums(mass * z$l1)) < 1e-5), info = paste("total", N))
  if (N > 1L) expect_true(mass[1L] > (1 / 3)^N)
}

# Remote quadrature nodes can have enormous Poisson rates and posterior
# weights that round to zero. Their derivatives must not produce 0 * Inf.
z <- derivatives(matrix(c(1, 0, 0), 1L), matrix(c(1, -1, log(5)), 1L), 1,
                 multinomial_logistic_normal(2, nodes = 35L), order = 3L)
expect_true(all(is.finite(unlist(z))))

# For three categories integrate over the two correlated log odds directly.
# Both contrasts subtract the first logit, inducing a shared covariance.
s <- c(0.55, 0.3, 0.7)
R <- chol(diag(s[-1L]^2) + s[1L]^2)
y <- rbind(c(0, 4, 8), c(7, 10, 3), c(5, 0, 2))
logits <- rbind(c(0, -0.2, 1), c(0, 0.8, -0.6), c(0, -1.5, -0.8))
w <- c(0.4, 2, 1)
target <- vapply(seq_len(nrow(y)), function(i) {
  # Two conditional binomials include the multinomial counting constant.
  log(normal_mean(function(x) {
    vapply(x, function(a) {
      b <- exp(logits[i, 2L] + a * R[1L, 1L])
      normal_mean(function(z) {
        d <- exp(logits[i, 3L] + a * R[1L, 2L] + z * R[2L, 2L])
        stats::dbinom(y[i, 1L], sum(y[i, ]), 1 / (1 + b + d)) *
          stats::dbinom(y[i, 2L], sum(y[i, 2:3]), b / (b + d))
      })
    }, numeric(1L))
  }))
}, numeric(1L))
for (ref in 1:3) {
  eta <- logits[, -ref] - logits[, ref]
  family <- multinomial_logistic_normal(2, sigma = s, refcat = ref, nodes = 25L)
  z <- derivatives(y, eta, w, family, order = 2L)
  expect_reference_equal(z$l0, target, tolerance = 1e-9, info = paste("reference", ref))
  expect_reference_equal(z$l, sum(w * target), tolerance = 1e-9)

  # Test both the exact zero case and the numerical limit using quadrature.
  baseline <- multinomial_deriv(cbind(y[, ref], y[, -ref]), eta, w, order = 3L)
  for (sigma in c(0, 1e-6)) {
    family <- multinomial_logistic_normal(2, sigma = sigma, refcat = ref, nodes = 25L)
    z <- derivatives(y, eta, w, family, order = 3L)
    for (name in c("l", "l0", "l1", "l2", "l3")) {
      expect_reference_equal(z[[name]], baseline[[name]], tolerance = 1e-9,
                             info = paste("SD", sigma, "reference", ref, name))
    }
  }
}

# Differentiate each preceding order, including all mixed log-SD partials.
# A zero-weight row should have no effect on the score or its derivatives.
y <- rbind(y, c(4, 1, 0))
eta <- cbind(rbind(logits[, -1L], c(0, 0.2)), log(c(0.45, 0.6, 0.35, 0.55)))
w <- c(w, 0)
for (spec in list("common", "fixed", "category", c(2L, 1L, 2L))) {
  # The middle category is the reference when estimating multiple SDs.
  if (identical(spec, "fixed")) {
    family <- multinomial_logistic_normal(2, sigma = s, nodes = 25L)
    lp <- eta[, 1:2]
  } else {
    ref <- if (identical(spec, "common")) 1L else 2L
    family <- multinomial_logistic_normal(2, refcat = ref, nodes = 25L, dispersion = spec)
    lp <- cbind(eta[, 1:2], outer(eta[, 3L], seq(0, 0.2, length.out = family$n.sd), "+"))
  }
  q <- ncol(lp)
  tri <- mgcv::trind.generator(q, reverse = FALSE)
  z <- derivatives(y, lp, w, family, order = 3L)
  for (d in 1:3) {
    ld <- z[[paste0("l", d)]]
    expect_identical(dim(ld), c(nrow(y), as.integer(choose(q + d - 1L, d))))
    expect_true(all(ld[4L, ] == 0))
  }
  h <- 1e-4
  for (j in seq_len(q)) {
    plus <- minus <- lp
    plus[, j] <- plus[, j] + h
    minus[, j] <- minus[, j] - h
    a <- derivatives(y, plus, w, family, order = 2L)
    b <- derivatives(y, minus, w, family, order = 2L)
    info <- paste("dispersion", paste(spec, collapse = ","), "predictor", j)
    expect_reference_equal(z$l1[, j], w * (a$l0 - b$l0) / (2 * h),
                           tolerance = 1e-7, info = info)
    expect_reference_equal(z$l2[, tri$i2[j, ]], (a$l1 - b$l1) / (2 * h),
                           tolerance = 1e-7, info = info)
    for (k in seq_len(q)) {
      expect_reference_equal(
        z$l3[, tri$i3[j, k, ]],
        (a$l2[, tri$i2[k, ]] - b$l2[, tri$i2[k, ]]) / (2 * h),
        tolerance = 2e-7, info = paste(info, "second predictor", k)
      )
    }
  }
}

# Each group of log SDs collapses to the same fixed rates, independently
# of the reference. Include non-leading and non-monotone group labels.
for (ref in 1:3) {
  ratios <- logits[, -ref] - logits[, ref]
  for (groups in list(c(2L, 1L, 2L), c(3L, 1L, 2L), c(1L, 1L, 1L))) {
    fixed <- multinomial_logistic_normal(2, refcat = ref, sigma = s[groups])
    model <- multinomial_logistic_normal(2, refcat = ref, dispersion = groups)
    log_sd <- matrix(log(s[seq_len(max(groups))]), nrow(logits), max(groups), byrow = TRUE)
    a <- derivatives(y[1:3, ], ratios, w[1:3], fixed)
    b <- derivatives(y[1:3, ], cbind(ratios, log_sd), w[1:3], model)
    expect_reference_equal(b$l0, a$l0, tolerance = 1e-12)
    expect_reference_equal(b$l1[, 1:2], a$l1, tolerance = 1e-12)
    expect_reference_equal(b$l2[, model$tri$i2[cbind(c(1, 1, 2), c(1, 2, 2))]],
                           a$l2, tolerance = 1e-12)
  }
}
