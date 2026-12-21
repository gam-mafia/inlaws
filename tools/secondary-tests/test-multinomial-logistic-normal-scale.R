# Many separate smooths are costly enough to keep these fits in the
# secondary suite. Draw fresh residuals, including on the reference logit.
set.seed(2027)
for (J in c(30L, 70L)) {
  n <- 105L
  dat <- data.frame(x = runif(n))
  baseline <- seq(-2.2, 2.2, length.out = J)
  logits <- matrix(rnorm(n * J, sd = 0.5), n, J) + rep(baseline, each = n)
  logits[, 2L] <- logits[, 2L] + sin(6 * dat$x)
  dat$y <- t(vapply(seq_len(n), function(i) {
    drop(rmultinom(1L, sample(85:200, 1L), exp(logits[i, ])))
  }, integer(J)))
  expect_true(mean(dat$y == 0L) > 0.2)

  fam <- multinomial_logistic_normal(J - 1L)
  forms <- multinomial_logistic_normal_formula(y ~ s(x, k = 4), fam)
  fit <- gam(forms, family = fam, data = dat, method = "REML", optimizer = "efs")
  expect_true(fit$outer.info$conv == "full convergence")
  expect_true(length(fit$sp) == J - 1L && all(is.finite(fit$sp)))
  expect_true(abs(exp(fitted(fit)[1L, J]) - 0.5) < 0.15)
  p <- predict(fit, type = "response")
  expect_identical(dim(p), c(n, J))
  expect_true(all(p > 0) && max(abs(rowSums(p) - 1)) < 1e-10)

  # Check the joint mass at the fitted predictors with a finer rule.
  finer <- multinomial_logistic_normal(J - 1L, nodes = 25L)
  check <- finer$ll(dat$y, NULL, NULL, NULL, finer, eta = fitted(fit))
  scores <- multinomial_logistic_normal_log_mass(fit, dat$y)
  expect_true(all(scores < 0) && max(abs(scores - check$l0)) < 1e-4)
}

# The grouped and category models use the same synthetic counts. Several
# rare categories can have near-zero individual SDs even with 135 samples.
set.seed(2028)
for (J in c(30L, 70L)) {
  n <- 135L
  dat <- data.frame(x = runif(n))
  baseline <- seq(-1.6, 1.6, length.out = J)
  group <- rep(1:3, length.out = J)
  truth <- c(0.3, 0.55, 0.8)
  logits <- matrix(rnorm(n * J, sd = rep(truth[group], each = n)), n, J) +
    rep(baseline, each = n)
  logits[, 2L] <- logits[, 2L] + sin(6 * dat$x)
  dat$y <- t(vapply(seq_len(n), function(i) {
    drop(rmultinom(1L, sample(160:350, 1L), exp(logits[i, ])))
  }, integer(J)))
  for (dispersion in list(group, "category")) {
    fam <- multinomial_logistic_normal(J - 1L, dispersion = dispersion)
    forms <- multinomial_logistic_normal_formula(y ~ s(x, k = 4), fam)
    near_zero <- FALSE
    fit <- withCallingHandlers(
      gam(forms, family = fam, data = dat, method = "REML", optimizer = "efs"),
      warning = function(w) {
        if (grepl("Fitted SD near zero", conditionMessage(w), fixed = TRUE)) {
          near_zero <<- TRUE
          invokeRestart("muffleWarning")
        }
      })
    expect_true(fit$outer.info$conv == "full convergence")
    expect_true(is.finite(fit$null.deviance) && fit$null.deviance > deviance(fit))
    sd <- exp(fitted(fit)[1L, J:fam$nlp])
    expect_true(near_zero == any(sd < 1e-4))
    # Compare averages over groups when the fit estimates separate SDs.
    averages <- tapply(sd[fam$sd.group], group, mean)
    expect_true(max(abs(averages - truth)) < 0.1)
    if (fam$n.sd == 3L) expect_true(!near_zero)
    p <- predict(fit, type = "response")
    expect_true(all(p > 0) && max(abs(rowSums(p) - 1)) < 1e-10)
  }
}

# Reuse the 70-category simulation. Partial pooling estimates a single
# smoothing parameter in addition to those for the 69 mean smooths.
setup <- gam(forms, family = fam, data = dat, fit = FALSE)
pooled <- gam(G = multinomial_logistic_normal_pool(setup), method = "REML",
              optimizer = "efs")
expect_true(pooled$outer.info$conv == "full convergence")
expect_true(length(pooled$sp) == J && pooled$sp[["sd.pool"]] > 0)
shrunk <- exp(fitted(pooled)[1L, J:fam$nlp])
expect_true(min(shrunk) > 0.1 && max(shrunk) < 1.5)
expect_true(mean((shrunk - truth[group])^2) < mean((sd - truth[group])^2))
expect_true(max(abs(predict(pooled, type = "link") - fitted(pooled))) < 1e-7)
