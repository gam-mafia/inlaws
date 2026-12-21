# Fit two residual factors in addition to independent logit deviations.
# Install this checkout first. This deliberately runs outside tinytest.
library("inlaws")

simulate_counts <- function(n, loading, sd) {
  J <- nrow(loading)
  dat <- data.frame(x = runif(n))
  baseline <- seq(-1.5, 1.5, length.out = J)
  u <- matrix(rnorm(2L * n), n, 2L)
  logits <- matrix(rnorm(n * J, sd = sd), n, J) + rep(baseline, each = n) +
    tcrossprod(u, loading)
  logits[, 2L] <- logits[, 2L] + sin(6 * dat$x)
  dat$y <- t(vapply(seq_len(n), function(i) {
    drop(rmultinom(1L, sample(85:200, 1L), exp(logits[i, ])))
  }, integer(J)))
  list(dat = dat, u = u)
}

assess <- function(fit, dat, u, loading) {
  J <- nrow(loading)
  K <- J - 1L
  # The subspace and the shared part of the covariance are invariant
  # to the choice of axes. Centre over all categories before comparing.
  B <- multinomial_logistic_normal_loadings(fit, rotation = "procrustes",
                                            target = loading)
  estimated <- scale(B, scale = FALSE)
  truth <- scale(loading, scale = FALSE)
  cosine <- svd(crossprod(qr.Q(qr(estimated)), qr.Q(qr(truth))))$d
  agreement <- cor(c(tcrossprod(estimated)), c(tcrossprod(truth)))
  z <- multinomial_logistic_normal_scores(fit, rotation = "procrustes",
                                          target = loading)
  score_cor <- diag(cor(z$mean, u))
  sigma <- exp(fitted(fit)[1L, J])
  print(c(categories = J, zeros = mean(dat$y == 0L), estimated_sd = sigma,
          covariance_correlation = agreement, smallest_cosine = min(cosine),
          score_cor = score_cor))
  stopifnot(fit$outer.info$conv == "full convergence",
            length(fit$sp) == K, abs(sigma - 0.32) < 0.1,
            min(cosine) > 0.8, agreement > 0.8,
            max(abs(fitted(fit) - predict(fit, type = "link"))) < 1e-7,
            abs(sum(multinomial_logistic_normal_log_mass(fit, dat$y)) -
                  as.numeric(logLik(fit))) < 1e-6)

  # A separate simulation uses entirely new samples and residual scores.
  # Compare joint predictive log masses at the observed totals with the
  # independent-logit GAM, allowing it to estimate its own SD and smooths.
  set.seed(3000 + J)
  test <- simulate_counts(48L, loading, 0.32)$dat
  base <- multinomial_logistic_normal(K)
  forms <- multinomial_logistic_normal_formula(y ~ s(x, k = 4), base)
  independent <- mgcv::gam(forms, data = dat, family = base, method = "REML",
                           optimizer = "efs")
  fresh <- multinomial_logistic_normal_log_mass(fit, test$y, test)
  baseline <- multinomial_logistic_normal_log_mass(independent, test$y, test)
  finer <- fit
  finer$family$factor_nodes <- 11L
  check <- multinomial_logistic_normal_log_mass(finer, test$y, test)
  print(c(rank0 = mean(baseline), rank2 = mean(fresh),
          mean_gain = mean(fresh - baseline), order_change = max(abs(check - fresh))))
  stopifnot(all(is.finite(c(fresh, baseline))), max(abs(check - fresh)) < 1e-4)
}

for (J in c(30L, 70L)) {
  set.seed(2027 + J)
  loading <- cbind(0.48 * sin(seq_len(J) * 2.3), 0.42 * cos(seq_len(J) * 1.3))
  sim <- simulate_counts(105L, loading, 0.32)
  fam <- multinomial_logistic_normal(J - 1L, rank = 2L)
  forms <- multinomial_logistic_normal_formula(y ~ s(x, k = 4), fam)
  time <- system.time({
    fit <- mgcv::gam(forms, family = fam, data = sim$dat, method = "REML",
                     optimizer = "efs")
  })
  print(time)
  assess(fit, sim$dat, sim$u, loading)
}
