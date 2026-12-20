# Run with this checkout installed. Fit 29 or 69 separate smooths, one
# shared SD and one residual factor. The data are generated in category
# coordinates so centre both sets of loadings when comparing directions.
library("inlaws")

set.seed(2002)
for (J in c(30L, 70L)) {
  n <- 105L
  dat <- data.frame(x = runif(n))
  baseline <- seq(-1.5, 1.5, length.out = J)
  loading <- 0.48 * sin(seq_len(J) * 2.3)
  logits <- matrix(rnorm(n * J, sd = 0.32), n, J) + rep(baseline, each = n) +
    outer(rnorm(n), loading)
  logits[, 2L] <- logits[, 2L] + sin(6 * dat$x)
  dat$y <- t(vapply(seq_len(n), function(i) {
    drop(rmultinom(1L, sample(85:200, 1L), exp(logits[i, ])))
  }, integer(J)))
  fam <- multinomial_logistic_normal(J - 1L, rank = 1)
  forms <- multinomial_logistic_normal_formula(y ~ s(x, k = 4), fam)
  time <- system.time({
    fit <- mgcv::gam(forms, family = fam, data = dat, method = "REML", optimizer = "efs")
  })
  b <- multinomial_logistic_normal_loadings(fit)
  s <- exp(fitted(fit)[1L, J])
  alignment <- abs(cor(b, loading))
  print(c(categories = J, zeros = mean(dat$y == 0L), estimated_sd = s,
          alignment = alignment, elapsed = time[["elapsed"]]))
  stopifnot(fit$outer.info$conv == "full convergence",
            length(fit$sp) == J - 1L, abs(s - 0.32) < 0.1, alignment > 0.85,
            max(abs(fitted(fit) - predict(fit, type = "link"))) < 1e-7,
            abs(sum(multinomial_logistic_normal_log_mass(fit, dat$y)) -
                  as.numeric(logLik(fit))) < 1e-6)
}
