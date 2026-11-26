library("inlaws")

near <- function(x, y, tolerance = 1e-7) {
  stopifnot(isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = tolerance)))
}

expect_error <- function(expr, message) {
  err <- tryCatch(expr, error = identity)
  stopifnot(inherits(err, "error"), grepl(message, conditionMessage(err), fixed = TRUE))
}

probabilities <- function(eta) {
  numerators <- exp(cbind(0, eta))
  numerators / rowSums(numerators)
}

log_mass <- function(y, p) {
  vapply(seq_len(nrow(y)), function(i) {
    stats::dmultinom(y[i, ], prob = p[i, ], log = TRUE)
  }, numeric(1))
}

set.seed(814)
n <- 180L
dat <- data.frame(x = runif(n), z = runif(n), o = runif(n, -.4, .4),
                  w = rep(c(.5, 2, 1, 1.5), length.out = n))
dat$w[7L] <- 0
total <- c(1L, sample(3:30, n - 1L, replace = TRUE))
truth <- cbind(1.5 * sin(2 * pi * dat$x) + dat$o,
               1.4 * cos(2 * pi * dat$z) - dat$o / 2)
p <- probabilities(truth)
dat$y <- t(vapply(seq_len(n), function(i) {
  drop(stats::rmultinom(1L, total[i], p[i, ]))
}, integer(3)))
colnames(dat$y) <- c("a", "b", "c")
stopifnot(any(dat$y == 0), length(unique(total)) > 1L)

# The weighted intercept-only fit has a closed-form multinomial MLE.
intercepts <- gam(list(y ~ 1, ~1), family = multinomial(2), data = dat,
                  weights = w, method = "REML")
pooled <- colSums(dat$w * dat$y)
near(coef(intercepts), log(pooled[-1L] / pooled[1L]))
near(intercepts$null.deviance, deviance(intercepts))

# Free smoothing parameters and formula offsets in both predictors.
form <- list(y ~ s(x, k = 6) + offset(o), ~s(z, k = 6) + offset(-o / 2))
reml <- gam(form, family = multinomial(2), data = dat, weights = w,
            method = "REML")
reml_bfgs <- gam(form, family = multinomial(2), data = dat, weights = w,
                 method = "REML", optimizer = c("outer", "bfgs"))
reml_efs <- gam(form, family = multinomial(2), data = dat, weights = w,
                method = "REML", optimizer = "efs")
for (fit in list(reml, reml_bfgs, reml_efs)) {
  stopifnot(fit$method == "REML", fit$outer.info$conv == "full convergence",
            length(fit$sp) == 2L, all(is.finite(fit$sp) & fit$sp > 0),
            all(is.finite(vcov(fit))))
}
near(reml$gcv.ubre, reml_bfgs$gcv.ubre)
near(coef(reml), coef(reml_bfgs), tolerance = 5e-4)
near(reml$gcv.ubre, reml_efs$gcv.ubre, tolerance = 1e-5)
near(reml_efs$linear.predictors, predict(reml_efs, type = "link"))
near(logLik(reml_efs), sum(dat$w * log_mass(dat$y, predict(reml_efs, type = "response"))))

eta <- predict(reml, type = "link")
X <- predict(reml, type = "lpmatrix")
lpi <- attr(X, "lpi")
fitted_offset <- cbind(dat$o, -dat$o / 2)
linear <- vapply(lpi, function(j) drop(X[, j, drop = FALSE] %*% coef(reml)[j]),
                 numeric(n))
near(eta, linear + fitted_offset)
near(fitted(reml), eta)
pr <- predict(reml, type = "response", se.fit = TRUE)
stopifnot(identical(dim(pr$fit), c(n, 3L)), all(is.finite(pr$se.fit)))
near(pr$fit, probabilities(eta))
near(rowSums(pr$fit), rep(1, n))
near(logLik(reml), sum(dat$w * log_mass(dat$y, pr$fit)))

null_fit <- gam(list(y ~ 1 + offset(o), ~1 + offset(-o / 2)),
                family = multinomial(2), data = dat, weights = w, method = "REML")
near(reml$null.deviance, deviance(null_fit))
expected <- total * pr$fit
near(residuals(reml, type = "response"), dat$y - expected)
near(residuals(reml, type = "pearson"),
     sqrt(dat$w) * (dat$y - expected) / sqrt(expected * (1 - pr$fit)))
near(residuals(reml)^2,
     2 * dat$w * (log_mass(dat$y, dat$y / total) - log_mass(dat$y, pr$fit)))
near(sum(residuals(reml)^2), deviance(reml))

# Compare response standard errors with a finite-difference delta method.
nd <- dat[1:7, c("x", "z", "o")]
pred <- predict(reml, newdata = nd, type = "response", se.fit = TRUE, block.size = 3)
near(pred$fit, pr$fit[1:7, ])
near(pred$se.fit, pr$se.fit[1:7, ])
step <- 1e-5
jacobian <- vapply(seq_along(coef(reml)), function(j) {
  plus <- minus <- reml
  plus$coefficients[j] <- plus$coefficients[j] + step
  minus$coefficients[j] <- minus$coefficients[j] - step
  pp <- predict(plus, newdata = nd, type = "response")
  pm <- predict(minus, newdata = nd, type = "response")
  as.numeric((pp - pm) / (2 * step))
}, numeric(length(pred$fit)))
near(pred$se.fit, sqrt(rowSums((jacobian %*% vcov(reml)) * jacobian)))

# Shared smooth terms contribute to both logits through the same coefficients.
shared <- gam(list(y ~ 1 + offset(o), ~1 + offset(-o / 2), 1 + 2 ~ s(x, k = 6) - 1),
              family = multinomial(2), data = dat, weights = w, method = "REML")
shared_lpi <- attr(predict(shared, type = "lpmatrix"), "lpi")
stopifnot(length(intersect(shared_lpi[[1L]], shared_lpi[[2L]])) > 0L,
          shared$outer.info$conv == "full convergence")
shared_eta <- predict(shared, type = "link")
near(shared_eta[, 1L] - shared_eta[, 2L] - 1.5 * dat$o,
     rep(coef(shared)[1L] - coef(shared)[2L], n))
shared_pred <- predict(shared, type = "response", se.fit = TRUE)
near(shared_pred$fit, probabilities(shared_eta))
stopifnot(all(is.finite(shared_pred$se.fit)))

# NCV and QNCV score complete count rows. Use reordered neighbourhoods
# and joint deletions, then independently compute both held-out criteria.
rows <- rev(seq_len(n))
dropped <- lapply(rows, function(i) if (i %% 7L == 0L) c(i - 1L, i) else i)
nei <- list(a = unlist(dropped), ma = cumsum(lengths(dropped)), d = rows,
            md = seq_len(n), jackknife = FALSE)
gamma <- 1.15
for (method in c("NCV", "QNCV")) {
  fit <- gam(form, family = multinomial(2), data = dat, weights = w,
             method = method, nei = nei, gamma = gamma)
  stopifnot(fit$method == method, fit$outer.info$conv == "full convergence",
            identical(fit$family$qapprox, method == "QNCV"),
            length(fit$sp) == 2L, all(is.finite(fit$sp) & fit$sp > 0),
            is.finite(fit$gcv.ubre), is.finite(fit$NCV))
  held_out <- attr(fit$NCV, "eta.cv")
  full <- predict(fit, type = "link")[rows, , drop = FALSE]
  counts <- dat$y[rows, , drop = FALSE]
  p0 <- probabilities(full)
  full_log_mass <- log_mass(counts, p0)
  stopifnot(identical(dim(held_out), dim(full)), max(abs(held_out - full)) > 1e-3)
  if (method == "NCV") {
    cv_log_mass <- log_mass(counts, probabilities(held_out))
    score <- gamma * cv_log_mass + (1 - gamma) * full_log_mass
  } else {
    change <- cbind(0, held_out - full)
    mean_change <- rowSums(p0 * change)
    linear_change <- rowSums(counts * change) - total[rows] * mean_change
    quadratic_change <- -total[rows] * rowSums(p0 * (change - mean_change)^2)
    score <- full_log_mass + gamma * (linear_change + quadratic_change / 2)
  }
  near(fit$NCV, -sum(dat$w[rows] * score))
}

# Omit the entire response row when a count or a covariate is missing.
missing <- dat
missing$y[4L, 2L] <- NA
missing$z[8L] <- NA
fit <- gam(list(y ~ x, ~z), family = multinomial(2), data = missing, weights = w,
           method = "REML", na.action = na.exclude)
keep <- setdiff(seq_len(n), c(4L, 8L))
predict_excluded <- predict(fit, type = "response")
stopifnot(identical(dim(predict_excluded), c(n, 3L)),
          all(is.na(predict_excluded[-keep, ])))
near(fit$y, dat$y[keep, ])
near(logLik(fit), sum(dat$w[keep] * log_mass(dat$y[keep, ], predict_excluded[keep, ])))

# A matrix of unit totals represents one categorical outcome per row.
categorical <- dat
observed <- rep(seq_len(3L), length.out = n)
observed_indices <- cbind(seq_len(n), observed)
categorical$y <- matrix(0L, n, 3L)
categorical$y[observed_indices] <- 1L
fit <- gam(list(y ~ x, ~z), family = multinomial(2), data = categorical,
           weights = w, method = "REML")
near(logLik(fit), sum(dat$w * log(predict(fit, type = "response")[observed_indices])))

# A two-category count model reduces to ordinary grouped-binomial regression.
success <- stats::rbinom(n, total, stats::plogis(1.4 * dat$x + dat$o))
dat$y2 <- cbind(failure = total - success, success = success)
reference <- glm(cbind(success, failure) ~ x + offset(o), family = binomial(),
                 data = transform(dat, success = success, failure = total - success))
for (form2 in list(y2 ~ x + offset(o), list(y2 ~ x + offset(o)))) {
  fit2 <- gam(form2, family = multinomial(), data = dat, method = "REML")
  near(coef(fit2), coef(reference), tolerance = 1e-6)
  near(logLik(fit2), logLik(reference))
  near(deviance(fit2), deviance(reference))
  near(predict(fit2, type = "link"), predict(reference, type = "link"))
  pred2 <- predict(fit2, newdata = nd, type = "response", se.fit = TRUE, block.size = 3)
  p_success <- predict(reference, newdata = nd, type = "response")
  stopifnot(identical(dim(pred2$fit), c(nrow(nd), 2L)), all(is.finite(pred2$se.fit)))
  near(pred2$fit, cbind(1 - p_success, p_success))
}

# Both single-predictor formula styles can select smoothing parameters by NCV.
smooth2 <- y2 ~ s(x, k = 6) + offset(o)
for (method in c("NCV", "QNCV")) {
  fit2 <- gam(smooth2, family = multinomial(), data = dat, method = method)
  list_fit <- gam(list(smooth2), family = multinomial(), data = dat, method = method)
  for (fit in list(fit2, list_fit)) {
    stopifnot(fit$method == method, fit$outer.info$conv == "full convergence",
              length(fit$sp) == 1L, is.finite(fit$sp) && fit$sp > 0,
              is.finite(fit$NCV), all(is.finite(vcov(fit))))
  }
  near(fit2$sp, list_fit$sp)
  near(fit2$NCV, list_fit$NCV)
  near(predict(fit2, type = "response"), predict(list_fit, type = "response"))
}

# Validate grouped inputs at the normal fitting entry point.
expect_error(multinomial(1.5), "positive integer")
expect_error(gam(y ~ x, family = multinomial(2), data = dat), "one formula")
expect_error(gam(list(y2 ~ x, ~z), family = multinomial(2), data = dat), "count matrix")
expect_error(gam(form, family = multinomial(2), data = dat, weights = 0 * w), "not all zero")

bad <- dat
bad$y[1L, 1L] <- 0.5
expect_error(gam(form, family = multinomial(2), data = bad), "non-negative integers")
bad$y[1L, ] <- 0
expect_error(gam(form, family = multinomial(2), data = bad), "row totals")
bad <- dat
bad$y[, 1L] <- bad$y[, 1L] + bad$y[, 3L]
bad$y[, 3L] <- 0
expect_error(gam(form, family = multinomial(2), data = bad), "positive-weight observations")
