library("inlaws")

near <- function(actual, expected, tol = 1e-7) {
  actual <- as.numeric(actual)
  expected <- as.numeric(expected)
  stopifnot(length(actual) == length(expected), all(is.finite(actual)),
    all(is.finite(expected)), all(abs(actual - expected) <= tol * pmax(1, abs(expected))))
}

# Independently multiply successive adjacent odds and normalize their product.
probability <- function(eta) {
  odds <- exp(cbind(eta[, 1L], eta[, 1L] - eta[, -1L, drop = FALSE]))
  mass <- matrix(1, nrow(eta), ncol(eta) + 1L)
  for (j in seq_len(ncol(eta))) mass[, j + 1L] <- mass[, j] * odds[, j]
  mass / rowSums(mass)
}

observed_log_prob <- function(y, eta) log(probability(eta)[cbind(seq_along(y), y)])

R <- 4L
family <- adjacent_category(R)
design <- getFromNamespace(".acat_design", "inlaws")(R)
derivatives <- getFromNamespace(".acat_derivatives", "inlaws")
log_prob <- getFromNamespace(".acat_log_prob", "inlaws")
tri <- mgcv::trind.generator(R - 1L)
eta <- rbind(c(-.8, .7, -.3), c(.25, -.7, .5), c(.7, 1.1, -.9), c(1, .4, .2))
y <- c(1L, 4L, 2L, 3L)
w <- c(0, .65, 1, 2.3)
p <- probability(eta)
near(exp(log_prob(eta, design)), p)
near(rowSums(p), rep(1, nrow(eta)))
shifted <- eta
shifted[, 1L] <- shifted[, 1L] + .25
for (k in seq_len(R - 1L)) {
  stopifnot(all(rowSums(probability(shifted)[, seq_len(k), drop = FALSE]) <
    rowSums(p[, seq_len(k), drop = FALSE])))
}
near(log_prob(matrix(c(900, 0, 0), 1L), design), c(-2700, -1800, -900, 0))
extreme_mass <- c(1, exp(1), 0, exp(3))
near(exp(log_prob(matrix(c(1, 1e308, -1e308), 1L), design)),
  extreme_mass / sum(extreme_mass))

# Differentiate only the independent scalar likelihood, including mixed partials
# of every order. Richardson extrapolation reduces finite-difference bias.
finite_difference <- function(eta, variables, h) {
  if (!length(variables)) return(w * observed_log_prob(y, eta))
  step <- eta * 0
  step[, variables[1L]] <- h
  (finite_difference(eta + step, variables[-1L], h) -
    finite_difference(eta - step, variables[-1L], h)) / (2 * h)
}

exact <- derivatives(y, eta, w, design, tri, 4L)
near(exact$l0, w * observed_log_prob(y, eta))
near(exact$l, sum(exact$l0))
for (order in 1:4) {
  combinations <- expand.grid(rep(list(seq_len(R - 1L)), order))
  columns <- if (order == 1L) seq_len(R - 1L) else tri[[paste0("i", order, "r")]]
  for (column in seq_along(columns)) {
    variables <- as.integer(combinations[columns[column], ])
    coarse <- finite_difference(eta, variables, .012)
    fine <- finite_difference(eta, variables, .006)
    near(exact[[paste0("l", order)]][, column], (4 * fine - coarse) / 3, 5e-6)
  }
}

distribution <- family$gratia_diagnostics(eta, w, 1, y, eta)
for (k in seq_len(R)) {
  lower <- rowSums(p[, seq_len(k - 1L), drop = FALSE])
  upper <- lower + p[, k]
  near(distribution$cdf_left(k), lower)
  near(distribution$cdf(k), upper)
  near(distribution$cdf_left(k + .5), upper)
  near(exp(distribution$cdf_left(k, log_p = TRUE, lower_tail = FALSE)), 1 - lower)
}
near(distribution$mean, drop(p %*% seq_len(R)))
near(distribution$variance, rowSums(p *
  sweep(matrix(rep(seq_len(R), each = nrow(p)), nrow(p)), 1L, distribution$mean)^2))
quantile_prob <- distribution$cdf_left(y) + p[cbind(seq_along(y), y)] * .7
near(distribution$qf(quantile_prob), y)
near(distribution$qf(log1p(-quantile_prob), log_p = TRUE, lower_tail = FALSE), y)
extreme <- family$gratia_diagnostics(matrix(c(900, 0, 0), 1L), 1, 1, 4L, NULL)
near(extreme$cdf_left(4, log_p = TRUE), -900)
stopifnot(extreme$cdf_left(1) == 0, extreme$cdf(4) == 1)
set.seed(8353)
draw <- replicate(3000L, distribution$rd())
stopifnot(all(draw %in% seq_len(R)))
for (k in seq_len(R)) near(rowMeans(draw == k), p[, k], .035)

# Fit with free, separate smooths in the location and a threshold. Each
# criterion must beat a fit with smoothing parameters fixed at one.
set.seed(327)
n <- 480L
d <- data.frame(x = runif(n), z = runif(n), a = runif(n, -.2, .2),
  b = runif(n, -.2, .2), c = runif(n, -.2, .2), w = rep(c(.75, 1, 1.25), length.out = n))
d$w[4L] <- 0
eta <- with(d, cbind(.3 + 1.3 * sin(4 * pi * x) + a,
  .6 + 1.35 * cos(4 * pi * z) + b, -.6 + c))
cumulative <- t(apply(probability(eta), 1L, cumsum))
d$y <- 1L + rowSums(cumulative < runif(n))
formula <- adjacent_category_formula(y ~ s(x, k = 8) + offset(a), family,
  thresholds = list(~ s(z, k = 8) + offset(b), ~ 1 + offset(c)))
fixed_formula <- list(y ~ s(x, k = 8, sp = 1) + offset(a),
  ~ s(z, k = 8, sp = 1) + offset(b), ~ 1 + offset(c))
methods <- c("REML", "NCV", "QNCV")
ends <- seq(2L, n, by = 2L)
held_rows <- as.vector(rbind(ends, ends - 1L))
nei <- list(a = seq_len(n), ma = ends, d = held_rows, md = ends, jackknife = FALSE)
gamma <- 1.15
fit_model <- function(method, form = formula) {
  if (method == "REML") return(gam(formula = form, data = d, weights = w,
    family = family, method = method))
  gam(formula = form, data = d, weights = w, family = family, method = method,
    nei = nei, gamma = gamma)
}
fits <- setNames(lapply(methods, function(method) {
  fit <- fit_model(method)
  stopifnot(identical(fit$method, method), length(fit$sp) == 2L,
    all(is.finite(fit$sp) & fit$sp > 0), all(is.finite(fit$Vp)),
    is.finite(fit$gcv.ubre), identical(fit$outer.info$conv, "full convergence"))
  fixed <- fit_model(method, fixed_formula)
  stopifnot(as.numeric(fit$gcv.ubre) < as.numeric(fixed$gcv.ubre) - .01)
  near(as.numeric(logLik(fit)), sum(d$w * observed_log_prob(d$y, fitted(fit))))
  fit
}), methods)

# Independently score the held-out predictors, including observation weights.
for (fit in fits[2:3]) {
  base <- fitted(fit)[held_rows, , drop = FALSE]
  held <- attr(fit$gcv.ubre, "eta.cv")
  stopifnot(identical(dim(held), dim(base)))
  score <- function(t) -sum(d$w[held_rows] *
    observed_log_prob(d$y[held_rows], base + t * (held - base)))
  if (fit$method == "NCV") {
    expected <- gamma * score(1) + (1 - gamma) * score(0)
  } else {
    h <- .01
    first <- (score(-2 * h) - 8 * score(-h) + 8 * score(h) - score(2 * h)) / (12 * h)
    second <- (-score(-2 * h) + 16 * score(-h) - 30 * score(0) +
      16 * score(h) - score(2 * h)) / (12 * h^2)
    expected <- score(0) + gamma * (first + second / 2)
  }
  near(as.numeric(fit$gcv.ubre), expected)
}

fit <- fits$REML
p <- probability(fitted(fit))
pr <- predict(fit, type = "response", se.fit = TRUE)
stopifnot(identical(dim(pr$fit), c(n, R)), identical(dim(pr$se.fit), c(n, R)),
  all(is.finite(pr$se.fit) & pr$se.fit > 0))
near(pr$fit, p)
near(predict(fit, newdata = d[1:3, ], type = "response"), p[1:3, ])
near(predict(fit, newdata = d[1L, ], type = "response", se.fit = TRUE)$se.fit, pr$se.fit[1L, ])
near(sum(residuals(fit)^2), -2 * as.numeric(logLik(fit)))

# Reconstruct the Laplace score using a numerical coefficient Hessian and
# independently propagate coefficient uncertainty to category probabilities.
setup <- gam(formula, data = d, weights = w, family = family, fit = FALSE)
X <- predict(fit, type = "lpmatrix")
columns <- attr(X, "lpi")
offset <- as.matrix(d[c("a", "b", "c")])
predict_at <- function(beta) {
  vapply(columns, function(j) drop(X[, j, drop = FALSE] %*% beta[j]), numeric(n)) + offset
}
beta <- coef(fit)
near(predict_at(beta), fitted(fit))
objective <- function(beta) -sum(d$w * observed_log_prob(d$y, predict_at(beta)))
H <- optimHess(beta, objective)
S <- matrix(0, ncol(X), ncol(X))
for (j in seq_along(setup$S)) {
  block <- setup$off[j] - 1L + seq_len(ncol(setup$S[[j]]))
  S[block, block] <- S[block, block] + fit$sp[j] * setup$S[[j]]
}
rank <- sum(setup$rank)
log_det_S <- sum(log(eigen(S, symmetric = TRUE, only.values = TRUE)$values[seq_len(rank)]))
log_det_H <- 2 * sum(log(diag(chol(S + H))))
penalty <- drop(crossprod(beta, S %*% beta))
expected <- objective(beta) + (penalty + log_det_H - log_det_S -
  (ncol(X) - rank) * log(2 * pi)) / 2
near(as.numeric(fit$gcv.ubre), expected, 2e-7)
gradient <- vapply(seq_along(beta), function(j) {
  step <- numeric(length(beta))
  h <- step[j] <- 1e-5
  (probability(predict_at(beta + step))[1L, ] -
    probability(predict_at(beta - step))[1L, ]) / (2 * h)
}, numeric(R))
near(pr$se.fit[1L, ], sqrt(diag(gradient %*% fit$Vp %*% t(gradient))))

# The two-category model reduces to binomial logistic regression. Check
# omitted rows, offset handling, and prior weights through normal fit calls.
d$binary <- 1L + as.integer(d$y >= 3L)
d$binary[2L] <- NA_integer_
d$a[7L] <- NA_real_
d$w <- 4 * d$w
binary_family <- adjacent_category(2L)
binary_formula <- binary ~ x + offset(a)
stopifnot(identical(adjacent_category_formula(binary_formula, binary_family), binary_formula),
  identical(adjacent_category_formula(binary_formula, binary_family, list()), binary_formula))
binary <- gam(binary_formula, data = d, weights = w,
  family = binary_family, method = "REML", na.action = na.exclude)
reference <- glm(I(binary == 2L) ~ x + offset(a), data = d, weights = w,
  family = binomial(), na.action = na.exclude)
near(coef(binary), coef(reference), 1e-6)
prediction <- predict(binary, type = "response")
stopifnot(identical(unname(which(is.na(prediction[, 1L]))), c(2L, 7L)))
near(prediction[-c(2L, 7L), 2L], reference$fitted.values)
near(as.numeric(logLik(binary)), sum(binary$prior.weights *
  dbinom(binary$y - 1L, 1, plogis(binary$fitted.values), log = TRUE)))

# gam's separate offset applies to the fitted location only, while formula
# offsets enter all relevant predictors in both fitting and prediction.
off_data <- d[!is.na(d$a), ]
off_data$extra <- .15 * off_data$x
off_fit <- gam(list(y ~ x + offset(a), ~ z + offset(b), ~ offset(c)),
  data = off_data, weights = w, offset = extra, family = family, method = "REML")
off_link <- predict(off_fit, newdata = off_data, type = "link")
off_link[, 1L] <- off_link[, 1L] + off_data$extra
near(off_link, fitted(off_fit))
near(as.numeric(logLik(off_fit)), sum(off_data$w * observed_log_prob(off_data$y, off_link)))
null_fit <- gam(list(y ~ offset(a), ~ offset(b), ~ offset(c)), data = off_data,
  weights = w, offset = extra, family = family, method = "REML")
near(off_fit$null.deviance, -2 * as.numeric(logLik(null_fit)))

# Default leave-one-out NCV uses only retained rows.
loo <- gam(binary ~ s(x, k = 7) + offset(a), data = d, weights = w,
  family = adjacent_category(2L), method = "NCV", na.action = na.exclude)
stopifnot(identical(loo$method, "NCV"), length(loo$sp) == 1L, loo$sp > 0,
  identical(loo$outer.info$conv, "full convergence"), NROW(attr(loo$gcv.ubre, "eta.cv")) == n - 2L)

if (requireNamespace("gratia", quietly = TRUE) &&
    utils::packageVersion("gratia") >= "0.12.1") {
  distribution <- fit$family$gratia_diagnostics(fitted(fit), fit$prior.weights, 1,
    fit$y, fit$linear.predictors)
  pit <- gratia::quantile_residuals(fit, type = "pit", seed = 732)
  qr <- gratia::quantile_residuals(fit, type = "quantile", seed = 732)
  stopifnot(length(pit) == n, all(pit > distribution$cdf_left(fit$y)),
    all(pit < distribution$cdf(fit$y)))
  near(qr, qnorm(pit))
  binary_pit <- gratia::quantile_residuals(binary, type = "pit", seed = 732)
  stopifnot(length(binary_pit) == n,
    identical(unname(which(is.na(binary_pit))), c(2L, 7L)))
  appraisals <- list(gratia::appraise(fit, type = "quantile", seed = 732),
    gratia::appraise(fit, method = "simulate", type = "pearson", n_simulate = 5L, seed = 732))
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path, width = 8, height = 6)
  tryCatch(for (appraisal in appraisals) {
    stopifnot(inherits(appraisal, "patchwork"))
    print(appraisal)
  }, finally = invisible(grDevices::dev.off()))
  stopifnot(file.size(path) > 0)
  unlink(path)
}
