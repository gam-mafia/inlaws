directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-ncv-neighbourhoods.R"), local = TRUE)

# Reuse the rank-three simulation so both rules see the same predictors,
# count totals and reference category.
set.seed(8215)
n <- 48L
d <- data.frame(x = runif(n), z = runif(n, -1, 1))
B <- 0.65 * rbind(a = c(-0.2, 0.3, 0.35), b = c(0.5, 0.05, 0.09),
                  c = c(0, 0, 0), d = c(0.1, -0.5, 0.15),
                  e = c(-0.3, 0.17, -0.1), f = c(-0.1, -0.1, -0.5))
U <- matrix(rnorm(n * 3L), n)
mu <- cbind(sin(6 * d$x), -0.1, 0, 0.25 * d$z, -0.2, 0.1)
logits <- mu + tcrossprod(U, B)
N <- sample(95:145, n, replace = TRUE)
d$y <- t(vapply(seq_len(n), function(i) {
  drop(rmultinom(1L, N[i], exp(logits[i, ])))
}, integer(6L)))
colnames(d$y) <- rownames(B)

# Fit the product reference without blocking. For the sparse fits, retain
# all first-pass blocks for NCV and regenerate them for QNCV. A 21-row
# block contains seven three-row neighbourhoods, with a shorter final block.
fit_rule <- function(label, level = NULL) {
  cv <- label %in% c("NCV", "QNCV")
  method <- if (cv) label else "REML"
  f <- multinomial_logistic_normal(5L, sigma = 0, rank = 3L, refcat = "c",
    factor_nodes = if (is.null(level)) 7L, sparse_level = level,
    ncv_block_size = if (is.null(level)) Inf else 21L,
    ncv_cache = if (label == "NCV") 2 else 0)
  form <- multinomial_logistic_normal_formula(y ~ 1, f)
  form[[1L]] <- y ~ s(x, k = 4)
  form[[3L]] <- ~ z
  nei <- if (cv) grouped_neighbours(n)
  fit <- gam(form, family = f, data = d, method = method, nei = nei,
             optimizer = if (label == "efs") "efs" else c("outer", "bfgs"))
  check_neighbourhood_fit(fit, method, label, ncv = cv)
  fit
}

grids <- c(REML = 4L, efs = 5L, NCV = 4L, QNCV = 5L)
for (label in names(grids)) {
  ref <- fit_rule(label)
  fit <- fit_rule(label, grids[[label]])
  expect_identical(fit$family$sparse_level, grids[[label]])
  expect_identical(fit$family$anchor.categories, ref$family$anchor.categories)
  expect_true(abs(log(fit$sp / ref$sp)) < 1e-3, info = label)
  expect_true(abs(fit$gcv.ubre - ref$gcv.ubre) < 0.003, info = label)
  expect_true(max(abs(coef(fit) - coef(ref))) < 1e-4, info = label)
  expect_true(max(abs(fit$Vp - ref$Vp)) < 1e-5, info = label)
  covariance <- multinomial_logistic_normal_covariance
  expect_true(max(abs(covariance(fit) - covariance(ref))) < 1e-4, info = label)
  mass <- multinomial_logistic_normal_log_mass(fit, d$y)
  expect_numeric_equal(logLik(fit), sum(mass), 1e-9, info = label)
  expect_numeric_equal(residuals(fit, type = "deviance")^2, -2 * mass, 1e-9)

  if (label == "REML") {
    # Score the same fitted predictors with a different factor integral.
    fine <- ref$family
    fine$factor_nodes <- 11L
    checked <- fine$ll(d$y, NULL, NULL, NULL, fine, eta = fitted(fit))$l0
    expect_true(max(abs(mass - checked)) < 1e-5)
    scores <- multinomial_logistic_normal_scores(fit)
    reference <- multinomial_logistic_normal_scores(ref)
    expect_true(max(abs(scores$mean - reference$mean)) < 1e-4)
    expect_true(max(abs(scores$covariance - reference$covariance)) < 1e-4)
    nd <- d[c(5, 1), ]
    p <- predict(fit, newdata = nd, type = "response")
    expect_numeric_equal(rowSums(p), c(1, 1), 1e-10)
    expect_true(max(abs(p - predict(ref, newdata = nd, type = "response"))) < 1e-5)
    diagnostics <- fit$family$gratia_diagnostics(fitted(fit)[c(5, 1), ], 1, 1, nd$y)
    expect_numeric_equal(diagnostics$mean, rowSums(nd$y) * p, 1e-9)
    expect_numeric_equal(rowSums(diagnostics$rd()), rowSums(nd$y), 0)
  }

  if (!label %in% c("NCV", "QNCV")) next
  rows <- grouped_neighbours(n)$d
  cv <- attr(fit$NCV, "eta.cv")
  expect_true(max(abs(cv - attr(ref$NCV, "eta.cv"))) < 1e-4, info = label)
  expect_true(abs(fit$NCV - ref$NCV) < 0.003, info = label)
  # Hold out complete compositions and account for changes in the loadings.
  full <- fitted(fit)[rows, , drop = FALSE]
  change <- cv - full
  expect_true(max(abs(change[, 6:17])) > 1e-3)
  criterion <- function(a) {
    fit$family$ll(d$y[rows, ], NULL, NULL, NULL, fit$family, eta = full + a * change)$l
  }
  if (label == "NCV") {
    expect_numeric_equal(fit$NCV, -criterion(1), 1e-9)
  } else {
    h <- 0.001
    left <- criterion(-h)
    right <- criterion(h)
    mid <- criterion(0)
    approx <- mid + (right - left) / (2 * h) + (right + left - 2 * mid) / (2 * h^2)
    expect_true(abs(fit$NCV + approx) < 1e-3)
  }
}
