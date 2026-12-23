source("helpers.R", local = TRUE)

# An overdispersed three-category composition with two smooths, one for
# category b's log odds and one for the shared log concentration.
set.seed(764)
n <- 100L
samp <- data.frame(site = seq_len(n), depth = runif(n), temp = runif(n),
                   b_off = runif(n, -0.5, 0.5), c_off = runif(n, -0.5, 0.5),
                   phi_off = runif(n, -0.3, 0.3), w = rep(c(0, 0.8, 1, 1, 1.2), n / 5))
logits <- with(samp, cbind(0, b_off + sin(2 * pi * depth), c_off - 0.7))
phi <- with(samp, exp(2 + phi_off + 1.5 * cos(2 * pi * temp)))
shape <- phi * exp(logits) / rowSums(exp(logits))
y <- t(vapply(seq_len(n), function(i)
  drop(rmultinom(1, 35, rgamma(3, shape[i, ]))), integer(3)))
d <- samp[rep(seq_len(n), each = 3), ]
d$taxon <- factor(rep(c("a", "b", "c"), n))
d$count <- as.vector(t(y))
d$b <- as.numeric(d$taxon == "b")
d$off <- with(d, b * b_off + (taxon == "c") * c_off)
d <- d[sample(nrow(d)), ]
fam <- dirmult_long(d$site, d$taxon)

wide <- gam(list(y ~ s(depth, bs = "cr", k = 6, pc = 0.5) + offset(b_off),
                 ~ offset(c_off), ~ s(temp, bs = "cr", k = 5) + offset(phi_off)),
            data = samp, family = dirmult(2), weights = w, method = "REML",
            optimizer = c("outer", "bfgs"))
setup <- gam(list(count ~ taxon + s(depth, by = b, bs = "cr", k = 6, pc = 0.5) + offset(off),
                 ~ s(temp, bs = "cr", k = 5) + offset(phi_off)),
            data = d, family = fam, weights = w, method = "REML", fit = FALSE)
long <- gam(G = setup, method = "REML")
fixed <- gam(G = setup, method = "REML", sp = unname(wide$sp))
expect_identical(long$outer.info$conv, "full convergence")
expect_true(max(abs(log(long$sp / wide$sp))) < 0.01)
expect_numeric_equal(logLik(fixed), logLik(wide), 1e-7)
expect_numeric_equal(deviance(fixed), -2 * as.numeric(logLik(wide)), 1e-7)
expect_numeric_equal(long$null.deviance, wide$null.deviance, 1e-8)
expect_identical(attr(long, "gratia.default_residual_type"), "quantile")

# Compare conditional probabilities, concentrations and both delta-method
# standard errors at matched penalties, then change covariates and offsets.
pred <- predict_dirmult_long(fixed, se.fit = TRUE)
wide_pred <- predict(wide, type = "response", se.fit = TRUE)
as_long <- function(m, data)
  cbind(m[cbind(data$site, as.integer(data$taxon))], m[data$site, 4L])
nd <- d[d$site <= 6, ]
nd <- nd[nrow(nd):1L, ]
nd$depth <- nd$depth / 2
nd$phi_off <- nd$phi_off - 0.1
new <- predict_dirmult_long(fixed, nd, nd$site, nd$taxon, se.fit = TRUE)
nw <- samp[1:6, ]
nw$depth <- nw$depth / 2
nw$phi_off <- nw$phi_off - 0.1
wide_new <- predict(wide, nw, type = "response", se.fit = TRUE)
expect_identical(colnames(pred$fit), c("probability", "concentration"))
for (field in c("fit", "se.fit")) {
  expect_scaled_equal(pred[[field]], as_long(wide_pred[[field]], d), 1e-5)
  expect_scaled_equal(new[[field]], as_long(wide_new[[field]], nd), 1e-5)
}
expect_numeric_equal(predict_dirmult_long(fixed), pred$fit, 1e-12)
expect_numeric_equal(rowsum(pred$fit[, 1L], d$site), rep(1, n), 1e-12)
expect_numeric_equal(log(pred$fit[, 2L]), fitted(fixed)[, 2L], 1e-12)

# Evaluate the concentration SE on the log scale first. Squaring
# exp(500) would overflow, even though the delta-method SE is finite.
large <- nd
large$phi_off <- 500
lp <- predict(fixed, newdata = large, type = "link", se.fit = TRUE)
pr <- predict_dirmult_long(fixed, large, large$site, large$taxon, se.fit = TRUE)
expect_numeric_equal(log(pr$se.fit[, 2]), lp$fit[, 2] + log(lp$se.fit[, 2]), 1e-9)
large$phi_off <- ifelse(large$site <= 3, 900, -1000)
expect_warning(predict_dirmult_long(fixed, large, large$site, large$taxon),
               "log concentration")
extreme <- suppressWarnings(predict_dirmult_long(fixed, large, large$site,
                                                  large$taxon, se.fit = TRUE))
expect_false(anyNA(extreme$se.fit))
expect_true(all(is.infinite(extreme$se.fit[large$site <= 3, 2])))
expect_true(all(extreme$se.fit[large$site > 3, 2] == 0))
expect_numeric_equal(extreme$fit[, 1], new$fit[, 1], 1e-12)

# Separate categories into prediction blocks, crossing mgcv's row limit.
ii <- rep(seq_len(nrow(d)), 8L)
many <- d[ii, ]
many$site <- many$site + n * rep(0:7, each = nrow(d))
idx <- order(many$taxon, many$site)
many <- many[idx, ]
block <- predict_dirmult_long(fixed, many, many$site, many$taxon)
expect_numeric_equal(block, pred$fit[ii[idx], ], 1e-10)

expect_error(predict(fixed, type = "response"), "predict_dirmult_long")
expect_error(predict_dirmult_long(fixed, nd[-1L, ], nd$site[-1L], nd$taxon[-1L]),
             "one row per category")
nd$phi_off[1L] <- nd$phi_off[1L] + 1
expect_error(predict_dirmult_long(fixed, nd, nd$site, nd$taxon), "constant within")

# Verify weighted masses, gradients and curvature on the full long design.
# The offset on the reference category is nonzero and shared shifts cancel.
d$off <- d$off + d$depth
G <- gam(list(count ~ taxon + b:depth + offset(off), ~ temp + offset(phi_off)),
         data = d, family = fam, weights = w, method = "REML", fit = FALSE)
ll <- function(beta, ...)
  fam$ll(G$y, G$X, beta, G$w, fam, offset = G$offset, ...)
beta <- seq(-0.4, 0.6, length.out = ncol(G$X))
D <- matrix(rnorm(length(beta) * 2), length(beta))
V <- crossprod(matrix(rnorm(length(beta)^2), length(beta)))
cv <- ll(beta, deriv = 3L, d1b = D, ncv = TRUE)
rem <- ll(beta, deriv = 2L, d1b = D, fh = V)
rows <- fam$index$row
i <- d$site[rows[, 1L]]
mu <- matrix(exp(cv$lp[rows, 1L]), nrow(rows))
mu <- mu / rowSums(mu)
phi <- exp(cv$lp[rows[, 1L], 2L])
alpha <- phi * mu
counts <- y[i, ]
N <- rowSums(counts)
mass <- lgamma(N + 1) - rowSums(lgamma(counts + 1)) + lgamma(phi) -
  lgamma(N + phi) + rowSums(lgamma(alpha + counts) - lgamma(alpha))
expect_numeric_equal(cv$l0, samp$w[i] * mass, 1e-11)
expect_numeric_equal(rem$l, sum(samp$w[i] * mass), 1e-11)
expect_numeric_equal(rem$lb, cv$lb, 1e-12)
expect_numeric_equal(rem$lbb, cv$lbb, 1e-12)
for (j in seq_along(beta)) {
  step <- as.numeric(seq_along(beta) == j) * 1e-5
  plus <- ll(beta + step, deriv = 1L)
  minus <- ll(beta - step, deriv = 1L)
  expect_numeric_equal(rem$lb[j], (plus$l - minus$l) / 2e-5, 1e-6)
  expect_numeric_equal(rem$lbb[, j], (plus$lb - minus$lb) / 2e-5, 1e-6)
}
for (j in seq_len(ncol(D))) {
  step <- D[, j] * 1e-5
  plus <- ll(beta + step, deriv = 1L)
  minus <- ll(beta - step, deriv = 1L)
  expect_numeric_equal(cv$d1H[[j]], (plus$lbb - minus$lbb) / 2e-5, 1e-6)
  expect_numeric_equal(rem$d1H[j], sum(V * cv$d1H[[j]]), 1e-9)
}

# Compare the direct coefficient score to the packed NCV score even
# when the fitted likelihood is near either concentration boundary.
for (logphi in c(-700, 40)) {
  b <- beta
  b[attr(G$X, "lpi")[[2L]][1L]] <- logphi
  z <- ll(b, deriv = 1L, ncv = TRUE)
  score <- Reduce(`+`, lapply(seq_along(z$design), function(j)
    crossprod(z$design[[j]], z$l1[, j])))
  expect_numeric_equal(z$lb, score, 1e-10)
}

# Category-constant columns disappear from the softmax, and concentration
# is a single group parameter even when its predictor is modelled.
fit <- function(formula, data = d)
  gam(formula, data = data, family = fam, weights = w, method = "REML")
simple <- list(count ~ taxon, ~ 1)
expect_true(all(is.finite(coef(fit(simple)))))
expect_error(fit(count ~ taxon), "category formula")
expect_error(fit(list(count ~ taxon, ~ 0)), "category formula")
expect_error(fit(list(count ~ taxon + depth, ~ 1)), "vary within")
expect_error(fit(list(count ~ taxon, ~ taxon)), "constant within")
expect_error(fit(list(count ~ taxon, ~ offset(off))), "constant within")

# Reproduce round-off in repeated design rows independently of the BLAS.
# Perturb the predictor and offset on different non-reference categories.
form <- list(count ~ taxon + offset(off), ~ temp + offset(phi_off))
exact <- fit(form)
near <- transform(d, temp = temp + (taxon == "b") * 8 * .Machine$double.eps,
                  phi_off = phi_off + (taxon == "c") * 8 * .Machine$double.eps)
rounded <- fit(form, near)
expect_numeric_equal(coef(rounded), coef(exact), 1e-10)
expected <- predict_dirmult_long(exact, se.fit = TRUE)
actual <- predict_dirmult_long(exact, near, near$site, near$taxon, se.fit = TRUE)
ref <- fam$index$row[fam$index$id, 1L]
for (field in c("fit", "se.fit")) {
  expect_numeric_equal(actual[[field]], expected[[field]], 1e-12)
  expect_true(all(actual[[field]][, 2L] == actual[[field]][ref, 2L]))
}

# A large offset can nearly cancel the intercept. Check round-off on the
# scale of the offset even when the resulting log concentration is small.
shifted <- transform(d, phi_off = phi_off + 500 + (taxon == "b") * 1e-12)
model <- fit(form, shifted)
pr <- predict_dirmult_long(model, shifted, shifted$site, shifted$taxon)
expect_numeric_equal(pr, predict_dirmult_long(model, se.fit = TRUE)$fit, 1e-12)

# Even small genuine changes must fail. A compensating offset keeps the
# fitted link constant, so prediction must check the design separately.
bad <- d
bad$phi_off[1L] <- bad$phi_off[1L] + 1e-10
expect_error(fit(form, bad), "constant within")
expect_error(predict_dirmult_long(exact, bad, bad$site, bad$taxon), "constant within")
bad <- d
bad$temp[1L] <- bad$temp[1L] + 1e-10
expect_error(fit(form, bad), "constant within")
bad$phi_off[1L] <- bad$phi_off[1L] - 1e-10 * coef(exact)["temp.1"]
expect_error(predict_dirmult_long(exact, bad, bad$site, bad$taxon), "constant within")
bad_fit <- exact
bad_fit$linear.predictors[1L, 2L] <- bad_fit$linear.predictors[1L, 2L] + 1e-10
expect_error(predict_dirmult_long(bad_fit, se.fit = TRUE), "constant within")

bad <- d
bad$w[1L] <- bad$w[1L] + 1
expect_error(fit(simple, bad), "same finite non-negative weight")
bad <- d
bad$count <- as.integer(as.integer(bad$taxon) == bad$site %% 3L + 1L)
bad$count[bad$w == 0] <- 5L
expect_error(fit(simple, bad), "not identifiable")
bad <- d
bad$count[1L] <- 0.5
expect_error(fit(simple, bad), "non-negative integer")
