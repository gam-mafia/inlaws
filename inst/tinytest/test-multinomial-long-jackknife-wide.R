source("helpers.R", local = TRUE)
source("helpers-multinomial.R", local = TRUE)

# The shared smooth and point constraint give both designs the same
# coefficient basis. Include a common offset shift in the long design.
d <- data.frame(id = rep(seq_len(n), 3L),
                taxon = factor(rep(colnames(dat$y), each = n)),
                count = c(dat$y), x = dat$x, w = dat$w,
                a = rep(c(0, 1, -0.5), each = n))
d$off <- dat$o * d$a + d$x
d <- d[sample.int(nrow(d)), ]
cell <- cbind(d$id, as.integer(d$taxon))
form_long <- count ~ taxon + s(x, by = a, k = 6, bs = "cr", pc = 0.5) + offset(off)
form_wide <- list(y ~ 1 + offset(o), ~ 1 + offset(-o / 2),
                  ~ 0 + s(x, k = 6, bs = "cr", pc = 0.5))
fam <- multinomial_long(d$id, d$taxon)
G <- gam(form_long, data = d, weights = w, family = fam, fit = FALSE)

# The wide jackknife deletes the supplied neighbourhoods directly. Some
# contain two samples. Each scores just its focal sample, in reverse order.
nei$jackknife <- TRUE
pos <- match(seq_len(n), unique(d$id))
groups <- list(a = pos[nei$a], ma = nei$ma, d = pos[nei$d], md = nei$md)
ordinary <- multinomial_long_nei(d$id, d$taxon, groups, jackknife = FALSE)
adjusted <- multinomial_long_nei(d$id, d$taxon, groups, jackknife = TRUE)
for (method in c("NCV", "QNCV")) {
  wide <- gam(form_wide, data = dat, weights = w, method = method, nei = nei,
              gamma = gamma, family = multinomial(2, loadings = matrix(c(1, -0.5), 2)))
  fit <- gam(form_long, data = d, weights = w, family = fam, method = method,
             nei = adjusted, gamma = gamma)
  base <- gam(G = G, method = method, nei = ordinary, gamma = gamma)

  # The covariance adjustment must leave the selected criterion, including
  # its non-unit gamma and held-out logits, unchanged.
  expect_max_error(fit$sp, base$sp, 1e-8, info = method)
  expect_error(long_jackknife_covariance(base), "jackknife = TRUE")
  # Carry over mgcv's effective parameter count for smoothed fits.
  ll <- logLik(fit)
  expect_numeric_equal(composition_bic(fit),
                       -2 * as.numeric(ll) + log(n - 1) * attr(ll, "df"), 1e-9)
  expect_max_error(fit$NCV, base$NCV, 1e-8, info = method)
  expect_max_error(attr(fit$NCV, "eta.cv"), attr(base$NCV, "eta.cv"), 1e-8, info = method)
  expect_max_error(coef(fit), coef(wide), 1e-5, info = method)
  expect_true(max(abs(fit$Vp - base$Vp)) > 1e-3, info = method)
  expect_max_error(attr(fit$Ve, "Vp"), base$Vp, 1e-8, info = method)
  expect_max_error(attr(fit$Ve, "inv.learn"), attr(wide$Ve, "inv.learn"), 1e-5,
                   info = method)
  expect_max_error(vcov(fit), vcov(wide), 1e-6, info = method)
  expect_max_error(vcov(fit, unconditional = TRUE), vcov(wide, unconditional = TRUE),
                   1e-5, info = method)

  pr <- predict_multinomial_long(fit, se.fit = TRUE)
  reference <- predict(wide, type = "response", se.fit = TRUE)
  expect_max_error(pr$fit, reference$fit[cell], 1e-5, info = method)
  expect_max_error(pr$se.fit, reference$se.fit[cell], 1e-6, info = method)
}

# Now use a tensor product with two fixed penalties. Check the covariance
# independently in the original coefficient basis, after both of mgcv's
# reparameterisations have been undone.
d$z <- dat$z[d$id]
G <- gam(count ~ taxon + te(x, z, by = a, k = c(3, 3), pc = list(x = 0.5, z = 0.5)) +
           offset(off), data = d, weights = w, family = fam, fit = FALSE)
loo <- multinomial_long_nei(d$id, d$taxon, jackknife = TRUE)
fit <- gam(G = G, method = "NCV", nei = loo, sp = c(5, 1.5),
           control = gam.control(epsilon = 1e-12))
Vp <- attr(fit$Ve, "Vp")
H <- solve(Vp)
p <- predict_multinomial_long(fit)
delta <- vapply(seq_len(n), function(i) {
  take <- d$id == i
  X <- G$X[take, , drop = FALSE]
  mu <- total[i] * p[take]
  info <- dat$w[i] * (diag(mu) - tcrossprod(mu) / total[i])
  score <- dat$w[i] * crossprod(X, d$count[take] - mu)
  drop(solve(H - crossprod(X, info %*% X), score))
}, numeric(ncol(G$X)))
raw <- (n - 1) / n * tcrossprod(delta)
expect_max_error(long_jackknife_covariance(fit), raw, 1e-7)
alpha <- sum(diag(raw)) / sum(diag(fit$Ve))
expected <- raw + alpha * (Vp - fit$Ve)
expect_max_error(fit$Vp, expected, 1e-7)
expect_numeric_equal(attr(fit$Ve, "inv.learn"), alpha, 1e-7)

# On the probability scale, recover the original tensor design before
# forming the trace ratio. Compare with full per-row quadratic forms.
prob_nei <- long_nei(d$id, d$taxon, jackknife = TRUE, jackknife_scale = "probability")
prob <- gam(G = G, method = "NCV", nei = prob_nei, sp = c(5, 1.5),
            control = gam.control(epsilon = 1e-12))
Z <- p * (G$X - rowsum(p * G$X, d$id)[d$id, ])
Z <- Z[d$w > 0, ]
ratio <- sum((Z %*% raw) * Z) / sum((Z %*% fit$Ve) * Z)
expect_numeric_equal(attr(prob$Ve, "inv.learn"), ratio, 1e-7)
expect_max_error(vcov(prob), raw + ratio * (Vp - fit$Ve), 1e-7)

# Two fixed penalties, including one on the null space. Reuse prepared
# setups and delete one complete group at a time in each design.
wide_setup <- gam(form_wide, data = dat, weights = w, select = TRUE, fit = FALSE,
                  family = multinomial(2, loadings = matrix(c(1, -0.5), 2)))
long_setup <- gam(form_long, data = d, weights = w, family = fam,
                  select = TRUE, fit = FALSE)
lambda <- c(100, 20)
loo <- multinomial_long_nei(d$id, d$taxon, jackknife = TRUE)
wide <- gam(G = wide_setup, method = "NCV", sp = lambda, nei = list(jackknife = TRUE))
fit <- gam(G = long_setup, method = "NCV", sp = lambda, nei = loo)
expect_max_error(vcov(fit), vcov(wide), 1e-6)
expect_max_error(predict_multinomial_long(fit, se.fit = TRUE)$se.fit,
                 predict(wide, type = "response", se.fit = TRUE)$se.fit[cell], 1e-6)
