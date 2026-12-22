source("helpers.R", local = TRUE)
source("helpers-long-ncv.R", local = TRUE)
source("helpers-dirmult-smoothing.R", local = TRUE)

# Keep the spline bases identical by using the same knots and point
# constraint. A common shift to all category offsets cancels in the logits.
a <- data.frame(id = rep(seq_len(n), 3), taxon = factor(rep(letters[1:3], each = n)),
                count = c(d$y), x = d$x, z = d$z, w = d$w, o = d$o)
a$B <- as.numeric(a$taxon == "b")
a$off <- a$o * (a$B - (a$taxon == "c")) + a$z
a <- a[sample.int(nrow(a)), ]
f <- dirmult_long(a$id, a$taxon)
form <- list(y ~ s(x, k = 5, bs = "cr", pc = 0.5) + offset(o),
             ~ offset(-o), ~ s(z, k = 5, bs = "cr") + offset(o / 2))
long <- list(count ~ taxon + s(x, by = B, k = 5, bs = "cr", pc = 0.5) + offset(off),
             ~ s(z, k = 5, bs = "cr") + offset(o / 2))
G <- gam(long, family = f, data = a, weights = w, fit = FALSE)

# Some deletions also omit an adjacent group. Each scores just the focal
# count vector, including one with zero weight. Reverse the scoring order.
ii <- rev(seq_len(n))
dels <- lapply(ii, function(i) if (i %% 10L == 0L) c(i - 1L, i) else i)
nei <- list(a = unlist(dels), ma = cumsum(lengths(dels)),
            d = ii, md = seq_len(n), jackknife = TRUE)
pos <- match(seq_len(n), unique(a$id))
groups <- list(a = pos[nei$a], ma = nei$ma, d = pos[nei$d], md = nei$md)
nn <- long_nei(a$id, a$taxon, groups, jackknife = TRUE)
plain <- long_nei(a$id, a$taxon, groups)
expect_equal(nn, multinomial_long_nei(a$id, a$taxon, groups, jackknife = TRUE))

for (method in c("NCV", "QNCV")) {
  fit <- gam(G = G, method = method, nei = nn, gamma = 1.15)
  wide <- gam(form, data = d, family = dirmult(2), method = method,
              weights = w, nei = nei, gamma = 1.15)
  expect_identical(fit$outer.info$conv, "full convergence")
  expect_max_error(log(fit$sp), log(wide$sp), 1e-4)
  # mgcv replaces wide$NCV in the jackknife refit. The selected criterion
  # and its held-out predictors remain on the original gcv.ubre.
  expect_numeric_equal(fit$NCV, wide$gcv.ubre, 1e-7)
  expect_numeric_equal(sum(residuals(fit)^2), deviance(fit), 1e-9)
  held <- attr(fit$NCV, "eta.cv")
  logits <- matrix(held[, 1L], ncol = 3, byrow = TRUE)
  logphi <- held[seq(1L, nrow(held), by = 3L), 2L]
  expect_numeric_equal(held[, 2L], rep(logphi, each = 3L), 1e-12)
  expect_max_error(cbind(logits[, 2:3] - logits[, 1L], logphi),
                   attr(wide$gcv.ubre, "eta.cv"), 1e-5)

  # The second category intercept precedes the smooth in the long design.
  permutation <- c(1L, 6L, 2:5, 7:11)
  expect_max_error(vcov(fit), vcov(wide)[permutation, permutation], 1e-6)
  expect_max_error(attr(fit$Ve, "inv.learn"), attr(wide$Ve, "inv.learn"), 1e-5)
  raw <- long_jackknife_covariance(fit)
  expect_identical(colnames(raw), names(coef(fit)))
  # The regularisation of these full-rank deletion matrices is negligible.
  multiplier <- attr(fit$Ve, "inv.learn")
  expect_max_error(raw + multiplier * (attr(fit$Ve, "Vp") - fit$Ve), fit$Vp, 1e-8)
  pr <- predict_dirmult_long(fit, se.fit = TRUE)$se.fit
  ref <- predict(wide, type = "response", se.fit = TRUE)$se.fit
  expect_max_error(pr[, 1L], ref[cbind(a$id, as.integer(a$taxon))], 1e-6)
  expect_max_error(pr[, 2L], ref[a$id, 4L], 1e-4)

  # Two smooths, unequal case weights, offsets and joint neighbourhoods.
  # The direct jackknife deliberately requires one target per group.
  ordinary <- gam(G = G, method = method, nei = plain, gamma = 1.15)
  copies <- list(a = rep(groups$a, 2), ma = cumsum(rep(lengths(dels), 2)),
                 d = rep(groups$d, 2), md = seq_len(2 * n))
  twice <- long_nei(a$id, a$taxon, copies)
  repeated <- gam(G = G, method = method, nei = twice, gamma = 1.15)
  expect_repeated_ncv(repeated, ordinary, 2)
  expect_max_error(predict_dirmult_long(repeated), predict_dirmult_long(ordinary),
                   1e-5, info = method)
  zero <- long_nei(a$id, a$taxon, list(a = rep(pos[5], 2), ma = 1:2,
                                      d = rep(pos[5], 2), md = 1:2))
  expect_error(gam(G = G, method = method, nei = zero, sp = c(3, 9)),
               "scored group with positive weight")

  # Differentiate the criterion and each held-out predictor independently.
  score <- function(delta) {
    gam(G = G, method = method, nei = plain, gamma = 1.15,
        sp = unname(fit$sp) * exp(delta), control = gam.control(epsilon = 1e-12))$NCV
  }
  for (j in 1:2) {
    h <- 0.001
    plus <- score(diag(2)[, j] * h)
    minus <- score(-diag(2)[, j] * h)
    expect_max_error((plus - minus) / (2 * h), fit$outer.info$grad[j], 1e-5)
    diff <- (attr(plus, "eta.cv") - attr(minus, "eta.cv")) / (2 * h)
    expect_max_error(as.vector(diff), attr(fit$NCV, "deta.cv")[, j], 1e-5)
  }

  # Zeroing all rows of each omitted group keeps the spline basis and
  # penalties fixed. One Newton step should closely approximate these refits.
  for (i in 1:2) {
    deleted <- G
    deleted$w[a$id %in% dels[[i]]] <- 0
    refit <- gam(G = deleted, method = "REML", sp = unname(fit$sp))
    take <- seq_len(3L) + (i - 1L) * 3L
    expect_max_error(held[take, ], fitted(refit)[nn$d[take], ], 2e-4)
  }
}

# A valid deletion can include several scored groups, or repeat one in a
# different fold. Restoring the original group IDs too soon pools the scores.
g <- list(a = c(1, 2, 1, 3), ma = c(2, 4), d = c(2, 1, 1), md = c(2, 3))
folds <- long_nei(a$id, a$taxon, g)
fit <- gam(G = G, method = "NCV", nei = folds, sp = c(3, 9))
h <- attr(fit$NCV, "eta.cv")
z <- exp(matrix(h[, 1L], ncol = 3, byrow = TRUE))
phi <- exp(h[c(1, 4, 7), 2L])
alpha <- phi * z / rowSums(z)
id <- unique(a$id)[g$d]
y <- d$y[id, ]
N <- rowSums(y)
mass <- lgamma(N + 1) - rowSums(lgamma(y + 1)) + lgamma(phi) -
  lgamma(phi + N) + rowSums(lgamma(alpha + y) - lgamma(alpha))
expect_numeric_equal(fit$NCV, -sum(d$w[id] * mass), 1e-9)
