source("helpers.R", local = TRUE)
source("helpers-multinomial.R", local = TRUE)

# Unit weights are not assumed. Group and category order can both change.
i <- sample.int(3L * n)
d <- data.frame(id = rep(seq_len(n), 3L),
                taxon = factor(rep(colnames(dat$y), each = n)),
                count = c(dat$y), x = dat$x, w = dat$w,
                a = rep(c(0, 1, -0.5), each = n))
d$off <- dat$o * d$a + dat$x
d <- d[i, ]
fam <- multinomial_long(d$id, d$taxon)
fit <- gam(count ~ taxon + s(x, by = a, k = 6, bs = "cr") + offset(off),
           family = fam, data = d, weights = w, method = "REML", select = TRUE)
expect_true(fit$outer.info$conv == "full convergence")
expect_true(all(is.finite(fit$sp) & fit$sp > 0))
pr <- predict_multinomial_long(fit, se.fit = TRUE)
P <- matrix(pr$fit[order(i)], nrow = n)
expect_numeric_equal(rowSums(P), rep(1, n), 1e-12)
expect_numeric_equal(logLik(fit), sum(dat$w * log_mass(dat$y, P)), 1e-8)
expect_numeric_equal(residuals(fit, type = "response"), d$count - total[d$id] * pr$fit, 1e-8)
expect_numeric_equal(sum(residuals(fit)^2), deviance(fit), 1e-8)
expect_true(all(pr$se.fit > 0))
expect_error(predict(fit, type = "response"), "predict_multinomial_long")

# A new ordering and a new covariate value. Retain the common offset shift.
nd <- d[d$id %in% 1:4, ]
nd$x <- nd$x / 2
new <- predict_multinomial_long(fit, nd, nd$id, nd$taxon, TRUE)
X <- predict(fit, nd, type = "lpmatrix")
prob <- function(beta) {
  raw <- exp(drop(X %*% beta) + nd$off)
  raw / ave(raw, nd$id, FUN = sum)
}
expect_numeric_equal(new$fit, prob(coef(fit)), 1e-10)
step <- 1e-5
jac <- vapply(seq_along(coef(fit)), function(j) {
  dx <- as.numeric(seq_along(coef(fit)) == j) * step
  (prob(coef(fit) + dx) - prob(coef(fit) - dx)) / (2 * step)
}, numeric(nrow(nd)))
expect_numeric_equal(new$se.fit, sqrt(rowSums((jac %*% vcov(fit)) * jac)), 1e-7)

# Compare both general families with a shared random effect and nonzero
# reference loading. The random effect enters once per complete composition.
L <- matrix(c(1, -0.5), 2)
r <- dat[1:32, ]
r$id <- factor(seq_len(nrow(r)))
wide <- gam(list(y ~ 1 + offset(o), ~ 1 + offset(-o / 2), ~ 0 + s(id, bs = "re")),
            family = multinomial(2, loadings = L), data = r, weights = w,
            method = "REML", optimizer = c("outer", "bfgs"))
a <- d[d$id <= nrow(r), ]
a$id <- factor(a$id)
a$loading <- a$a + 0.3
long <- gam(count ~ taxon + s(id, by = loading, bs = "re") + offset(off),
            family = multinomial_long(a$id, a$taxon), data = a, weights = w,
            method = "REML")
ix <- cbind(as.integer(a$id), as.integer(a$taxon))
p1 <- predict(wide, type = "response", se.fit = TRUE)
p2 <- predict_multinomial_long(long, se.fit = TRUE)
expect_numeric_equal(p1$fit[ix], p2$fit, 1e-5)
expect_numeric_equal(p1$se.fit[ix], p2$se.fit, 1e-5)
expect_numeric_equal(wide$null.deviance, long$null.deviance, 1e-7)
expect_numeric_equal(wide$gcv.ubre, long$gcv.ubre, 1e-7)
expect_numeric_equal(wide$sp, long$sp, 1e-4)

# Direct checks on the grouped score, Hessian and directional trace.
b <- c(-0.2, 0.3, 0.5)
X <- cbind(d$taxon == "b", d$taxon == "c", d$x * d$a)
ll <- function(b, order = 1L) {
  fam$ll(d$count, X, b, d$w, fam, offset = d$off, deriv = order,
         d1b = diag(3), fh = diag(3))
}
z <- ll(b, 2L)
for (j in 1:3) {
  dx <- as.numeric(1:3 == j) * step
  plus <- ll(b + dx)
  minus <- ll(b - dx)
  expect_numeric_equal(z$lb[j], (plus$l - minus$l) / (2 * step), 1e-7)
  h <- (plus$lbb - minus$lbb) / (2 * step)
  expect_numeric_equal(z$lbb[, j], (plus$lb - minus$lb) / (2 * step), 1e-7)
  expect_numeric_equal(z$d1H[j], sum(diag(h)), 1e-7)
}

# Incomplete compositions and cell-wise validation can change the target.
expect_error(multinomial_long(d$id, rep(1L, nrow(d))), "one row per category")
expect_error(multinomial_long(d$id, replace(d$taxon, 1L, NA)), "complete")
expect_error(multinomial_long(d$id[-1L], d$taxon[-1L]), "one row per category")
expect_error(predict_multinomial_long(fit, nd, nd$id, rep("unknown", nrow(nd))),
             "one row per category")
expect_error(gam(count ~ taxon, family = fam, data = d, subset = id > 2), "Filter")
bad <- d
bad$count[1] <- NA
expect_error(gam(count ~ taxon, family = fam, data = bad, na.action = na.omit), "Filter")
expect_error(gam(count ~ taxon, family = fam, data = d, weights = seq_along(w)),
             "same finite")
expect_error(gam(count ~ taxon + x, family = fam, data = d), "vary within")
bad$count[1] <- -0.2
expect_error(gam(count ~ taxon, family = fam, data = bad), "integer")
bad$count <- d$count
bad$count[bad$id == 1] <- 0
expect_error(gam(count ~ taxon, family = fam, data = bad), "positive finite count")

# Splitting the rows of each sample across predict.gam() blocks must
# give the same conditional probabilities and standard errors.
blocks <- d[rep(seq_len(nrow(d)), 3L), ]
blocks$id <- blocks$id + rep(0:2, each = nrow(d)) * n
blocks <- blocks[order(blocks$taxon, blocks$id), ]
pred <- predict_multinomial_long(fit, blocks, blocks$id, blocks$taxon, TRUE)
ordering <- order(d$taxon, d$id)
ref <- matrix(ordering, nrow = n)[rep(seq_len(n), 3L), ]
expect_max_error(pred$fit, pr$fit[ref], 1e-10)
expect_max_error(pred$se.fit, pr$se.fit[ref], 1e-10)
