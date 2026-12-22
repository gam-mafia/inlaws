source("helpers.R", local = TRUE)
source("helpers-long-ncv.R", local = TRUE)
source("helpers-multinomial.R", local = TRUE)

# Compare the two conditional designs with one shared time score,
# a common offset shift, non-unit weights and interleaved categories.
d <- data.frame(id = rep(seq_len(n), 3L),
                taxon = factor(rep(colnames(dat$y), each = n)),
                count = c(dat$y), x = dat$x, w = dat$w,
                a = rep(c(0, 1, -0.5), each = n))
d$off <- dat$o * d$a + dat$x
d <- d[sample.int(nrow(d)), ]
fam <- multinomial_long(d$id, d$taxon)
form_long <- count ~ taxon + s(x, by = a, k = 6, bs = "cr", pc = 0.5) + offset(off)
form_wide <- list(y ~ 1 + offset(o), ~ 1 + offset(-o / 2),
                  ~ 0 + s(x, k = 6, bs = "cr", pc = 0.5))
G <- gam(form_long, family = fam, data = d, weights = w, fit = FALSE)

# The reference neighbourhoods index the original wide data. Convert
# them to first-appearance order before expanding to long rows.
pos <- match(seq_len(n), unique(d$id))
groups <- list(a = pos[nei$a], ma = nei$ma, d = pos[nei$d], md = nei$md)
long <- multinomial_long_nei(d$id, d$taxon, groups)
expect_equal(d$id[long$a], rep(nei$a, each = 3L))
expect_equal(d$id[long$d], rep(nei$d, each = 3L))
expect_equal(long$ma, 3L * nei$ma)
expect_equal(long$md, 3L * nei$md)
expect_false(long$jackknife)
expect_equal(as.integer(d$taxon[long$d]), rep(1:3, n))
loo <- multinomial_long_nei(d$id, d$taxon)
expect_equal(loo, multinomial_long_nei(d$id, d$taxon,
                                       list(a = seq_len(n), ma = seq_len(n))))
expect_equal(d$id[loo$d], rep(unique(d$id), each = 3L))

for (method in c("NCV", "QNCV")) {
  fit <- gam(G = G, method = method, nei = long, gamma = gamma)
  wide <- gam(form_wide, data = dat, weights = w, method = method, nei = nei,
              gamma = gamma, family = multinomial(2, loadings = matrix(c(1, -0.5), 2)))
  expect_identical(fit$method, method)
  expect_identical(fit$outer.info$conv, "full convergence")
  expect_true(all(is.finite(vcov(fit))) && length(fit$sp) == 1L && fit$sp > 0)
  expect_numeric_equal(fit$NCV, wide$NCV, 1e-7)
  expect_max_error(log(fit$sp), log(wide$sp), 1e-4)
  lp <- matrix(attr(fit$NCV, "eta.cv"), ncol = 3, byrow = TRUE)
  h <- attr(wide$NCV, "eta.cv")
  expect_max_error(lp[, -1L] - lp[, 1L], h[, 1:2] + h[, 3] %o% c(1, -0.5), 1e-5)
  index <- cbind(d$id, as.integer(d$taxon))
  expect_max_error(predict_multinomial_long(fit), predict(wide, type = "response")[index],
                   1e-5)
  expect_numeric_equal(sum(residuals(fit)^2), deviance(fit), 1e-8)

  # gam() can set up default whole-group LOO. gam(G = ...) skips
  # presetup, so require explicit neighbourhoods on that path.
  auto <- gam(form_long, family = fam, data = d, weights = w, method = method)
  explicit <- gam(G = G, method = method, nei = loo, sp = unname(auto$sp))
  expect_identical(auto$method, method)
  expect_identical(auto$outer.info$conv, "full convergence")
  expect_numeric_equal(auto$NCV, explicit$NCV, 1e-7)
  expect_max_error(attr(auto$NCV, "eta.cv"), attr(explicit$NCV, "eta.cv"), 1e-5)
  expect_error(gam(G = G, method = method), "whole-group")

  # Reproduce the review example, including a zero-weight target.
  for (copies in 2:3) {
    ix <- rep(seq_len(n), copies)
    folds <- long_nei(d$id, d$taxon, list(a = ix, ma = seq_along(ix),
                                         d = ix, md = seq_along(ix)))
    repeated <- gam(G = G, method = method, nei = folds)
    expect_repeated_ncv(repeated, auto, copies)
    expect_max_error(predict_multinomial_long(repeated), predict_multinomial_long(auto),
                     1e-6, info = method)
  }
  # The omitted groups can have positive weight even if no target does.
  zero <- long_nei(d$id, d$taxon, list(a = pos[c(7, 8, 7, 9)], ma = c(2, 4),
                                      d = pos[c(7, 7)], md = 1:2))
  expect_error(gam(G = G, method = method, nei = zero), "scored group with positive weight")
}

# At a held-out sample the independent random-effect coefficient must
# have no contribution. Only this term and the offset enter the reference
# logit. A small penalty magnifies errors in subtracting a full-fit score.
u <- d[d$id <= 40, ]
u$count <- u$count + 1
u$id <- factor(u$id)
u$a <- u$a + 0.3
re <- gam(count ~ taxon + s(id, by = a, bs = "re") + offset(off), data = u,
          family = multinomial_long(u$id, u$taxon), method = "NCV", sp = 1e-6)
ref <- multinomial_long_nei(u$id, u$taxon)$d
ref <- ref[u$taxon[ref] == "a"]
held <- matrix(attr(re$NCV, "eta.cv"), ncol = 3, byrow = TRUE)
expect_true(max(abs(fitted(re)[ref] - u$off[ref])) > 0.1)
expect_max_error(held[, 1L], u$off[ref], 1e-6)

# A single coefficient, no smooths. The binary one-step logit is
# available directly from the total successes and trials retained.
b <- data.frame(id = rep(1:5, 2), taxon = factor(rep(1:2, each = 5)),
                y = c(4, 5, 2, 8, 1, 2, 5, 4, 3, 5))
binary <- multinomial_long(b$id, b$taxon)
fit <- gam(y ~ taxon, family = binary, method = "NCV", data = b)
totals <- rowsum(b$y, b$id)[, 1L]
success <- b$y[b$taxon == "2"]
p <- sum(success) / sum(totals)
eta <- qlogis(p) - (success - p * totals) / ((sum(totals) - totals) * p * (1 - p))
expect_numeric_equal(attr(fit$NCV, "eta.cv"), as.vector(rbind(0, eta)), 1e-7)
expect_numeric_equal(fit$NCV, -sum(dbinom(success, totals, plogis(eta), log = TRUE)), 1e-8)
extra <- gam(y ~ taxon, family = binary, method = "REML", data = b,
             nei = multinomial_long_nei(b$id, b$taxon))
expect_numeric_equal(extra$NCV, fit$NCV, 1e-8)

# With no smooths, retain the sum for both selection and a supplementary
# score requested alongside REML. The REML criterion itself is unchanged.
twice <- rep(1:5, 2)
repeat_nei <- long_nei(b$id, b$taxon, list(a = twice, ma = 1:10, d = twice, md = 1:10))
for (method in c("NCV", "QNCV", "REML")) {
  once <- gam(y ~ taxon, family = binary, method = method, data = b,
              nei = long_nei(b$id, b$taxon))
  twice_fit <- gam(y ~ taxon, family = binary, method = method, data = b, nei = repeat_nei)
  expect_numeric_equal(twice_fit$NCV, 2 * once$NCV, 1e-8)
  multiplier <- if (method == "REML") 1 else 2
  expect_numeric_equal(twice_fit$gcv.ubre, multiplier * once$gcv.ubre, 1e-8)
}

# With no penalty the covariance is just the sum of squared logit
# changes times (n - 1) / n. There are five samples and ten design rows.
jk <- multinomial_long_nei(b$id, b$taxon, jackknife = TRUE)
expect_false(jk$jackknife)
expect_true(jk$group.jackknife)
for (method in c("NCV", "QNCV")) {
  adjusted <- gam(y ~ taxon, family = binary, method = method, data = b, nei = jk)
  expect_numeric_equal(vcov(adjusted), 4 / 5 * sum((eta - qlogis(p))^2), 1e-8)
  expect_numeric_equal(vcov(adjusted, freq = TRUE), vcov(fit, freq = TRUE), 1e-8)
  expect_true(is.null(attr(adjusted$NCV, "group.jackknife")))
  expect_true(is.null(attr(adjusted$gcv.ubre, "group.jackknife")))
}
expect_error(gam(y ~ taxon, family = binary, method = "REML", data = b, nei = jk),
             "requires method")

# A neighbourhood may omit more samples than it scores. Duplicates,
# partial samples and scoring a retained sample are unsafe.
helper <- function(nei) multinomial_long_nei(b$id, b$taxon, nei)
expect_error(helper(list(a = 1:2, ma = 2L, d = 1, md = 1)), "at least two")
expect_error(helper(list(a = 1:5, ma = 1:5, d = 1:5)), "both d and md")
expect_error(helper(list(a = c(1.5, 2:5), ma = 1:5)), "integer")
expect_error(helper(list(a = c(1:5, 1), ma = 1:5)), "boundaries")
group_jk <- list(a = 1:5, ma = 1:5, jackknife = TRUE)
expect_equal(helper(group_jk), jk)
expect_identical(long_nei(b$id, b$taxon, group_jk, jackknife_scale = "coefficient"), jk)
expect_identical(long_nei(b$id, b$taxon, group_jk, jackknife_scale = "probability"),
                 multinomial_long_nei(b$id, b$taxon, jackknife = TRUE,
                                      jackknife_scale = "probability"))
expect_error(long_nei(b$id, b$taxon, jackknife_scale = "probability"), "jackknife = TRUE")
expect_error(long_nei(b$id, b$taxon, group_jk, jackknife = FALSE,
                      jackknife_scale = "probability"), "jackknife = TRUE")
expect_error(long_nei(b$id, b$taxon, jackknife = TRUE, jackknife_scale = "other"),
             "coefficient")
expect_equal(multinomial_long_nei(b$id, b$taxon, group_jk, jackknife = FALSE),
             multinomial_long_nei(b$id, b$taxon))
expect_error(helper(list(a = 1:5, ma = 1:5, jackknife = 1)), "jackknife")
# One score per focal group, allowing reordered predictions but never
# repeated or missing focal groups, or several scoring targets in a fold.
for (bad in list(list(a = 1:4, ma = 1:4, d = 1:4, md = 1:4),
                 list(a = c(1, 1:4), ma = 1:5, d = c(1, 1:4), md = 1:5),
                 list(a = 1:5, ma = c(2, 5), d = 1:5, md = c(2, 5)))) {
  expect_true(is.list(helper(bad)))
  bad$jackknife <- TRUE
  expect_error(helper(bad), "one neighbourhood per group")
}
unsafe <- jk
unsafe$jackknife <- TRUE
expect_error(gam(y ~ taxon, family = binary, method = "NCV", data = b, nei = unsafe),
             "multinomial_long_nei")
expect_error(helper(list(a = c(1, 1, 2), ma = c(2, 3), d = 1:2, md = 1:2)), "duplicates")
expect_error(helper(list(a = 1:5, ma = 1:5, d = 5:1, md = 1:5)), "must be deleted")
expect_error(helper(list(a = 1:2, ma = 1:2, d = c(1, 1, 2), md = 2:3)), "duplicates")

setup <- gam(y ~ taxon, family = binary, data = b, fit = FALSE)
for (field in c("a", "d")) {
  broken <- multinomial_long_nei(b$id, b$taxon)
  broken[[field]][c(1, 3)] <- broken[[field]][c(3, 1)]
  expect_error(gam(y ~ taxon, family = binary, method = "NCV", data = b,
                   nei = broken), "whole-group")
  expect_error(gam(G = setup, method = "QNCV", nei = broken), "whole-group")
}

# Deleting the only informative occurrence of a category, or the only
# observation supporting a coefficient, leaves no valid training fit.
b$w <- as.numeric(b$id != 2)
b$y[b$taxon == "2" & b$id > 2] <- 0
expect_error(gam(y ~ taxon, family = binary, data = b, weights = w,
                 method = "NCV"), "without positive-weight counts")
rare <- data.frame(id = rep(1:10, each = 3), taxon = factor(rep(letters[1:3], 10)),
                   y = c(22, 30, 48, 42, 12, 7, 28, 30, 29, 2, 8, 14, 50, 13, 16,
                         21, 22, 36, 10, 33, 33, 31, 17, 8, 31, 3, 36, 41, 17, 15))
rare$x <- as.integer(rare$id == 1 & rare$taxon == "b")
expect_error(gam(y ~ taxon + x, family = multinomial_long(rare$id, rare$taxon),
                 data = rare, method = "QNCV"), "Singular NCV deletion")
