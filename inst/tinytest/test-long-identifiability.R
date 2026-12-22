source("helpers.R", local = TRUE)

# An unpenalised constant times the loading duplicates a taxon contrast.
# With one smooth per taxon the common linear trend cancels as well.
set.seed(12)
n <- 80L
x <- runif(n)
Y <- vapply(seq_len(n), function(i)
  drop(rmultinom(1L, 20L, rgamma(3, c(1, 2, 3)))), integer(3L))
d <- data.frame(id = rep(seq_len(n), each = 3L),
                taxon = factor(rep(letters[1:3], n)),
                y = c(Y), x = rep(x, each = 3L))
d$a <- c(0, 1, -0.5)[as.integer(d$taxon)]
numeric_by <- y ~ taxon + s(x, by = a, k = 6, bs = "cr")
factor_by <- y ~ taxon + s(x, by = taxon, k = 5, bs = "cr", id = 1)
constrained <- y ~ taxon + s(x, by = a, k = 6, bs = "cr", pc = 0.5)

for (i in 1:3) {
  d <- d[sample.int(nrow(d)), ]
  f <- multinomial_long(d$id, d$taxon)
  dm <- dirmult_long(d$id, d$taxon)
  for (form in list(numeric_by, factor_by)) {
    expect_error(gam(form, family = f, data = d, method = "REML"), "not identifiable")
    expect_error(gam(list(form, ~ 1), family = dm, data = d, method = "NCV"),
                 "not identifiable")
  }
  m <- gam(constrained, family = f, data = d, method = "REML")
  estimates <- c(coef(m), sqrt(diag(vcov(m))), m$gcv.ubre)
  if (i == 1L) reference <- estimates
  expect_numeric_equal(estimates, reference, 1e-6)
}

# select adds a penalty on the null space. A fixed zero turns it off.
for (form in list(numeric_by, factor_by)) {
  setup <- gam(form, family = f, data = d, fit = FALSE, select = TRUE)
  expect_error(gam(G = setup, method = "REML", sp = c(-1, 0)), "not identifiable")
  expect_error(gam(form, family = f, data = d, method = "REML",
                   select = TRUE, sp = c(-1, 0)), "not identifiable")
  selected <- gam(G = setup, method = "REML", sp = c(1, 2))
  expect_true(all(is.finite(coef(selected))))
}
expect_true(all(is.finite(coef(gam(numeric_by, family = f, data = d,
                                   method = "REML", select = TRUE)))))

# Only the excluded stratum breaks the alias between a and taxon.
d$z <- as.integer(d$id > n / 2)
d$w <- 1 - d$z
d$u <- d$a * (1 + d$z)
expect_error(gam(y ~ taxon + u, family = f, data = d, weights = w, method = "REML"),
             "not identifiable")
expect_error(gam(list(y ~ taxon, ~ z), family = dm, data = d, weights = w,
                 method = "REML"), "not identifiable")
# The same loss of rank can occur in just one training fold.
groups <- order(unique(d$id))
nei <- long_nei(d$id, d$taxon, list(a = groups, ma = c(40, 80),
  d = groups[c(1, 41)], md = 1:2))
for (method in c("NCV", "QNCV")) {
  expect_error(gam(y ~ taxon + u, family = f, data = d, method = method, nei = nei),
               "Singular NCV deletion")
  expect_error(gam(list(y ~ taxon, ~ z), family = dm, data = d,
                   method = method, nei = nei), "Singular NCV deletion")
}

# A group of size one informs its logits but contributes nothing to the
# concentration likelihood. Neither stratum coding may estimate its own phi.
single <- d
j <- single$z == 1L
single$y[j] <- as.integer(as.integer(d$taxon[j]) == d$id[j] %% 3L + 1L)
for (phi in list(~ z, ~ 0 + factor(z))) {
  expect_error(gam(list(y ~ taxon, phi), family = dm, data = single,
                   method = "REML"), "Check concentration effects")
}
pooled <- gam(list(y ~ taxon + u, ~ 1), family = dm, data = single, method = "REML")
expect_true(all(is.finite(coef(pooled))))

# A proper random-effect penalty can supply the missing information.
# The unobserved stratum then keeps the unit variance implied by sp = 1.
single$stratum <- factor(single$z)
setup <- gam(list(y ~ taxon, ~ 0 + s(stratum, bs = "re")), family = dm,
             data = single, fit = FALSE)
penalised <- gam(G = setup, method = "REML", sp = 1)
expect_numeric_equal(diag(vcov(penalised))[4L], 1, 1e-8)
expect_error(gam(G = setup, method = "REML", sp = 0), "Check concentration effects")

# Positive finite likelihood at the upper end of a flat intercept prior
# makes the posterior improper, even when the likelihood has a finite mode.
setup <- gam(list(y ~ taxon, ~ 1), family = dm, data = d, fit = FALSE)
b <- c(0.7, 1.1)
p <- exp(c(0, b)) / sum(exp(c(0, b)))
limit <- sum(apply(Y, 2, dmultinom, prob = p, log = TRUE))
for (logphi in c(40, 80, 500)) {
  z <- dm$ll(setup$y, setup$X, c(b, logphi), setup$w, dm)
  expect_numeric_equal(z$l, limit, 1e-10)
}
expect_true(grepl("improper posterior", dm$gratia_mh_unavailable))

# A large category offset can be absorbed exactly by its coefficient.
d$off <- 100 * (d$taxon == "b")
m <- gam(y ~ taxon, family = f, data = d, method = "REML")
shift <- gam(y ~ taxon + offset(off), family = f, data = d, method = "REML")
expect_numeric_equal(predict_multinomial_long(shift), predict_multinomial_long(m), 1e-7)
ll <- function(fit, off)
  f$ll(d$y, model.matrix(fit), coef(fit), fit$prior.weights, f, offset = off)$l
expect_numeric_equal(ll(shift, list(d$off)), logLik(shift), 1e-10)
expect_numeric_equal(ll(m, list(NULL)), logLik(m), 1e-10)
expect_error(ll(m, list(NULL, NULL)), "single offset")
bad <- m
names(bad$coefficients) <- rep("duplicated", 2L)
expect_error(grouped_response_draws(bad, rbind(coef(bad))), "exactly once")

# The multinomial limit and the single-category limit both undermine
# the Gaussian approximation. Extra zero-weight rows cannot mask purity.
set.seed(4)
n <- 60L
y <- t(rmultinom(n, 30L, c(0.3, 0.2, 0.5)))
d <- data.frame(id = rep(seq_len(n), 3L),
                taxon = factor(rep(letters[1:3], each = n)), y = c(y), w = 1)
dm <- dirmult_long(d$id, d$taxon)
fit_warnings <- function(data) {
  messages <- character()
  withCallingHandlers(
    gam(list(y ~ taxon, ~ 1), family = dm, data = data, weights = w, method = "REML"),
    warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  messages
}
expect_true(any(grepl("multinomial boundary", fit_warnings(d))))
d$w[d$id == 1] <- 0
d$y[d$id > 1] <- 30L * as.integer(as.integer(d$taxon[d$id > 1]) ==
                                   d$id[d$id > 1] %% 3L + 1L)
expect_true(any(grepl("zero concentration boundary", fit_warnings(d))))

# The exact cell frequencies for two trials from a uniform multinomial.
# The best concentration is infinite but optimisation can stop well below
# the large-value threshold, with enormous uncertainty in log concentration.
y <- rbind(diag(2, 3), 1 - diag(3), 1 - diag(3))
d <- data.frame(id = rep(1:9, 3), taxon = factor(rep(letters[1:3], each = 9)),
                y = c(y), w = 1)
dm <- dirmult_long(d$id, d$taxon)
expect_true(any(grepl("Gaussian draws", fit_warnings(d))))
