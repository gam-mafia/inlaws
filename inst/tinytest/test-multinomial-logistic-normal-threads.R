source("helpers-ncv-neighbourhoods.R", local = TRUE)

backend <- getFromNamespace(".mln_parallel", "inlaws")()
expect_true(backend %in% c("OpenMP", "serial"))
# The standard Ubuntu and Windows release CI jobs should exercise OpenMP.
if (identical(Sys.getenv("INLAWS_TEST_OPENMP"), "yes"))
  expect_identical(backend, "OpenMP")
expect_false("nthreads" %in% names(formals(multinomial_logistic_normal)))
expect_identical(multinomial_logistic_normal()$nthreads, 1L)
expect_identical(multinomial_logistic_normal()$ncv.threads, 1L)

# Workers process independent rows or packed entries. Every reduction in
# a row should have the same order, even in a partial final batch.
threads <- if (backend == "serial") 1L else 2L
deriv <- getFromNamespace(".mln_deriv", "inlaws")
check_threads <- function(n, ..., wt = NULL, large = FALSE) {
  one <- multinomial_logistic_normal(29, nodes = 9, ...)
  two <- one
  two$nthreads <- threads
  y <- matrix(seq_len(n * 30L) %% 7L, n)
  if (large) y[2L, 7L] <- 150001
  p <- one$nlp
  eta <- matrix(0.25 * sin(seq_len(n * p)), n)
  if (one$n.sd) eta[, 29L + seq_len(one$n.sd)] <- log(0.3)
  label <- paste("rank", one$rank, "large", large)
  # A saved family from before the thread option has no nthreads field.
  if (one$rank == 1L) one$nthreads <- NULL
  for (order in 0:3) {
    ref <- deriv(y, eta, wt, one, order)
    expect_true(all(is.finite(ref$l0)), info = label)
    expect_identical(deriv(y, eta, wt, two, order), ref, info = paste(label, order))
  }
  A <- matrix(cos(seq_len(n * choose(p + 1L, 2L))), n)
  expect_identical(deriv(y, eta, wt, two, metric = A),
                   deriv(y, eta, wt, one, metric = A), info = label)
}

check_threads(89L, dispersion = rep(1:3, 10L), refcat = 8L)
check_threads(17L, sigma = 0.3, large = TRUE)
check_threads(5L, rank = 2, factor_nodes = 5L, wt = c(1, 0.6))
check_threads(11L, rank = 1, factor_nodes = 7L, wt = c(1, 0, 0.5, 1.2))
# An exact conditional multinomial with more than 64 factor nodes.
check_threads(9L, rank = 2, sigma = 0, factor_nodes = 9L)

# Compare the full smoothing parameter search, including held-out
# predictors and gradients for grouped, reordered neighbourhoods.
set.seed(78)
n <- 45L
d <- data.frame(x = runif(n), z = runif(n))
rates <- exp(cbind(0, sin(2 * pi * d$x), d$z * 2 - 1) +
               matrix(rnorm(n * 3, sd = 0.3), n))
d$y <- t(vapply(seq_len(n), function(i)
  drop(rmultinom(1L, 15L + i %% 12L, rates[i, ])), integer(3L)))
fit_threads <- function(method, threads, nt = threads) {
  f <- multinomial_logistic_normal(2, sigma = 0.3, ncv_block_size = 22L)
  cv <- method %in% c("NCV", "QNCV")
  fit <- gam(list(y ~ s(x, k = 5), ~ z), family = f, data = d,
             method = if (cv) method else "REML",
             optimizer = if (method == "efs") "efs" else c("outer", "bfgs"),
             control = gam.control(nthreads = threads, ncv.threads = nt),
             nei = if (cv) grouped_neighbours(n))
  expect_identical(fit$family$nthreads, as.integer(threads))
  expect_identical(fit$family$ncv.threads, as.integer(nt))
  check_neighbourhood_fit(fit, if (cv) method else "REML", method, cv)
  fit[c("coefficients", "sp", "gcv.ubre", "Vp", "NCV", "outer.info")]
}

for (method in c("REML", "efs", "NCV", "QNCV"))
  expect_identical(fit_threads(method, threads), fit_threads(method, 1L), info = method)

# Reuse a setup with new controls. Track the thread limit passed to
# held-out likelihoods separately from ordinary fitting calls.
f <- multinomial_logistic_normal(2, sigma = 0.3, ncv_block_size = 22L)
ll <- f$ll
seen <- new.env()
f$ll <- function(y, X, coef, wt, family, ..., eta = NULL, ncv = FALSE) {
  if (!is.null(eta)) seen$held <- c(seen$held, family$nthreads)
  if (!ncv) seen$fit <- c(seen$fit, family$nthreads)
  ll(y, X, coef, wt, family, ..., eta = eta, ncv = ncv)
}
setup <- gam(list(y ~ s(x, k = 5), ~ z), family = f, data = d, fit = FALSE)
refit <- function(threads, nt) {
  seen$held <- seen$fit <- NULL
  fit <- gam(G = setup, method = "NCV", nei = grouped_neighbours(n),
             control = gam.control(nthreads = threads, ncv.threads = nt))
  expect_identical(unique(seen$fit), as.integer(threads))
  expect_identical(unique(seen$held), as.integer(nt))
  fit$NCV
}
if (backend == "serial") {
  expect_warning(refit(1, 2), "no OpenMP support")
} else {
  expect_identical(refit(1, 2), refit(2, 1))
}
expect_identical(setup$family$nthreads, 1L)
expect_identical(setup$family$ncv.threads, 1L)
