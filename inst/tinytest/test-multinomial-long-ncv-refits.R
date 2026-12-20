source("helpers.R", local = TRUE)
source("helpers-multinomial.R", local = TRUE)

# Give each non-reference category its own smooth, with an offset for
# every category. Shuffle the design independently of the fold order.
d <- data.frame(
  id = rep(seq_len(n), 3L), taxon = factor(rep(colnames(dat$y), each = n)),
  count = c(dat$y), x = dat$x, z = dat$z, w = dat$w
)
d$b <- as.numeric(d$taxon == "b")
d$c <- as.numeric(d$taxon == "c")
d$off <- d$x + dat$o[d$id] * (d$b - d$c / 2)
d <- d[sample.int(nrow(d)), ]

# Sample 7 has zero weight. Sample 5 is scored twice, in different folds.
deleted <- list(c(5, 6, 7), c(20, 21, 22), c(4, 5), 7, 74)
scored <- list(c(7, 5), c(22, 20), 5, 7, 74)
group_index <- function(sets) match(unlist(sets), unique(d$id))
groups <- list(a = group_index(deleted), ma = cumsum(lengths(deleted)),
               d = group_index(scored), md = cumsum(lengths(scored)))
folds <- multinomial_long_nei(d$id, d$taxon, groups)
# The mgcv row indices may be interleaved even within each fold.
shuffle <- function(rows, end) {
  fold <- rep(seq_along(end), diff(c(0, end)))
  rows[order(fold, runif(length(rows)))]
}
folds$a <- shuffle(folds$a, folds$ma)
folds$d <- shuffle(folds$d, folds$md)

# Use the same design, penalty matrices and log smoothing parameters in
# all fits. Zero the omitted samples' weights only for explicit refits.
f <- multinomial_long(d$id, d$taxon)
# Point constraints separate the two smooths from the category intercepts.
G <- gam(count ~ taxon + s(x, by = b, k = 5, bs = "cr", pc = 0.5) +
           s(z, by = c, k = 5, bs = "cr", pc = 0.5) + offset(off),
         data = d, weights = w, family = f, fit = FALSE)
ns <- asNamespace("mgcv")
Sl <- get("Sl.setup", ns)(G)
X <- get("Sl.initial.repara", ns)(Sl, G$X, both.sides = FALSE)
rho <- log(c(2, 4))
start <- NULL
fit_at <- function(log_sp, weights = G$w, cv = FALSE, quadratic = FALSE,
                   deriv = 0L) {
  family <- f
  family$qapprox <- quadratic
  get("gam.fit5", ns)(
    X, G$y, log_sp, Sl, weights = weights, offset = G$offset,
    family = family, deriv = deriv, scoreType = if (cv) "NCV" else "REML",
    nei = folds, gamma = gamma, start = start, control = gam.control(epsilon = 1e-12)
  )
}
base <- fit_at(rho)
start <- base$coefficients
eta <- drop(X %*% start) + d$off

# Assemble the retained information independently from the covariance
# of a multinomial count vector, using the original sample/category order.
row <- matrix(order(d$id, d$taxon), nrow = n, byrow = TRUE)
softmax <- function(x) exp(x) / sum(exp(x))
p <- t(apply(matrix(eta[row], n), 1L, softmax))
information <- lapply(seq_len(n), function(j) {
  x <- X[row[j, ], , drop = FALSE]
  V <- total[j] * (diag(p[j, ]) - tcrossprod(p[j, ]))
  dat$w[j] * crossprod(x, V %*% x)
})
direct <- exact <- numeric(length(folds$d))
positions <- vector("list", length(scored))
for (i in seq_along(deleted)) {
  omit <- deleted[[i]]
  H <- base$St + Reduce(`+`, information[-omit])
  score <- numeric(ncol(X))
  for (j in omit) {
    r <- row[j, ]
    residual <- dat$y[j, ] - total[j] * p[j, ]
    score <- score + dat$w[j] * drop(crossprod(X[r, ], residual))
  }
  ix <- seq.int(folds$md[i] - ncol(row) * length(scored[[i]]) + 1L, folds$md[i])
  pred <- folds$d[ix]
  direct[ix] <- eta[pred] - drop(X[pred, ] %*% solve(H, score))
  weights <- G$w
  weights[d$id %in% omit] <- 0
  refit <- fit_at(rho, weights)
  exact[ix] <- refit$linear.predictors[pred]

  target <- row[scored[[i]], , drop = FALSE]
  positions[[i]] <- matrix(ix[match(target, pred)], nrow = nrow(target))
}
expect_true(max(abs(exact - eta[folds$d])) > 0.01)
expect_true(max(abs(direct - exact)) < 0.002)

# One row per scored count vector, in scoring order even when folds overlap.
ids <- unlist(scored)
where <- do.call(rbind, positions)
contributions <- function(full, held, quadratic) {
  vapply(seq_along(ids), function(i) {
    j <- ids[i]
    lp <- full[row[j, ]]
    cv <- held[where[i, ]]
    p0 <- softmax(lp)
    mass <- dmultinom(dat$y[j, ], prob = p0, log = TRUE)
    if (quadratic) {
      change <- cv - lp
      centred <- change - sum(p0 * change)
      gain <- sum(dat$y[j, ] * centred) - total[j] * sum(p0 * centred^2) / 2
    } else {
      gain <- dmultinom(dat$y[j, ], prob = softmax(cv), log = TRUE) - mass
    }
    -dat$w[j] * (mass + gamma * gain)
  }, numeric(1L))
}

# gam.fit5() works on the scale used to optimise the smoothness. Five
# positive-weight predictions come from four original samples. The two
# predictions of sample 7 have zero weight and do not enter this ratio.
scale <- 4 / 5
for (q in c(FALSE, TRUE)) {
  criterion <- function(x, deriv = 0L)
    fit_at(x, cv = TRUE, quadratic = q, deriv = deriv)
  fit <- criterion(rho, 1L)
  label <- if (q) "QNCV" else "NCV"
  held <- attr(fit$NCV, "eta.cv")
  expect_length(held, length(direct), info = label)
  expect_max_error(held, direct, 1e-7, info = label)
  expected <- contributions(eta, direct, q)
  expect_max_error(fit$NCV, scale * sum(expected), 1e-7, info = label)
  expect_max_error(expected, contributions(eta, exact, q), 0.01, info = label)

  # Differentiate the independent scores, including the response of the
  # penalised coefficients to changes in each smoothing parameter.
  score <- function(model)
    contributions(model$linear.predictors, attr(model$NCV, "eta.cv"), q)
  h <- 1e-4
  gradients <- matrix(0, length(ids), length(rho))
  for (j in seq_along(rho)) {
    step <- h * (seq_along(rho) == j)
    plus <- criterion(rho + step)
    minus <- criterion(rho - step)
    gradients[, j] <- (score(plus) - score(minus)) / (2 * h)
    delta <- attr(plus$NCV, "eta.cv") - attr(minus$NCV, "eta.cv")
    expect_max_error(attr(fit$NCV, "deta.cv")[, j], delta / (2 * h),
                     1e-5, info = label)
  }
  expect_max_error(fit$NCV1, scale * colSums(gradients), 5e-7, info = label)
  by_sample <- rowsum(gradients, ids)
  expect_max_error(fit$Vg, crossprod(scale * by_sample), 5e-7, info = label)

  # gam() reports the sum, retaining the relative weight of every
  # prediction even when the neighbourhoods for a sample differ.
  public <- gam(G = G, sp = exp(rho), nei = folds, method = label, gamma = gamma,
                control = gam.control(epsilon = 1e-12))
  expect_max_error(public$NCV, sum(expected), 1e-7, info = label)
  expect_max_error(public$gcv.ubre, sum(expected), 1e-7, info = label)
  expect_numeric_equal(attr(public$NCV, "mean.repeats"), 1 / scale, 1e-12)
}
