source("helpers.R", local = TRUE)
source("helpers-dirmult-smoothing.R", local = TRUE)

# Give both models the same overdispersed compositions. Offsets vary
# among categories, while the concentration has its own predictor.
n <- 73L
d <- d[seq_len(n), ]
d$w[seq(9, n, by = 11)] <- 0
a <- data.frame(id = seq_len(n), taxon = factor(rep(letters[1:3], each = n)),
                count = c(d$y), x = d$x, z = d$z, w = d$w, o = d$o)
a$u <- as.numeric(a$taxon == "b")
a$v <- as.numeric(a$taxon == "c")
a$off <- a$o * (a$u - a$v) + a$z
a <- a[sample.int(nrow(a)), ]

fit <- function(data, dm, sp = -1, ...) {
  fam <- if (dm) dirmult_long else multinomial_long
  f <- count ~ u + v + s(x, by = v, k = 5, bs = "cr", pc = 0.5) + offset(off)
  if (dm) f <- list(f, ~ z + offset(o / 2))
  gam(f, data = data, family = fam(data$id, data$taxon), weights = w, sp = sp,
      method = if (dm) "NCV" else "QNCV", control = gam.control(epsilon = 1e-10),
      nei = long_nei(data$id, data$taxon, jackknife = TRUE, ...))
}
scaled <- transform(a, u = u / 100)
changed <- transform(a, taxon = relevel(taxon, "b"), u = as.numeric(taxon == "a"))
changed <- changed[order(changed$id), ]

# Differentiate the softmax numerically in a fixed category order.
# Only the columns of the first formula enter category probabilities.
reference <- function(m, data) {
  i <- order(data$id, match(data$taxon, letters[1:3]))
  X <- model.matrix(m)
  if (!is.null(attr(X, "lpi"))) X[, attr(X, "lpi")[[2L]]] <- 0
  probability <- function(b) {
    u <- matrix(exp(drop(X[i, ] %*% b) + data$off[i]), nrow = 3L)
    as.vector(sweep(u, 2L, colSums(u), "/"))
  }
  b <- coef(m)
  D <- vapply(seq_along(b), function(j) {
    h <- 1e-5 * max(1, abs(b[j]))
    db <- numeric(length(b))
    db[j] <- h
    (probability(b + db) - probability(b - db)) / (2 * h)
  }, numeric(length(i)))

  # Each category contributes once per positive-weight sample. Including
  # all rows or weighting their variances would give a different ratio.
  J <- long_jackknife_covariance(m)
  E <- m$Ve
  w <- data$w[i]
  variance <- function(V) rowSums((D %*% V) * D)
  alpha <- function(w) sum(w * variance(J)) / sum(w * variance(E))
  rate <- alpha(w > 0)
  expect_true(abs(rate - alpha(1)) > 1e-4)
  expect_true(abs(rate - alpha(w)) > 1e-4)
  expect_numeric_equal(attr(E, "inv.learn"), rate, 1e-8)
  expect_max_error(vcov(m), J + rate * (attr(E, "Vp") - E), 1e-8)
  first <- seq(1L, length(i), by = 3L)
  C <- rbind(D[first + 1L, ] - D[first, ], D[first + 2L, ] - D[first, ])
  list(p = probability(b), rate = rate, se = sqrt(rowSums((C %*% vcov(m)) * C)))
}

for (dm in c(FALSE, TRUE)) {
  default <- fit(a, dm)
  m <- fit(a, dm, jackknife_scale = "probability")
  expect_identical(default$jackknife.scale, "coefficient")
  expect_identical(m$jackknife.scale, "probability")
  expect_identical(m$outer.info$conv, "full convergence")
  expect_max_error(coef(m), coef(default), 1e-10)
  expect_max_error(m$sp, default$sp, 1e-10)
  expect_max_error(m$NCV, default$NCV, 1e-10)
  expect_max_error(long_jackknife_covariance(m),
                   long_jackknife_covariance(default), 1e-10)
  expect_true(max(abs(vcov(m) - vcov(default))) > 1e-5)
  extra <- vcov(default, unconditional = TRUE) - vcov(default)
  expect_true(sum(diag(extra)) > 0)
  expect_max_error(vcov(m, unconditional = TRUE), vcov(m) + extra, 1e-10)

  # Hold the selected penalty fixed to isolate changes of coding and row
  # order from variation in convergence of the smoothing optimisation.
  base <- reference(m, a)
  for (data in list(scaled, changed)) {
    alt <- fit(data, dm, sp = unname(m$sp), jackknife_scale = "probability")
    check <- reference(alt, data)
    expect_max_error(check$p, base$p, 1e-7)
    expect_numeric_equal(check$rate, base$rate, 1e-7)
    expect_max_error(check$se, base$se, 1e-7)
  }
}

# The first 4096 binary samples fill a block of 8192 rows. The last
# sample alone uses the second column, scaled so that its squared
# probability derivatives equal the sum for the first 4096 samples.
scale_probability <- getFromNamespace(".ml_probability_scale", "inlaws")
id <- rep(1:4097, 2)
taxon <- rep(1:2, each = 4097)
obj <- list(family = multinomial_long(id, taxon),
            linear.predictors = rep(0, length(id)),
            prior.weights = rep(1, length(id)), Ve = diag(2))
G <- list(X = cbind(1 * (id < 4097 & taxon == 2),
                    64 * (id == 4097 & taxon == 2)), Sl = list())
J <- diag(c(3, 7))
expect_numeric_equal(scale_probability(obj, G, J), 5, 1e-12)
obj$Ve[,] <- 0
expect_error(scale_probability(obj, G, J), "probability variances")
