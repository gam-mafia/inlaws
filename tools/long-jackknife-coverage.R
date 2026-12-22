# Run from the Inlaws checkout with Rscript --vanilla tools/long-jackknife-coverage.R 50
# The optional argument gives the number of independent data sets per setting.
# This pilot compares corrections at a fixed penalty. It does not choose one.
library("mgcv")
pkgload::load_all(".", export_all = FALSE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L || (length(args) && !grepl("^[1-9][0-9]*$", args)))
  stop("Supply a positive integer number of replicates")
reps <- if (length(args)) as.integer(args) else 50L

# Give category c a smooth log ratio relative to a, in the fitted spline
# space. Hold the covariates, knots and smoothing parameter fixed so all
# codings target the same two probability differences at the same sites.
n <- 61L
total <- 60L
lambda <- 100
x <- seq(0, 1, length.out = n)
knots <- seq(0, 1, length.out = 6L)
signal <- splinefun(knots, sin(2 * pi * knots), method = "natural")(x)
odds <- cbind(a = 1, b = exp(-0.1), c = exp(-0.25 + 0.8 * signal))
truth <- odds / rowSums(odds)
target <- truth[, 2:3] - truth[, 1]
d <- data.frame(id = rep(seq_len(n), each = 3L), x = rep(x, each = 3L),
                taxon = factor(rep(colnames(truth), n)))
d$v <- as.numeric(d$taxon == "c")

simulate_counts <- function(extra) {
  p <- truth
  if (extra) {
    # Give b extra variation, keeping the conditional split of a and c
    # unchanged. The mean probability vector is exactly truth in both cases.
    b <- rbeta(n, 1.5 * p[, 2], 1.5 * (1 - p[, 2]))
    p[, c(1, 3)] <- p[, c(1, 3)] * (1 - b) / (1 - p[, 2])
    p[, 2] <- b
  }
  as.vector(vapply(seq_len(n), function(i)
    drop(rmultinom(1L, total, p[i, ])), integer(3L)))
}

variances <- function(D, V) rowSums((D %*% V) * D)

fit <- function(y, coding) {
  data <- d
  data$y <- y
  if (coding == "ref_b") data$taxon <- relevel(data$taxon, "b")
  data$u <- as.numeric(data$taxon == levels(data$taxon)[2L])
  if (coding == "scaled") data$u <- data$u / 100
  model <- gam(y ~ u + v + s(x, by = v, bs = "cr", k = 6, pc = 0.5),
               data = data, family = multinomial_long(data$id, data$taxon),
               knots = list(x = knots), method = "NCV", sp = lambda,
               nei = long_nei(data$id, data$taxon, jackknife = TRUE))
  if (isFALSE(model$converged) || length(model$warn) || any(!is.finite(coef(model))))
    stop("Unsuccessful fit under coding ", coding)

  # D is the derivative of every fitted probability. The experimental
  # multiplier compares tr(D V D') in the two covariances. Its value
  # depends on the prediction sites but is invariant to changes of basis.
  p <- predict_multinomial_long(model)
  X <- predict(model, type = "lpmatrix")
  D <- p * (X - rowsum(p * X, data$id)[data$id, ])
  raw <- long_jackknife_covariance(model)
  alpha <- sum(variances(D, raw)) / sum(variances(D, model$Ve))
  bias <- attr(model$Ve, "Vp") - model$Ve
  V <- list(raw = raw, current = vcov(model), probability = raw + alpha * bias)

  # Row order within a site remains a, b, c even when b is the reference.
  a <- which(data$taxon == "a")
  C <- rbind(D[a + 1, ] - D[a, ], D[a + 2, ] - D[a, ])
  estimate <- c(p[a + 1] - p[a], p[a + 2] - p[a])
  se <- vapply(V, function(v) sqrt(variances(C, v)), numeric(2L * n))
  if (any(!is.finite(c(p, se)))) stop("Non-finite probability or standard error")
  list(p = p, se = se, error = estimate - as.vector(target))
}

codings <- c("ref_a", "scaled", "ref_b")
compare <- function(y) {
  fits <- lapply(codings, function(coding) fit(y, coding))
  reference <- fits[[1L]]
  do.call(rbind, lapply(seq_along(fits), function(i) {
    f <- fits[[i]]
    half <- qnorm(0.975) * f$se
    do.call(rbind, lapply(1:2, function(j) {
      rows <- seq_len(n) + (j - 1L) * n
      h <- half[rows, ]
      change <- abs(f$se[rows, ] - reference$se[rows, ])
      data.frame(coding = codings[i], contrast = c("b-a", "c-a")[j],
                 method = colnames(h), coverage = colMeans(abs(f$error[rows]) <= h),
                 width = colMeans(2 * h), max_dp = max(abs(f$p - reference$p)),
                 max_dse = apply(change, 2L, max))
    }))
  }))
}

# Each replicate contributes one fraction of sites covered by pointwise
# 95% intervals. Estimate its Monte Carlo error across independent data sets.
# Keep all comparisons paired, recording any replicate with a failed coding.
run <- function(extra) {
  set.seed(202701L + as.integer(extra))
  results <- lapply(seq_len(reps), function(i)
    tryCatch(compare(simulate_counts(extra)), error = identity, warning = identity))
  failed <- vapply(results, inherits, logical(1), "condition")
  cat(if (extra) "Extra variation in b" else "Multinomial", "\n")
  cat(sum(!failed), "of", reps, "replicates retained\n")
  if (any(failed)) print(table(vapply(results[failed], conditionMessage, character(1))))
  if (all(failed)) stop("No complete replicates")
  z <- do.call(rbind, results[!failed])
  groups <- split(z, z[c("coding", "contrast", "method")])
  summary <- do.call(rbind, lapply(groups, function(g)
    data.frame(g[1, c("coding", "contrast", "method")],
               coverage = mean(g$coverage), mcse = sd(g$coverage) / sqrt(nrow(g)),
               width = mean(g$width), max_dp = max(g$max_dp), max_dse = max(g$max_dse))))
  cat("Maximum absolute changes in probabilities and SEs are relative to ref_a.\n")
  print(summary, row.names = FALSE, digits = 4)
}
run(FALSE)
run(TRUE)
