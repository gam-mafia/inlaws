# Run Rscript --vanilla tools/multinomial-rr.R from the inlaws checkout.
# Append --large to include 30 and 70 categories. Only this experiment
# requires bsides. Set BSIDES_PATH to point to a different source tree.
library("mgcv")
pkgload::load_all(".", export_all = FALSE)
pkgload::load_all(Sys.getenv("BSIDES_PATH", "~/work/git/bsides"), export_all = FALSE)

# Both models estimate the scores and their penalty multipliers. The loading
# directions and temporal correlation are fixed throughout. Each row of L
# gives the two loadings for one category relative to the first.
compare_rr <- function(L, intercept, n, seed, large = FALSE) {
  if (!is.null(seed)) set.seed(seed)
  K <- nrow(L)
  J <- K + 1L
  wide <- data.frame(time_id = factor(seq_len(n)), layer = factor(seq_len(n)))
  R <- 0.75 ^ abs(outer(seq_len(n), seq_len(n), "-"))
  Q <- chol2inv(chol(R))
  dimnames(Q) <- list(levels(wide$time_id), levels(wide$time_id))
  scores <- cbind(0.8 * t(chol(R)) %*% rnorm(n), 0.5 * rnorm(n))
  eta <- sweep(tcrossprod(scores, L), 2L, intercept, "+")
  odds <- cbind(other = 1, exp(eta))
  size <- if (large) 200L else 120L
  wide$y <- t(vapply(seq_len(n), function(i) {
    drop(rmultinom(1L, size = size + i, prob = odds[i, ]))
  }, integer(J)))
  stopifnot(all(colSums(wide$y) > 0))

  # One count vector per layer. Add two score formulae after K intercepts.
  # At larger K, EFS avoids the third and fourth derivative arrays. Tighten
  # its stopping tolerance to compare with the long fit using BFGS.
  fit_wide <- function(lambda = c(-1, -1)) {
    forms <- c(list(y ~ 1), rep(list(~ 1), K - 1L), list(
      ~ 0 + s(time_id, bs = "rr", sp = lambda[1], xt = list(design = ~ 1, precision = Q)),
      ~ 0 + s(layer, bs = "rr", sp = lambda[2], xt = list(design = ~ 1))))
    opt <- if (large && all(lambda < 0)) "efs" else c("outer", "bfgs")
    mgcv::gam(forms, data = wide, method = "REML", optimizer = opt,
              family = inlaws::multinomial(K = K, loadings = L),
              control = gam.control(epsilon = 1e-10, efs.tol = 1e-9), na.action = na.fail)
  }
  g <- fit_wide()

  # One row per category within a layer. Give the reference zero loadings.
  # The long family drops the common intercept. Treatment contrasts leave
  # the first taxon as reference for the other category intercepts.
  taxa <- colnames(wide$y)
  d <- wide[rep(seq_len(n), each = J), c("time_id", "layer")]
  d$taxon <- factor(rep(taxa, times = n), levels = taxa)
  d$y <- c(t(wide$y))
  full <- rbind(other = c(0, 0), L)
  A <- full[, "time", drop = FALSE]
  B <- full[, "layer", drop = FALSE]
  g_long <- mgcv::gam(
    y ~ taxon +
      s(taxon, time_id, bs = "rr", xt = list(loadings = A, precision = Q)) +
      s(taxon, layer, bs = "rr", xt = list(loadings = B)),
    family = inlaws::multinomial_long(group = d$layer, category = d$taxon),
    data = d, method = "REML", optimizer = c("outer", "bfgs"), na.action = na.fail
  )

  # A third fit using exactly the long fit's smoothing parameters isolates
  # agreement of the likelihoods from the choice of outer optimiser.
  matched <- fit_wide(unname(g_long$sp))
  p <- predict(g, type = "response")
  p_matched <- predict(matched, type = "response")
  p_long <- matrix(inlaws::predict_multinomial_long(g_long), nrow = n, byrow = TRUE)
  log_mass <- function(prob) sum(vapply(seq_len(n), function(i) {
    dmultinom(wide$y[i, ], prob = prob[i, ], log = TRUE)
  }, numeric(1)))
  stopifnot(g$outer.info$conv == "full convergence",
            g_long$outer.info$conv == "full convergence",
            identical(dim(p), c(n, J)), max(abs(rowSums(p) - 1)) < 1e-8,
            max(abs(rowSums(p_long) - 1)) < 1e-8,
            abs(log_mass(p) - as.numeric(logLik(g))) < 1e-6,
            abs(log_mass(p_long) - as.numeric(logLik(g_long))) < 1e-6,
            max(abs(p_matched - p_long)) < 1e-5)
  data.frame(samples = n, categories = J, zeros = mean(wide$y == 0),
             max_probability_difference = max(abs(p - p_long)),
             matched_difference = max(abs(p_matched - p_long)),
             max_log_sp_difference = max(abs(log(g$sp / g_long$sp))),
             REML_difference = abs(as.numeric(g$gcv.ubre - g_long$gcv.ubre)))
}

L <- cbind(time = c(1, 0.4, -0.9), layer = c(0.2, -0.8, 0.7))
rownames(L) <- c("a", "b", "c")
print(compare_rr(L, c(-0.2, 0.4, -0.5), 24L, 2027L))
if ("--large" %in% commandArgs(trailingOnly = TRUE)) {
  for (J in c(30L, 70L)) {
    set.seed(2027L + J)
    L <- cbind(time = runif(J - 1L, -1, 1), layer = runif(J - 1L, -1, 1))
    rownames(L) <- paste0("taxon", seq_len(J - 1L))
    print(compare_rr(L, seq(0, -6, length.out = J - 1L), 109L, NULL,
                     large = TRUE))
  }
}
