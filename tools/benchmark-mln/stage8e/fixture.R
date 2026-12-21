# Same 54 independent compositions as in stage 8d/dispersion.R.
mixed <- function(r) {
  set.seed(2625L + r)
  n <- 54L
  J <- r + 4L
  d <- data.frame(x = sample(seq(0, 1, length.out = n)))
  sd <- 0.26
  B <- qr.Q(qr(matrix(rnorm(J * r), J))) * 0.85
  logits <- tcrossprod(matrix(rnorm(n * r), n), B) + matrix(rnorm(n * J, sd = sd), n)
  logits[, 2L] <- logits[, 2L] + sin(6 * d$x)
  totals <- sample(180:350, n)
  d$y <- t(vapply(seq_len(n), function(i)
    drop(rmultinom(1L, totals[i], exp(logits[i, ]))), integer(J)))
  f <- multinomial_logistic_normal(J - 1L, rank = r, sparse_level = if (r >= 3L) 5L)
  formulas <- multinomial_logistic_normal_formula(y ~ 1, f)
  formulas[[1L]] <- y ~ s(x, k = 4)
  list(f = f, form = formulas, data = d)
}

# Choose the same fixed anchors and offsets as gam() does at setup.
fixture <- function(label) {
  r <- as.integer(sub(".*([0-5])$", "\\1", label))
  if (startsWith(label, "large")) {
    source("tools/benchmark-mln/stage8d/community.R", local = TRUE)
    d <- high_community(r)$data
    f <- multinomial_logistic_normal(29, sigma = 0, rank = r, sparse_level = 5L)
    form <- multinomial_logistic_normal_formula(y ~ s(x, k = 4, bs = "cr"), f)
  } else {
    z <- mixed(r)
    d <- z$data
    f <- z$f
    form <- z$form
    if (startsWith(label, "product"))
      f <- multinomial_logistic_normal(r + 3L, rank = r, factor_nodes = 7L)
  }
  G <- gam(form, family = f, data = d, method = "REML", optimizer = "efs", fit = FALSE)
  # The isolated null runs use one thread, the complete fits use two.
  prep <- f$preinitialize(G)
  stopifnot(prep$family$nthreads == 1L)
  list(y = G$y, wt = G$w, offset = prep$offset, family = prep$family)
}
