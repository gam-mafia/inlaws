source("helpers.R", local = TRUE)

# Give each non-reference category its own smooth with a separate penalty.
n <- 61L
x <- seq(0, 1, length.out = n)
a <- data.frame(id = rep(seq_len(n), each = 3), taxon = factor(rep(letters[1:3], n)),
                x = rep(x, each = 3), u = rep(c(0, 1, 0), n), v = rep(c(0, 0, 1), n))
form <- y ~ taxon + s(x, by = v, bs = "cr", k = 6, pc = 0.5) +
  s(x, by = u, bs = "cr", k = 6, pc = 0.5)
odds <- cbind(1, exp(-0.1 + 0.65 * cos(2 * pi * x)), exp(-0.25 + 0.8 * sin(2 * pi * x)))
for (dm in c(FALSE, TRUE)) {
  set.seed(100)
  p <- odds / rowSums(odds)
  if (dm) p[] <- rgamma(length(p), 12 * p)
  p <- p / rowSums(p)
  first <- rbinom(n, 60, p[, 1])
  second <- rbinom(n, 60 - first, p[, 2] / (p[, 2] + p[, 3]))
  a$y <- c(rbind(first, second, 60 - first - second))
  fam <- if (dm) dirmult_long else multinomial_long
  G <- gam(if (dm) list(form, ~ 1) else form, data = a, family = fam(a$id, a$taxon),
           fit = FALSE, knots = list(x = seq(0, 1, length.out = 6)))

  for (method in c("REML", "NCV", "QNCV")) {
    fit <- function(...) gam(G = G, method = method, nei = long_nei(a$id, a$taxon, ...))
    base <- if (method == "REML") gam(G = G, method = method) else fit()
    label <- paste(base$family$family, method)
    expect_identical(base$outer.info$conv, "full convergence", info = label)
    expect_length(base$sp, 2L, info = label)
    expect_true(all(is.finite(log(base$sp))), info = label)

    # Independently perturb each selected log penalty. Holding both
    # multipliers fixed makes the inner likelihood the same under REML.
    db <- vapply(1:2, function(j) {
      at <- function(h) coef(gam(G = G, sp = unname(base$sp) * exp(h * (1:2 == j)),
                                 method = "REML", control = gam.control(epsilon = 1e-12)))
      (at(0.001) - at(-0.001)) / 0.002
    }, numeric(length(coef(base))))
    expect_equal(qr(db)$rank, 2L, info = label)
    expect_max_error(base$db.drho, db, 2e-5, info = label)

    # Switching scales changes just the conditional covariance. Both
    # must preserve the entire smoothing uncertainty increment, including
    # off-diagonal terms and any covariance with log concentration.
    extra <- vcov(base, unconditional = TRUE) - vcov(base)
    expect_true(sum(diag(extra)) > 1e-6, info = label)
    expect_true(min(eigen(extra, symmetric = TRUE)$values) > -1e-9, info = label)
    if (method == "REML") next
    default <- fit(jackknife = TRUE)
    prob <- fit(jackknife = TRUE, jackknife_scale = "probability")
    for (m in list(default, prob)) {
      expect_max_error(m$sp, base$sp, 1e-7, info = label)
      expect_max_error(coef(m), coef(base), 1e-8, info = label)
      expect_max_error(attr(m$Ve, "Vp"), vcov(base), 1e-8, info = label)
      expect_max_error(vcov(m, unconditional = TRUE), vcov(m) + extra,
                       1e-8, info = label)
    }
    expect_max_error(long_jackknife_covariance(default), long_jackknife_covariance(prob),
                     1e-8, info = label)
    expect_true(max(abs(vcov(default) - vcov(prob))) > 1e-6, info = label)
  }
}
