source("helpers.R", local = TRUE)
source("helpers-dirmult-smoothing.R", local = TRUE)

# Vary the logit and log concentration on different covariates, with
# offsets in each predictor. Shuffle complete groups, including a zero weight.
a <- data.frame(id = seq_len(n), taxon = factor(rep(letters[1:3], each = n)),
                count = c(d$y), x = d$x, z = d$z, w = d$w, o = d$o)
a$B <- as.numeric(a$taxon == "b")
a$off <- a$o * (a$B - (a$taxon == "c")) + a$z
a <- a[sample.int(nrow(a)), ]
first <- count ~ taxon + s(x, by = B, k = 5, bs = "cr", pc = 0.5) + offset(off)
both <- list(first, ~ s(z, k = 5, bs = "cr") + offset(o / 2))
nei <- long_nei(a$id, a$taxon, jackknife = TRUE)
nd <- a[a$id <= 10L, ]
nd <- transform(nd[rev(seq_len(nrow(nd))), ], x = x / 2, z = 1 - z,
                off = off - B / 3, o = o + 0.2)

# Independently differentiate the two response transformations, retaining
# all coefficients in the Jacobian even when a predictor uses only some.
check_prediction <- function(fit, rows, training) {
  X <- predict(fit, rows, type = "lpmatrix")
  jj <- attr(X, "lpi")
  dm <- fit$family$nlp == 2L
  if (!dm) jj <- list(seq_len(ncol(X)))
  transform_beta <- function(b) {
    lp <- function(k) drop(X[, k, drop = FALSE] %*% b[k])
    z <- exp(lp(jj[[1L]]) + rows$off)
    p <- z / ave(z, rows$id, FUN = sum)
    if (!dm) return(p)
    c(p, exp(lp(jj[[2L]]) + rows$o / 2))
  }
  b <- coef(fit)
  J <- vapply(seq_along(b), function(j) {
    h <- 1e-5 * (seq_along(b) == j)
    (transform_beta(b + h) - transform_beta(b - h)) / 2e-5
  }, numeric(nrow(rows) * length(jj)))
  pred <- if (dm) predict_dirmult_long else predict_multinomial_long
  get_prediction <- function(...) {
    if (training) pred(fit, ...) else pred(fit, rows, rows$id, rows$taxon, ...)
  }
  default <- get_prediction(se.fit = TRUE)
  expect_identical(default, get_prediction(se.fit = TRUE, unconditional = FALSE))
  expect_scaled_equal(default$fit, transform_beta(b), 1e-9)
  updated <- get_prediction(se.fit = TRUE, unconditional = TRUE)
  expect_identical(updated$fit, default$fit)
  expect_identical(get_prediction(unconditional = TRUE), default$fit)
  change <- as.matrix(updated$se.fit - default$se.fit)
  expect_true(all(apply(abs(change), 2L, max) > 1e-7))
  for (uc in c(FALSE, TRUE)) {
    V <- vcov(fit, unconditional = uc)
    target <- sqrt(rowSums((J %*% V) * J))
    actual <- if (uc) updated$se.fit else default$se.fit
    expect_scaled_equal(actual, target, 1e-7)
  }
}

for (dm in c(FALSE, TRUE)) {
  f <- if (dm) dirmult_long(a$id, a$taxon) else multinomial_long(a$id, a$taxon)
  fit <- gam(if (dm) both else first, data = a, weights = w, family = f,
             method = "NCV", nei = nei)
  expect_true(!is.null(fit$Vc))
  check_prediction(fit, a, TRUE)
  check_prediction(fit, nd, FALSE)

  # As in predict.gam(), warn and fall back when the fit has no Vc.
  pred <- if (dm) predict_dirmult_long else predict_multinomial_long
  fit$Vc <- NULL
  expect_warning(pred(fit, se.fit = TRUE, unconditional = TRUE), "covariance")
  fallback <- suppressWarnings(pred(fit, se.fit = TRUE, unconditional = TRUE))
  expect_identical(fallback, pred(fit, se.fit = TRUE))
  expect_silent(pred(fit, unconditional = TRUE))
  expect_error(pred(fit, se.fit = TRUE, unconditional = NA), "unconditional")
}

# The same covariance choice applies without the jackknife.
ordinary <- gam(first, data = a, weights = w, family = multinomial_long(a$id, a$taxon),
                method = "REML")
check_prediction(ordinary, nd, FALSE)
