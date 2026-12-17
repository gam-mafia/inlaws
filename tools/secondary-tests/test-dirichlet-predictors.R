source(
  system.file(
    "tinytest",
    "helpers-compositions.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)
source(
  system.file(
    "tinytest",
    "helpers-dirichlet.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Integer likelihood weights equal row replication. Zero weights equal omission.
dat$w <- rep(c(0, 1, 2), length.out = n)
w <- gam(
  list(y ~ x, ~x, ~1),
  data = dat,
  weights = w,
  family = dirichlet(2),
  method = "REML"
)
dr <- dat[rep(seq_len(n), dat$w), ]
r <- gam(list(y ~ x, ~x, ~1), data = dr, family = dirichlet(2), method = "REML")
expect_close(unname(coef(w)), unname(coef(r)), 1e-6)
expect_close(as.numeric(logLik(w)), as.numeric(logLik(r)), 1e-7)

# One smooth enters both component logits, so the two predictions
# and their covariance depend on the same fitted coefficients.
nd <- dat[1:3, ]
shared <- gam(
  list(y ~ 1, ~1, ~1, 1 + 2 ~ s(x, k = 5) - 1),
  data = dat,
  family = dirichlet(2),
  method = "REML"
)
expect_true(all(is.finite(coef(shared))))
expect_true(all(is.finite(vcov(shared, sandwich = TRUE))))
ps <- predict(shared, newdata = nd, type = "response", se.fit = TRUE)
expect_identical(dim(ps$fit), c(3L, 3L))
expect_true(all(is.finite(ps$se.fit)))
ss <- shared$family$rd(predict(shared, nd, type = "link"), NULL, 1)
expect_identical(dim(ss), c(3L, 3L))
expect_true(max(abs(rowSums(ss) - 1)) < 1e-14)

# Missing response components remove whole rows. na.exclude restores rows.
dm <- dat
dm$y[2, 2] <- NA
dm$x[3] <- NA
bm <- gam(
  list(y ~ x, ~x, ~z),
  data = dm,
  family = dirichlet(2),
  method = "REML",
  na.action = na.exclude
)
expect_true(nrow(bm$y) == n - 2L)
expect_true(nrow(predict(bm, type = "response")) == n)
expect_true(all(is.na(predict(bm, type = "response")[2:3, ])))
