source("helpers-gpoisson.R", local = TRUE)

saturated <- getFromNamespace(".gpoisson_saturated", "inlaws")

# Check all fitted derivatives by differencing lower-order analytic quantities.
# The first derivative checks instead difference the independent likelihood.
y <- c(0, 1, 2, 7, 40)
mu <- c(0.2, 0.7, 4, 9, 32)
w <- c(0.5, 2, 1, 0, 1.5)
for (phi in c(1 + 1e-5, 1.5, 5, 30)) {
  t <- log(phi - 1)
  fam <- gpoisson(phi)
  h <- 1e-5
  d <- fam$Dd(y, mu, t, w, 2)
  mp <- fam$Dd(y, mu + h, t, w, 2)
  mm <- fam$Dd(y, mu - h, t, w, 2)
  tp <- fam$Dd(y, mu, t + h, w, 2)
  tm <- fam$Dd(y, mu, t - h, w, 2)
  expect_gp_equal(d$EDmu2, 2 * w / (sqrt(phi) * mu), info = paste("phi", phi))
  expect_gp_equal(
    d$EDmu2th,
    (tp$EDmu2 - tm$EDmu2) / (2 * h),
    2e-6,
    info = paste("phi", phi)
  )
  expect_true(d$Dmu2[1] == 0, info = paste("phi", phi))
  expect_true(d$EDmu2[1] > 0, info = paste("phi", phi))
  expect_gp_equal(
    d$Dmu,
    -2 * w * (ll(y, mu + h, t) - ll(y, mu - h, t)) / (2 * h),
    2e-6,
    info = paste("phi", phi)
  )
  expect_gp_equal(
    d$Dth,
    (fam$dev.resids(y, mu, w, t + h) - fam$dev.resids(y, mu, w, t - h)) /
      (2 * h),
    2e-6,
    info = paste("phi", phi)
  )
  for (pair in list(c("Dmu2", "Dmu"), c("Dmu3", "Dmu2"), c("Dmu4", "Dmu3"))) {
    expect_gp_equal(
      d[[pair[1]]],
      (mp[[pair[2]]] - mm[[pair[2]]]) / (2 * h),
      2e-6,
      info = paste("phi", phi, "pair", paste(pair, collapse = ","))
    )
  }
  for (pair in list(
    c("Dth2", "Dth"),
    c("Dmuth", "Dmu"),
    c("Dmu2th", "Dmu2"),
    c("Dmu3th", "Dmu3"),
    c("Dmuth2", "Dmuth"),
    c("Dmu2th2", "Dmu2th")
  )) {
    expect_gp_equal(
      d[[pair[1]]],
      (tp[[pair[2]]] - tm[[pair[2]]]) / (2 * h),
      2e-6,
      info = paste("phi", phi, "pair", paste(pair, collapse = ","))
    )
  }
  sat <- saturated(y, t)
  sp <- saturated(y, t + h)
  sm <- saturated(y, t - h)
  expect_gp_equal(
    sat[, 2],
    (sp[, 1] - sm[, 1]) / (2 * h),
    2e-6,
    info = paste("phi", phi)
  )
  expect_gp_equal(
    sat[, 3],
    (sp[, 2] - sm[, 2]) / (2 * h),
    2e-6,
    info = paste("phi", phi)
  )
  for (i in which(y > 0)) {
    opt <- optimize(
      function(eta) ll(y[i], exp(eta), t),
      c(-20, 20),
      maximum = TRUE
    )
    expect_gp_equal(
      sat[i, 1],
      opt$objective,
      1e-7,
      info = paste("phi", phi, "i", i)
    )
  }
  ls <- fam$ls(y, w, t, 1)
  expect_gp_equal(ls$ls, sum(w * sat[, 1]), info = paste("phi", phi))
  expect_gp_equal(ls$lsth1, sum(w * sat[, 2]), info = paste("phi", phi))
  expect_gp_equal(ls$lsth2, sum(w * sat[, 3]), info = paste("phi", phi))
  # Zero-weight observations must not produce 0*Inf or 0*NaN.
  badmu <- mu
  badmu[w == 0] <- Inf
  expect_gp_equal(
    fam$dev.resids(y, badmu, w),
    fam$dev.resids(y, mu, w),
    info = paste("phi", phi)
  )
  expect_true(
    all(vapply(
      fam$Dd(y, badmu, t, w, 2),
      function(x) all(is.finite(x)),
      logical(1)
    )),
    info = paste("phi", phi)
  )
}
