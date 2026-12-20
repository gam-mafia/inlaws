# Cauchit likelihoods can have negative curvature. With a zero weight,
# gam.fit4's ML penalty calculation can then terminate the R process.
set.seed(91)
d <- data.frame(x = runif(160, -2, 2), w = rep(c(0, 1, 1, 1), 40))
d$y <- cumulative_link(3, "cauchit", theta = 1.5)$rd(sin(2 * d$x))
form <- y ~ s(x, k = 5)
families <- list(estimated = cumulative_link(3, "cauchit"),
                 fixed = cumulative_link(3, "cauchit", theta = 1.5),
                 binary = cumulative_link(2, "cauchit"))
for (case in names(families)) {
  fam <- families[[case]]
  dat <- if (case == "binary") transform(d, y = pmin(y, 2L)) else d
  # If the guard regresses, stop inside the initializer before native code.
  fam$initialize <- as.expression(c(
    fam$initialize,
    expression(if (identical(get0("scoreType", inherits = FALSE), "ML"))
      stop("ML guard failed"))
  ))
  msg <- "cauchit.*zero weights.*Omit zero-weight rows.*REML"
  expect_error(gam(form, data = dat, weights = w, family = fam, method = "ML"),
               msg, info = case)
  G <- gam(form, data = dat, weights = w, family = fam, fit = FALSE)
  expect_error(gam(G = G, method = "ML"), msg, info = case)
}

# Zero weights are valid for REML, ordinary bam ML and other cumulative links.
f <- families$estimated
reml <- gam(form, data = d, weights = w, family = f, method = "REML")
positive <- gam(form, data = subset(d, w > 0), weights = w, family = f, method = "ML")
logit <- gam(form, data = d, weights = w, family = cumulative_link(3), method = "ML")
ordinary <- bam(form, data = d, weights = w, family = f, method = "ML", scale = 1)
expect_identical(reml$method, "REML")
for (fit in list(positive, logit, ordinary)) expect_identical(fit$method, "ML")
for (fit in list(reml, positive, logit, ordinary)) {
  expect_true(fit$converged)
  expect_true(is.finite(logLik(fit)))
}

# Binary models have no threshold increments. Zero weights must leave
# the corresponding derivative matrices empty on every cumulative link.
binary <- transform(d, y = pmin(y, 2L))
for (link in c("logit", "probit", "cloglog", "loglog", "cauchit")) {
  f <- cumulative_link(2, link)
  dd <- f$Dd(1:2, c(0, 0), f$getTheta(), c(1, 0), level = 2)
  for (field in c("Dth", "Dmuth", "Dmu2th", "Dmu3th", "EDmu2th"))
    expect_identical(dim(dd[[field]]), c(2L, 0L), info = paste(link, field))
}
fit <- gam(form, data = binary, weights = w, family = families$binary,
           method = "REML")
expect_true(fit$converged)
expect_true(is.finite(logLik(fit)))
