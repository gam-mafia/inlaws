# The two Stage 1 rare-category examples. At each occupied c site the
# tangent to cos(pi*x) supports the full grid. The c logit can recede at
# all other sites. The design has full rank, even with no penalty.
x <- seq(-1, 1, length.out = 31)
d <- data.frame(id = rep(1:31, 3), taxon = factor(rep(letters[1:3], each = 31)),
                x = x, z = cos(pi * x))
d$xb <- d$x * (d$taxon == "b")
d$xc <- d$x * (d$taxon == "c")
d$zb <- d$z * (d$taxon == "b")
d$zc <- d$z * (d$taxon == "c")
a <- list(c(7, 12, 3, 56, 44, 5, 22, 29, 40, 55, 10, 9, 31, 50, 57, 6, 9, 26,
            29, 42, 6, 14, 16, 21, 34, 6, 2, 10, 33, 34, 5),
          c(6, 18, 25, 60, 51, 5, 12, 30, 56, 60, 4, 20, 22, 25, 49, 5, 16, 15,
            40, 47, 7, 9, 30, 27, 32, 4, 9, 10, 17, 49, 3))
total <- rep(c(10, 25, 40, 65, 80), length.out = 31)
form <- y ~ taxon + xb + xc + zb + zc
mn <- multinomial_long(d$id, d$taxon)
dm <- dirmult_long(d$id, d$taxon)
for (i in 1:2) {
  rare <- numeric(31)
  rare[c(12, 19)[i]] <- i + 1
  d$y <- c(a[[i]], total - a[[i]] - rare, rare)
  expect_warning(m <- gam(form, family = mn, data = d, method = "REML"),
                 "Logit separation")
  expect_true(m$long.separated)
  expect_true(grepl("improper posterior", m$family$gratia_mh_unavailable))
  expect_warning(m <- gam(list(form, ~ z), family = dm, data = d, method = "REML"),
                 "Logit separation")
  expect_true(m$long.separated)
  expect_true(grepl("concentration", m$family$gratia_mh_unavailable))
}

# The same rare counts at an interior point of the convex hull have
# finite estimates. The check is fit-specific, including on family reuse.
d$y[d$taxon == "c"] <- 3 * (seq_along(x) == 3)
for (f in list(mn, dm)) {
  fit <- gam(if (f$nlp == 1) form else list(form, ~ z), family = f,
             data = d, method = "REML")
  expect_false(fit$long.separated)
}

# Category a occurs on the left, b on the right, and both occur at
# the origin. A positive-weight mixed group on the right breaks the tie.
# Test the whole fit, including a nonzero offset and shuffled rows.
g <- data.frame(id = rep(1:10, each = 2), taxon = factor(rep(c("a", "b"), 10)),
                x = rep(c(-4:4, 2), each = 2))
g$by_b <- as.numeric(g$taxon == "b")
g$y <- ifelse(g$x == 0 | g$id == 10, 2, 4 * ((g$x > 0) == g$by_b))
g$w <- as.numeric(g$id != 10)
g$off <- cos(g$id) * g$by_b
g <- g[c(seq(2, 20, 2), seq(19, 1, -2)), ]
family <- multinomial_long(g$id, g$taxon)
form <- y ~ taxon + I(x * by_b) + offset(off)
expect_warning(sep <- gam(form, family = family, data = g, weights = w,
                          method = "REML"), "Logit separation")
expect_true(sep$long.separated)
ok <- gam(form, family = sep$family, data = g, method = "REML")
expect_false(ok$long.separated)
expect_null(ok$family$gratia_mh_unavailable)

# Nearly coincident mixed groups are still distinct. Check the design
# before optimisation, which can struggle to resolve a near boundary.
near <- g
near$x[near$id == 10] <- 1e-10
setup <- gam(form, family = family, data = near, method = "REML", fit = FALSE)
expect_false(family$prepare.fit(setup)$long.separated)

# A curvature penalty leaves the separating linear trend free. Penalising
# its null space too prevents separation. Fixing that penalty at zero
# restores the problem, including when reusing the design.
form <- y ~ taxon + s(x, by = by_b, bs = "cr", k = 5, pc = 0)
G <- gam(form, family = family, weights = w, data = g, fit = FALSE, select = TRUE)
expect_false(gam(G = G, sp = c(1, 1), method = "REML")$long.separated)
# Direct calls preserve an explicitly positive multiplier, even if its
# log happens to match the sentinel for zero in a reused setup.
tiny <- gam(form, family = family, weights = w, data = g, select = TRUE,
            method = "REML", sp = c(1, exp(-30)))
expect_false(tiny$long.separated)
expect_warning(gam(G = G, sp = c(1, 0), method = "REML"), "Logit separation")

# With no positive-cell ties, opposite inequalities can still rule out
# any nonzero direction. Repeating the design at x = 2 supplies both
# categories at the same x in different groups.
g$y <- 4 * ((g$x > 0 & g$id != 10) == g$by_b)
form <- y ~ taxon + I(x * by_b)
expect_warning(gam(form, family = family, data = g, weights = w, method = "REML"),
               "Logit separation")
expect_false(gam(form, family = family, data = g, method = "REML")$long.separated)

# A small contrast relative to the others can still block separation,
# both as a positive-cell tie and as an opposing inequality.
separation <- getFromNamespace(".long_separation", "inlaws")
z <- matrix(c(rep(-1e10, 5), 1), ncol = 1)
expect_false(separation(qr(z), 1:5))
expect_false(separation(qr(z), 1:6))

# Only a combination of the two slopes separates. The first pair
# requires equality, and the third row must be strictly negative.
z <- rbind(c(1, -1), c(-1, 1), c(-1, -1))
expect_true(separation(qr(z), 1:3))
expect_false(separation(qr(rbind(z, 1)), 1:3))
