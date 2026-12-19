# One prediction per row, deleting that row and its next neighbour. This
# selects the residual-ratio correction in gam.outer, unlike ordinary LOO.
set.seed(42)
n <- 120L
i <- seq_len(n)
dat <- data.frame(x = runif(n), z = runif(n))
dat$off <- 0.4 * dat$x
dat$y <- rnbinom(n, mu = exp(1 + sin(2 * pi * dat$x) + dat$off), size = 3)
nei <- list(a = as.vector(rbind(i, c(i[-1], 1L))), ma = 2L * i, d = i, md = i)
expect_error(
  gam(list(y ~ s(x, k = 5) + offset(off), ~ z), family = nbls(),
      data = dat, method = "NCV", nei = nei),
  "nei$jackknife = FALSE", fixed = TRUE
)

# Reusing a setup bypasses presetup. Let mgcv supply d and md and put
# the offset in the size predictor alone.
setup <- gam(list(y ~ s(x, k = 5), ~ z + offset(off)),
             family = nbls(), data = dat, fit = FALSE)
expect_error(
  gam(G = setup, method = "QNCV", nei = nei[c("a", "ma")]),
  "nonzero offsets", fixed = TRUE
)
if (packageVersion("mgcv") >= "1.9.5") {
  dat$time <- rweibull(n, 2, exp(0.5 + dat$x + dat$off))
  expect_error(
    gam(time ~ s(x, k = 5) + offset(off), family = weibull(),
        data = dat, method = "NCV", nei = nei),
    "nonzero offsets", fixed = TRUE
  )
}

# Check the boundaries of the guard independently of optimization.
nb_family <- nbls()
check <- function(nei, offset = list(NULL, dat$off), family = nb_family) {
  family$check.jackknife(nei, offset, n, family)
}
nei$jackknife <- -1
expect_null(check(nei, list(numeric(n), NULL)))

# Names alone can change the covariance without changing the deletion
# score. Exercise both the grouped and ordinary leave-one-out branches.
for (field in c("a", "d")) {
  named <- if (field == "a") list(a = i, ma = i, d = i, md = i) else nei
  names(named[[field]]) <- paste0("row", i)
  named$jackknife <- NULL
  expect_error(gam(G = setup, method = "NCV", nei = named), "unname", info = field)
  expect_error(gam(list(y ~ s(x, k = 5), ~ 1), family = nbls(), data = dat,
                   method = "QNCV", nei = named), "unname", info = field)
  named$jackknife <- FALSE
  expect_null(check(named))
}
permuted <- nei
permuted$d <- rev(i)
expect_error(check(permuted, NULL), "in data order")
permuted$jackknife <- FALSE
expect_null(check(permuted))
partial <- lapply(nei[c("a", "ma", "d", "md")], function(x) head(x, length(x) / 2L))
partial$jackknife <- -1
expect_null(check(partial))
partial$jackknife <- TRUE
expect_error(check(partial), "one prediction per row")
# mgcv distinguishes the logical TRUE (direct jackknife) from numeric 1.
nei$jackknife <- TRUE
expect_null(check(nei))
nei$jackknife <- 1
expect_error(check(nei), "nonzero offsets")

# The automatic correction needs deviance residuals even with no offset.
# Fail before any deletion update, including when gam() expands d and md.
dat$p <- rbeta(n, 3, 5)
dat$response <- rexp(n)
for (family in list(dirichlet(), egpdlss(), bgevlss(), extended_beta())) {
  form <- switch(family$family,
    dirichlet = list(cbind(p, 1 - p) ~ s(x, k = 5), ~ 1),
    extended_beta = list(p ~ s(x, k = 5), ~ 1, ~ 1),
    list(response ~ s(x, k = 5), ~ 1, ~ 1)
  )
  family$ncv <- function(...) stop("unexpected deletion update")
  for (method in c("NCV", "QNCV")) {
    groups <- if (method == "NCV") nei[c("a", "ma", "d", "md")] else nei[c("a", "ma")]
    expect_error(
      gam(form, family = family, data = dat, method = method, nei = groups),
      "deviance residuals.*nei\\$jackknife = FALSE", info = paste(family$family, method)
    )
  }
}

# Reusing G skips family-specific presetup restrictions. Test the shared
# check with numeric 1, which mgcv treats differently from logical TRUE.
loo <- list(a = i, ma = i, d = i, md = i, jackknife = -1)
blocks <- list(a = i, ma = 2L * seq_len(n / 2L), d = i,
               md = 2L * seq_len(n / 2L), jackknife = -1)
for (family in list(dirichlet(), egpdlss(), bgevlss(), extended_beta(),
                    mvt(), logistic_normal())) {
  expect_error(check(nei, NULL, family), "deviance residuals", info = family$family)
  expect_null(check(modifyList(nei, list(jackknife = FALSE)), NULL, family))
  expect_null(check(loo, NULL, family))
  expect_null(check(blocks, NULL, family))
}
