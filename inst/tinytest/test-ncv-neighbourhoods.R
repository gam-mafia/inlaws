source("helpers.R", local = TRUE)
source("helpers-ncv-neighbourhoods.R", local = TRUE)

# Neighbourhoods after missing-row omission -------------------------------

# a and d identify the rows to delete and predict. ma and md mark where
# each group ends. Work with groups of row numbers directly to avoid using
# the same cumulative-boundary arithmetic as mgcv's nanei().
expected_neighbours <- function(neighbours, omit, n) {
  groups <- function(rows, ends) {
    group <- rep(seq_along(ends), diff(c(0L, ends)))
    lapply(split(rows, group), function(x) x[!x %in% omit])
  }
  deleted <- groups(neighbours$a, neighbours$ma)
  predicted <- groups(neighbours$d, neighbours$md)

  # If either side becomes empty, discard the pair. Renumber the remaining
  # rows in model-frame order while keeping duplicates in each group.
  keep <- lengths(deleted) > 0L & lengths(predicted) > 0L
  deleted <- deleted[keep]
  predicted <- predicted[keep]
  rows <- setdiff(seq_len(n), omit)
  list(
    a = match(unlist(deleted, use.names = FALSE), rows),
    ma = cumsum(lengths(deleted)),
    d = match(unlist(predicted, use.names = FALSE), rows),
    md = cumsum(lengths(predicted))
  )
}

# The row numbers may be stored as integers or doubles and carry names.
indices <- function(neighbours) {
  lapply(neighbours[c("a", "ma", "d", "md")], as.numeric)
}

cases <- list(
  both = list(a = 1:6, ma = c(3, 6), d = 1:6, md = c(3, 6)),
  deletion = list(a = 1:6, ma = c(3, 6), d = c(4, 6), md = 1:2),
  prediction = list(a = c(4, 6), ma = 1:2, d = c(3, 2, 3, 5), md = c(3, 4)),
  neither = list(a = c(4, 6), ma = 1:2, d = c(6, 4, 6), md = c(1, 3)),
  whole = list(a = 1:6, ma = c(1, 3, 6), d = 1:6, md = c(1, 3, 6)),
  separate = list(
    a = c(1, 2, 3, 1, 2, 3, 8, 10), ma = c(3, 6, 8),
    d = c(3, 3, 2, 9, 8, 9, 10), md = c(3, 4, 7)
  ),
  cascade = list(
    a = c(2, 1, 3, 6, 7), ma = c(1, 3, 5),
    d = c(8, 2, 9, 9), md = c(1, 2, 4)
  ),
  mixed = list(
    a = 1:9, ma = c(1, 4, 9),
    d = c(9, 1, 2, 3, 8, 7), md = c(1, 4, 6)
  )
)

# Check the reference by hand for row 2 appearing in both index sets,
# just one of them, or neither. Later row numbers always shift down by one.
examples <- list(
  both = list(a = 1:5, ma = c(2, 5), d = 1:5, md = c(2, 5)),
  deletion = list(a = 1:5, ma = c(2, 5), d = c(3, 5), md = 1:2),
  prediction = list(a = c(3, 5), ma = 1:2, d = c(2, 2, 4), md = c(2, 3)),
  neither = list(a = c(3, 5), ma = 1:2, d = c(5, 3, 5), md = c(1, 3))
)
for (name in names(examples)) {
  n <- if (name == "both") 6L else 12L
  expected <- expected_neighbours(cases[[name]], 2L, n)
  expect_identical(indices(expected), indices(examples[[name]]), info = name)
}

# A linear beta mean and constant precision suffice to exercise gam()'s
# model-frame handling. Record the neighbourhoods passed to the family
# hook before fitting, including cases with empty or partly deleted groups.
nanei <- getFromNamespace("nanei", "mgcv")
guard <- getFromNamespace(".inlaws_check_ncv_nei", "inlaws")
version <- packageDescription("mgcv", fields = "Version")
for (name in names(cases)) {
  omit <- switch(name, whole = 1L, mixed = c(1L, 3L), 2L)
  neighbours <- cases[[name]]
  expected <- expected_neighbours(neighbours, omit, 12L)
  adjusted <- nanei(neighbours, omit)
  dat <- data.frame(y = seq(0.1, 0.9, length.out = 12L), x = 1:12)
  dat$x[omit] <- NA
  seen <- NULL
  omitted <- NULL
  family <- betals()
  family$check.nei <- function(nei, missing, n) {
    seen <<- nei
    omitted <<- missing
    guard(nei, missing, n)
  }
  result <- tryCatch(
    gam(
      list(y ~ x, ~ 1), data = dat, family = family,
      method = "NCV", nei = neighbours, fit = FALSE
    ),
    error = identity
  )
  expect_identical(indices(seen), indices(adjusted), info = name)
  expect_identical(as.integer(omitted), omit, info = name)

  # Inspect the actual preprocessing result. If it is inconsistent, the
  # guard must explain how to rebuild groups on the complete cases.
  if (identical(indices(adjusted), indices(expected))) {
    expect_inherits(result, "gam.prefit", info = name)
    expect_identical(indices(seen), indices(expected), info = name)
  } else {
    expect_inherits(result, "error", info = name)
    for (part in c(
      paste("installed mgcv", version),
      "neighbourhood preprocessing",
      "response, predictor",
      "offset and weight",
      "resulting data's row indices"
    )) {
      expect_error(stop(result), part, fixed = TRUE, info = paste(name, part))
    }
  }
}

# Family construction and existing presetup code -------------------------

# Each constructor installs the guard once. Calling the installer again
# must leave the original presetup expression unchanged.
install_guard <- getFromNamespace(".inlaws_ncv_family", "inlaws")
constructors <- list(
  betals, betabinomial, cgammals, clognormalls, log_logisticls, cmpls,
  pigls, gen_gammalss, cgen_gammalss, scatlss, dirichlet, zinb, zanb,
  egpdlss, weibulls
)
for (constructor in constructors) {
  family <- constructor()
  expect_identical(family$check.nei, guard, info = family$family)
  expect_identical(
    install_guard(family)$presetup, family$presetup, info = family$family
  )
}

# Simulate a family with its own presetup expression. It must still run
# exactly once after the guard when no neighbourhoods are supplied.
family <- betals()
family$check.nei <- NULL
family$presetup <- expression(runs <- runs + 1L)
family <- install_guard(family)
nei <- NULL
mf <- data.frame(y = 1:3)
runs <- 0L
eval(family$presetup)
expect_identical(runs, 1L)

# Complete data and abbreviated neighbourhoods ---------------------------

# With a trailing prediction, mgcv can return an apparently converged
# fit whose last held-out linear predictor contains only the offset.
dat <- beta_neighbourhood_data()
n <- nrow(dat)
i <- seq_len(n)
short <- singleton_neighbours(n - 1L)
trailing <- c(short, list(jackknife = FALSE))
trailing$d <- i
prefit <- function(groups) {
  gam(beta_model, data = dat, family = betals(), method = "NCV",
      nei = groups, fit = FALSE)
}
bad <- list(
  prediction = trailing, deletion = modifyList(short, list(a = i)),
  groups = modifyList(short, list(d = i, md = i)),
  missing_end = short[c("a", "ma", "d")],
  boundary = modifyList(short, list(ma = c(1L, 1L, 3:(n - 1L)))),
  fraction = modifyList(short, list(d = short$d + 0.5)),
  missing = modifyList(short, list(a = c(NA, short$a[-1L]))),
  zero = modifyList(short, list(d = short$d - 1L)),
  beyond = modifyList(short, list(a = short$a + 2L)),
  implicit = short[c("a", "ma")]
)
for (name in names(bad)) {
  expect_error(prefit(bad[[name]]), "Invalid NCV/QNCV neighbourhoods",
               fixed = TRUE, info = name)
}
expect_error(
  gam(beta_model, data = dat, family = betals(), method = "REML",
      subset = -1L, nei = singleton_neighbours(n), fit = FALSE),
  "integer row indices", fixed = TRUE
)

# Missing a or ma means leave-one-out. With one deletion group per row,
# mgcv can supply d and md in row order.
pairs <- list(a = as.vector(rbind(i, c(i[-1L], 1L))), ma = 2L * i)
for (groups in list(list(jackknife = FALSE), list(a = i), list(ma = i), pairs)) {
  expect_inherits(prefit(groups), "gam.prefit")
}

# These families restrict the direct jackknife to leave-one-out. Match
# the explicit prediction groups when mgcv supplies the rows implicitly.
for (family in list(mvt(), logistic_normal())) {
  form <- c(list(cbind(y, 1 - y) ~ x), rep(list(~ 1), family$nlp - 1L))
  setup_grouped <- function(groups) {
    gam(form, data = dat, family = family, method = "NCV",
        nei = c(groups, list(jackknife = TRUE)), fit = FALSE)
  }
  expect_inherits(setup_grouped(list(ma = i)), "gam.prefit")
  expect_inherits(setup_grouped(list(a = i, ma = i)), "gam.prefit")
  reversed <- list(a = rev(i), ma = i)
  expect_error(setup_grouped(reversed), "grouped NCV")
  expect_error(setup_grouped(c(reversed, list(d = i, md = i))), "grouped NCV")
}

# Reusing G bypasses presetup. Stop before any numerical deletion update
# even if the guard regresses and mgcv accepts an incomplete last group.
setup <- prefit(NULL)
setup$family$ncv <- function(...) stop("unexpected deletion update")
for (groups in list(trailing, bad$deletion)) {
  expect_error(gam(G = setup, method = "NCV", nei = groups),
               "cumulative group boundaries", fixed = TRUE)
}

# Extended families also reach initialize without the general-family
# setup check. Use a valid set of deletion groups with an extra prediction.
if (packageVersion("mgcv") >= "1.9.5") {
  family <- weibull()
  family$initialize <- as.expression(c(family$initialize, expression(
    if (exists("scoreType", inherits = FALSE) && identical(scoreType, "NCV"))
      stop("unexpected deletion update")
  )))
  expect_error(
    gam(y ~ s(x, k = 4), family = family, data = dat,
        method = "NCV", nei = trailing),
    "cumulative group boundaries", fixed = TRUE
  )
}

# Beta regression with missing predictors, offsets and weights ------------

check_beta_omissions(dat, "NCV")

# Predict row 5 twice after deleting 4:6. The second group predicts two
# rows and each of the others predicts one, so ma and md differ.
separate <- list(
  a = c(4:6, 10:12, 4:6, 19:21), ma = c(3, 6, 9, 12),
  d = c(5, 11, 12, 5, 20), md = c(1, 3, 4, 5),
  jackknife = FALSE
)
repeated <- gam(
  beta_model, data = dat, family = betals(), method = "NCV", nei = separate
)
check_neighbourhood_fit(repeated, "NCV", "repeated predictions")

# A precomputed model frame has already omitted row 2. New neighbourhoods
# refer to its retained rows and must not be adjusted a second time.
incomplete <- dat
incomplete$x[2] <- NA
setup <- gam(beta_model, data = incomplete, family = betals(), fit = FALSE)
reused <- gam(
  G = setup, method = "NCV", nei = singleton_neighbours(nrow(setup$mf))
)
check_neighbourhood_fit(reused, "NCV", "reuse after omission")

# Excluding the missing row via subset leaves all 29 groups intact.
subset_fit <- gam(
  beta_model, data = incomplete, weights = w, family = betals(),
  subset = 4:90, method = "NCV", nei = grouped_neighbours(87L)
)
check_neighbourhood_fit(subset_fit, "NCV", "missing row outside subset")

# After subsetting, remove rows with a missing predictor, offset or weight
# before constructing the new groups. All indices must be subset-relative.
selected <- dat[3:62, ]
selected$x[2] <- NA
selected$b[5] <- NA
selected$w[8] <- NA
clean <- selected[complete.cases(selected), ]
filtered <- gam(
  beta_model, data = clean, weights = w, family = betals(),
  method = "NCV", nei = grouped_neighbours(nrow(clean))
)
check_neighbourhood_fit(filtered, "NCV", "filtered subset")

# The neighbourhood guard must preserve the beta family's QNCV error.
expect_error(
  gam(beta_model, data = dat, family = betals(), method = "QNCV"),
  "supports NCV but not QNCV",
  fixed = TRUE
)
