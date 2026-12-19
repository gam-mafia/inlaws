# Offset arguments must be rejected during setup, including when a formula
# already specifies an offset. Check each constructor before response-specific
# preprocessing, so these checks need no likelihood evaluations.
d <- data.frame(y = 1:12, x = seq_len(12) / 12, a = seq(-0.2, 0.2, length.out = 12))
d$zero <- 0
message_part <- "Specify offsets using offset() in the appropriate formula."
source("helpers-general-families.R", local = TRUE)
for (fam in families) {
  # hurdle_cumulative() supplies the gap formulas itself.
  nr <- if (fam$family == "hurdle_cumulative") 2L else fam$nlp
  formulas <- c(list(y ~ x + offset(a)), rep(list(~ 1), nr - 1L))
  label <- paste(fam$family, nr)
  expect_error(
    gam(formulas, family = fam, data = d, offset = zero, fit = FALSE),
    message_part, fixed = TRUE, info = label
  )
  setup <- gam(formulas, family = fam, data = d, offset = NULL, fit = FALSE)
  expect_equal(setup$offset[[1L]], d$a, info = label)

  # A bare formula still uses mgcv's usual additive offset handling.
  if (nr == 1L) {
    single <- gam(formulas[[1L]], family = fam, data = d, offset = x, fit = FALSE)
    expect_equal(single$offset, d$a + d$x, info = label)
  }
}

# A separate nonconstant offset used to disappear silently during fitting.
expect_error(
  gam(list(y ~ x, ~ 1), family = nbls(), data = d, offset = a, method = "REML"),
  message_part, fixed = TRUE
)

# A literal column name can coincide with model.frame()'s offset label.
d[["(offset)"]] <- d$x
named <- list(y ~ `(offset)`, ~ 1)
expect_inherits(gam(named, family = nbls(), data = d, fit = FALSE), "gam.prefit")
expect_error(
  gam(named, family = nbls(), data = d, offset = a, fit = FALSE),
  message_part, fixed = TRUE
)

# A wrapper can explicitly pass NULL. Each formula offset must survive setup
# and stay with the correct predictor when the setup is reused.
set.seed(42)
d <- data.frame(x = runif(150), a = runif(150, -0.5, 0.5), b = runif(150, -0.2, 0.2))
d$y <- rnbinom(nrow(d), mu = exp(1 + d$x + d$a), size = 3 * exp(d$b))
setup_model <- function(off = NULL) {
  gam(list(y ~ x + offset(a), ~ offset(b)), family = nbls(), data = d,
      offset = off, fit = FALSE)
}
expect_error(setup_model(d$a), message_part, fixed = TRUE)
G <- setup_model()
# The compatibility alias must follow the fitted setup. A binary
# adjacent-category family converts a single offset vector to a list.
expect_identical(G$family$preinitialize(G)$offxset, G$offset)
binary <- gam(I(1 + (y > 2)) ~ x + offset(a), data = d,
              family = adjacent_category(2), fit = FALSE)
prepared <- binary$family$preinitialize(binary)
expect_identical(prepared$offset, list(binary$offset))
expect_identical(prepared$offxset, prepared$offset)
expect_false("offxset" %in% names(binary))
fit <- gam(G = G, method = "REML")
expect_equal(fit$offset, list(d$a, d$b))
nd <- transform(d, a = 0, b = 0)
expect_equal(
  unname(predict(fit, newdata = d) - predict(fit, newdata = nd)),
  unname(cbind(d$a, d$b)), tolerance = 1e-10
)

if ("scasm" %in% getNamespaceExports("mgcv")) {
  formulas <- list(y ~ s(x, bs = "sc", xt = "m+", k = 5) + offset(a), ~ offset(b))
  expect_error(
    mgcv::scasm(formulas, family = nbls(), data = d, offset = a, fit = FALSE),
    message_part, fixed = TRUE
  )
  G <- mgcv::scasm(formulas, family = nbls(), data = d, offset = NULL, fit = FALSE)
  expect_equal(G$offset, list(d$a, d$b))
}
