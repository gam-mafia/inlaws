source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

links <- c("logit", "probit", "cloglog", "loglog", "cauchit")
set.seed(91)
n <- 500L
x <- runif(n, -2, 2)
d <- data.frame(
  x = x,
  y = as.integer(cut(0.6 * x + rlogis(n), c(-Inf, -1, 0.3, 1.4, Inf)))
)
d$ordered <- ordered(d$y)
for (link in links) {
  # Every supported fitting route, including discrete prediction and SEs.
  for (engine in c("gam", "bam")) {
    methods <- if (engine == "gam") {
      c("REML", "ML", "NCV", "QNCV")
    } else {
      c("REML", "ML", "fREML", "NCV")
    }
    for (method in methods) {
      label <- paste(link, engine, method)
      args <- list(
        formula = y ~ s(x, k = 6, bs = "cr"),
        data = d,
        family = cumulative_link(R = 4, link = link),
        method = method
      )
      if (engine == "bam") {
        args$discrete <- method %in% c("fREML", "NCV")
      }
      g <- do.call(get(engine), args)
      if (engine == "gam" && method %in% c("NCV", "QNCV")) {
        expect_identical(g$family$qapprox, method == "QNCV", info = label)
        expect_true(is.finite(g$gcv.ubre), info = label)
      }
      pr <- predict(g, newdata = d[1:12, ], type = "response", se.fit = TRUE)
      expect_true(
        all(is.finite(pr$fit)),
        info = label
      )
      expect_true(
        all(pr$fit >= 0),
        info = label
      )
      expect_true(
        all(is.finite(pr$se.fit)),
        info = label
      )
      expect_true(
        all(pr$se.fit >= 0),
        info = label
      )
      expect_identical(
        g$method,
        method,
        info = label
      )
      expect_numeric_equal(
        rowSums(pr$fit),
        rep(1, 12),
        tolerance = 1e-12,
        info = label
      )
      one <- predict(g, newdata = d[1, ], type = "response", se.fit = TRUE)
      expect_identical(
        dim(one$fit),
        c(1L, 4L),
        info = label
      )
      expect_identical(
        dim(one$se.fit),
        c(1L, 4L),
        info = label
      )
      expect_numeric_equal(
        one$fit,
        pr$fit[1, ],
        tolerance = 1e-6,
        info = label
      )
      expect_numeric_equal(
        one$se.fit,
        pr$se.fit[1, ],
        tolerance = 1e-6,
        info = label
      )
      cp <- g$family$cdf(2, predict(g, newdata = d[1:12, ], type = "link"))
      expect_numeric_equal(
        cp,
        rowSums(pr$fit[, 1:2]),
        tolerance = 1e-6,
        info = label
      )
    }
  }
}

# Non-default leave-neighbourhood-out structures and one free threshold.
set.seed(70)
d3 <- data.frame(x = runif(240))
d3$y <- as.integer(cut(sin(5 * d3$x) + rnorm(240), c(-Inf, -1, 1, Inf)))
groups <- split(seq_len(nrow(d3)), rep(seq_len(80), each = 3))
nei <- list(
  a = unlist(groups, use.names = FALSE),
  ma = seq(3, 240, 3),
  d = seq_len(240),
  md = seq(3, 240, 3)
)
for (engine in c("gam", "bam")) {
  args <- list(
    formula = y ~ s(x, k = 6),
    data = d3,
    family = cumulative_link(R = 3, link = "probit"),
    method = "NCV",
    nei = nei
  )
  if (engine == "bam") {
    args$discrete <- TRUE
  }
  g3 <- do.call(get(engine), args)
  expect_true(all(is.finite(coef(g3))), info = paste("engine", engine))
}
