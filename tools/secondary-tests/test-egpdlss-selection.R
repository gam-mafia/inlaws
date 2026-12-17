source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

source(
  system.file(
    "tinytest",
    "helpers-egpdlss.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# gam() can report the requested method even when another optimiser ran.
# Record the actual criterion and optimiser in this function's scope.
# The tracers use a local closure so they cannot write to the user's
# workspace. Remove each trace even if a fit fails.
check_routes <- function() {
  ns <- asNamespace("mgcv")
  routes <- character()
  record <- function(route) {
    routes <<- c(routes, route)
  }
  suppressMessages(trace(
    "newton",
    tracer = bquote(.(record)(paste("Newton", scoreType))),
    where = ns,
    print = FALSE
  ))
  on.exit(suppressMessages(untrace("newton", where = ns)), add = TRUE)
  suppressMessages(trace(
    "bfgs",
    tracer = bquote(.(record)(paste(
      "BFGS",
      scoreType,
      if (isTRUE(family$qapprox)) "quadratic" else "exact"
    ))),
    where = ns,
    print = FALSE
  ))
  on.exit(suppressMessages(untrace("bfgs", where = ns)), add = TRUE)
  suppressMessages(trace(
    "efsud",
    tracer = bquote(.(record)("EFS")),
    where = ns,
    print = FALSE
  ))
  on.exit(suppressMessages(untrace("efsud", where = ns)), add = TRUE)

  # Fit the same scale smooth by three REML optimisers. Check the
  # fitting paths, the predictions and agreement of the final scores.
  reml <- list()
  for (opt in c("newton", "bfgs", "efs")) {
    routes <- character()
    b <- gam(
      form,
      family = f,
      data = d,
      weights = w,
      method = "REML",
      optimizer = if (opt == "efs") opt else c("outer", opt)
    )
    expect_identical(
      routes,
      switch(
        opt,
        newton = "Newton REML",
        bfgs = "BFGS REML exact",
        efs = "EFS"
      ),
      info = opt
    )
    expect_identical(b$method, "REML", info = opt)
    expect_identical(b$outer.info$conv, "full convergence", info = opt)
    check_fit(b)
    reml[[opt]] <- b
  }
  for (opt in c("bfgs", "efs")) {
    expect_numeric_equal(
      reml[[opt]]$gcv.ubre,
      reml$newton$gcv.ubre,
      tolerance = 1e-5,
      info = opt
    )
  }

  # Grouped deletions with distinct, reordered prediction rows and gamma > 1.
  nei <- list(
    a = c(4, 5, 6, 10, 11, 12, 19, 20, 21),
    ma = c(3, 6, 9),
    d = c(5, 12, 11, 20),
    md = c(1, 3, 4),
    jackknife = FALSE
  )
  scores <- numeric()
  for (method in c("NCV", "QNCV")) {
    # An EFS request with QNCV should be redirected to BFGS with
    # the quadratic criterion. NCV uses the exact held-out log density.
    routes <- character()
    optimizer <- if (method == "NCV") c("outer", "bfgs") else "efs"
    b <- gam(
      form,
      family = f,
      data = d,
      weights = w,
      method = method,
      optimizer = optimizer,
      nei = nei,
      gamma = 1.2
    )
    expect_identical(b$method, method, info = method)
    expect_identical(
      routes,
      if (method == "NCV") "BFGS NCV exact" else "BFGS NCV quadratic",
      info = method
    )
    check_fit(b)
    scores[method] <- b$gcv.ubre
    ix <- nei$d
    eta <- predict(b, type = "link")
    cv <- attr(b$gcv.ubre, "eta.cv")
    full <- f$ll(
      d$y[ix],
      NULL,
      NULL,
      d$w[ix],
      f,
      eta = eta[ix, ],
      deriv = 1,
      ncv = TRUE
    )
    if (method == "NCV") {
      rows <- f$ll(d$y[ix], NULL, NULL, d$w[ix], f, eta = cv)$l0
      score <- -sum(full$l0 + 1.2 * (rows - full$l0))
    } else {
      delta <- cv - eta[ix, ]
      correction <- vapply(
        seq_along(ix),
        function(i) {
          hessian <- matrix(full$l2[i, f$tri$i2], 3, 3)
          sum(full$l1[i, ] * delta[i, ]) +
            0.5 * sum(delta[i, ] * (hessian %*% delta[i, ]))
        },
        numeric(1)
      )
      score <- -sum(full$l0 + 1.2 * correction)
    }
    expect_numeric_equal(b$gcv.ubre, score, tolerance = 1e-7, info = method)
  }
  expect_true(abs(diff(scores)) > 1e-7)
}
check_routes()

# Default leave-one-out also exercises the jackknife covariance path.
b <- gam(
  form,
  family = f,
  data = d,
  weights = w,
  method = "QNCV",
  optimizer = c("outer", "bfgs")
)
expect_identical(b$method, "QNCV")
expect_true(is.finite(b$NCV))
expect_true(all(is.finite(b$Vj)))

# scasm() was added in mgcv 1.9-5. Check the actual constrained fitter,
# reported Laplace criterion and monotonicity on the response scale.
check_constrained <- function() {
  ns <- asNamespace("mgcv")
  routes <- character()
  record <- function() {
    routes <<- c(routes, "scasm.fit")
  }
  suppressMessages(trace(
    "scasm.fit",
    tracer = bquote(.(record)()),
    where = ns,
    print = FALSE
  ))
  on.exit(suppressMessages(untrace("scasm.fit", where = ns)), add = TRUE)
  set.seed(22)
  for (constrained in c(FALSE, TRUE)) {
    ff <- if (constrained) {
      list(y ~ s(x, bs = "sc", xt = "m+", k = 6) + offset(o), ~1, ~1)
    } else {
      form
    }
    # Add a local decrease so some monotonicity inequalities bind.
    dd <- if (constrained) {
      transform(d, y = y * exp(0.5 * sin(2 * pi * x)))
    } else {
      d
    }
    b <- mgcv::scasm(ff, family = f, data = dd, weights = w)
    expect_identical(b$method, "REML", info = paste("constrained", constrained))
    expect_identical(
      b$optimizer,
      "EFS",
      info = paste("constrained", constrained)
    )
    expect_true(
      isTRUE(b$outer.info$converged),
      info = paste("constrained", constrained)
    )
    expect_true(
      b$outer.info$niter > 1,
      info = paste("constrained", constrained)
    )
    expect_numeric_equal(
      b$gcv.ubre,
      -b$laml,
      tolerance = 1e-7,
      info = paste("constrained", constrained)
    )
    check_fit(b, dd)
    if (constrained) {
      slack <- drop(b$Ain %*% coef(b)) - b$bin
      expect_true(all(slack >= -1e-8), info = paste("constrained", constrained))
      expect_true(
        any(abs(slack) < 1e-8),
        info = paste("constrained", constrained)
      )
      expect_true(any(slack > 1e-8), info = paste("constrained", constrained))
      nd <- data.frame(x = seq(0, 1, length.out = 101), o = 0)
      expect_true(
        all(diff(predict(b, nd, type = "response")[, 1L]) >= -1e-8),
        info = paste("constrained", constrained)
      )
    }
  }
  expect_identical(routes, rep("scasm.fit", 2L))
}
if ("scasm" %in% getNamespaceExports("mgcv")) {
  check_constrained()
}
