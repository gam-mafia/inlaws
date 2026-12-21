# Sampling is performed in separate R processes. Rprof commonly reports
# .Call time against its enclosing R function, which is ambiguous for
# .mln_factor_deriv and the shared NCV callback. Give native calls a
# named frame in private copies of the benchmark callbacks. Neither
# package namespace nor the installed code is modified.
profile_family <- function(family) {
  env <- new.env(parent = asNamespace("inlaws"))
  mg <- new.env(parent = asNamespace("mgcv"))
  labels <- c(C_mln_block = "quadrature_c",
              C_mln_block_trace = "quadrature_c",
              C_mln_factor_metric = "factor_metric_c",
              C_mln_factor_trace = "factor_moments_c",
              C_mln_trace_metric = "coefficient_derivatives_c",
              C_mln_gh_trace = "coefficient_derivatives_c",
              C_mln_multinomial_trace = "multinomial_conditional_c",
              C_mln_factor = "factor_moments_c",
              C_mln_gh = "coefficient_derivatives_c",
              C_mln_gh_accumulate = "coefficient_derivatives_c",
              C_mln_multinomial = "multinomial_conditional_c",
              C_mln_hdelta = "qncv_contractions_c",
              C_mln_qcv = "qncv_contractions_c",
              C_mln_deletion = "deletion_solver_c",
              C_ncvls = "deletion_solver_c", C_Rncvls = "deletion_solver_c")
  bridge <- eval(quote(function(...) .Call(...)), baseenv())
  for (label in unique(labels)) {
    marker <- paste0(".profile_", label)
    env[[marker]] <- mg[[marker]] <- bridge
  }

  # Replace only the named .Call sites and the anonymous mgcv callback.
  # Preserve the other calls, arguments, and namespace lookup chains.
  mark <- function(x) {
    if (identical(x, quote(utils::getFromNamespace("gamlss.ncv", "mgcv"))))
      return(as.name(".profile_gamlss_ncv"))
    if (identical(x[[1L]], as.name(".Call")) && is.symbol(x[[2L]])) {
      label <- labels[as.character(x[[2L]])]
      if (!is.na(label)) x[[1L]] <- as.name(paste0(".profile_", label))
    }
    for (i in seq_along(x)) if (is.call(x[[i]])) x[[i]] <- mark(x[[i]])
    x
  }
  copy <- function(f, where = env) {
    body(f) <- mark(body(f))
    environment(f) <- where
    compiler::cmpfun(f)
  }
  env$.profile_gamlss_ncv <- copy(get("gamlss.ncv", mg), mg)
  env$.inlaws_gamlss_ncv <- copy(get(".inlaws_gamlss_ncv", env))
  family$ncv <- env$.inlaws_gamlss_ncv
  if (family$family == "multinomial_logistic_normal") {
    for (key in c(".mln_block", ".mln_block_ll", ".mln_factor_deriv",
                  ".mln_product_grid", ".mln_gh", ".mln_gh_accumulate",
                  ".mln_cv_third", ".multinomial_deriv"))
      env[[key]] <- copy(get(key, env))
    env$.profile_third <- env$.profile_lower <- copy(get(".mln_deriv", env))
    env$.mln_deriv <- eval(quote(function(y, eta, wt, family, order = 3L, ...) {
      if (order == 3L) .profile_third(y, eta, wt, family, order, ...)
      else .profile_lower(y, eta, wt, family, order)
    }), env)
    family$ll <- copy(family$ll)
    family$ncv <- copy(get(".mln_ncv", env))
    env$.profile_check <- copy(family$check.integration)
    family$check.integration <- eval(quote(function(...) .profile_check(...)), env)
  }
  env$.profile_null <- copy(family$null.deviance)
  family$null.deviance <- eval(quote(function(...) .profile_null(...)), env)
  family
}

start_profile <- function(path) {
  utils::Rprof(path, interval = 0.005, gc.profiling = TRUE, event = "cpu")
}

stop_profile <- function() utils::Rprof(NULL)

# Each line of Rprof output is one sample, stack ordered leaf first.
# Read the interval from the header and ignore a torn final stack after
# interruption. Count each unique stack once with a frequency weight.
profile_stacks <- function(path) {
  lines <- readLines(path, warn = FALSE)
  empty <- list(frames = list(), weight = integer(), interval = NA_real_)
  if (!length(lines) || !nzchar(lines[1L])) return(empty)
  if (!grepl("sample.interval=[0-9]+$", lines[1L]))
    stop("Missing Rprof sample interval in ", path)
  interval <- as.numeric(sub(".*=", "", lines[1L])) / 1e6
  lines <- trimws(lines[-1L])
  lines <- lines[startsWith(lines, '"') & endsWith(lines, '"')]
  if (!length(lines)) return(empty)
  keys <- unique(lines)
  frames <- strsplit(substring(keys, 2L, nchar(keys) - 1L), '" "', fixed = TRUE)
  list(frames = frames, weight = tabulate(match(lines, keys)), interval = interval)
}

profile_table <- function(counts, x) {
  if (!length(x$weight)) return(data.frame(category = character(), samples = integer(),
                                            seconds = numeric(), pct = numeric()))
  samples <- as.integer(counts)
  out <- data.frame(category = names(counts), samples = samples,
                    seconds = samples * x$interval,
                    pct = samples / sum(x$weight) * 100)
  out[order(-samples), , drop = FALSE]
}

# Mutually exclusive attribution. GC wins, followed by labelled native
# calls, then family-specific work and finally its enclosing mgcv phase.
# Native times include the R call boundary and forcing its arguments.
summarize_profile <- function(path) {
  x <- profile_stacks(path)
  classify <- function(s) {
    if ("<GC>" %in% s) return("gc")
    i <- grep("^\\.profile_.+_c$", s)
    if (length(i)) return(sub("^\\.profile_", "", s[i[1L]]))
    if (".inlaws_gamlss_gh" %in% s)
      return("coefficient_derivatives_r")
    if (".dirmult_deriv" %in% s) return("dirmult_derivatives")
    if (".multinomial_deriv" %in% s) return("multinomial_derivatives")
    if (any(c(".mln_product_grid", ".mln_factor_grid") %in% s)) return("factor_grid")
    if (any(c(".mln_deriv", ".mln_block_ll", ".mln_gh") %in% s)) return("mln_other")
    if (any(c("ncv", "f$ncv", "family$ncv", "callback", ".inlaws_gamlss_ncv") %in% s)) return("ncv_other")
    if (".profile_null" %in% s) return("null_other")
    if (".profile_check" %in% s) return("integration_check_other")
    if (any(c("gam.setup", "gam.setup.list", "initial.spg", "family$initial",
              "family$initial.phi", "family$preinitialize") %in% s))
      return("initialization_other")
    if ("gam.fit5" %in% s) return("mgcv_solver")
    if (any(c("gam", "mgcv::gam", "estimate.gam") %in% s)) return("mgcv_other")
    "other"
  }
  labels <- vapply(x$frames, classify, "")
  counts <- tapply(x$weight, labels, sum)
  profile_table(setNames(as.vector(counts), dimnames(counts)[[1L]]), x)
}

# These inclusive groups may overlap, e.g. NCV replay samples count
# towards NCV, third derivatives and the enclosing optimizer.
profile_phases <- function(path) {
  x <- profile_stacks(path)
  phases <- list(
    initialization = c("gam.setup", "gam.setup.list", "initial.spg",
                       "family$initial", "family$initial.phi", "family$preinitialize"),
    optimization = c("gam.outer", "gam.fit5", "efsud"),
    ncv = c("ncv", "f$ncv", "family$ncv", "callback", ".inlaws_gamlss_ncv"),
    null = ".profile_null",
    integration_check = ".profile_check",
    mln_third = c(".profile_third", ".mln_cv_third")
  )
  included <- lapply(phases, function(f)
    vapply(x$frames, function(s) any(f %in% s), logical(1)))
  included$mln_third_ncv <- included$mln_third & included$ncv
  counts <- vapply(included, function(take) sum(x$weight[take]), 0)
  profile_table(counts, x)
}

# Top leaf frames or inclusive counts of named frames. Deduplicate
# recursive frames for inclusive totals. If R retains .Call explicitly,
# report the labelled kernel in place of its generic .Call leaf.
profile_functions <- function(path, inclusive = FALSE, n = 12L) {
  x <- profile_stacks(path)
  if (!length(x$weight)) return(profile_table(integer(), x))
  frames <- lapply(x$frames, function(s) {
    if (length(s) > 1L && s[1L] == ".Call" && startsWith(s[2L], ".profile_"))
      s <- s[-1L]
    if (inclusive) unique(s) else s[1L]
  })
  counts <- tapply(rep(x$weight, lengths(frames)), unlist(frames, use.names = FALSE), sum)
  tab <- profile_table(setNames(as.vector(counts), dimnames(counts)[[1L]]), x)
  utils::head(tab, n)
}

# Stop after a fixed number of family gradient calls. With mgcv 1.9-5 the
# first few evaluations usually belong to the initial finite differences
# in bfgs(), before it takes its first optimisation step.
profile_prefix <- function(family, method, limit, path) {
  stopifnot(limit > 0, limit == floor(limit))
  count <- 0L
  tick <- function() {
    count <<- count + 1L
    t <- proc.time()
    cat(count, t[[1L]] + t[[2L]], t[[3L]], "\n", file = paste0(path, ".steps"),
        append = TRUE)
    if (count >= limit)
      stop(structure(list(message = "Profile prefix complete", call = NULL),
                     class = c("prefix_done", "error", "condition")))
  }
  if (method == "bfgs") {
    ll <- family$ll
    family$ll <- function(y, X, coef, wt, family, offset = NULL, deriv = 0, ...) {
      z <- ll(y, X, coef, wt, family, offset, deriv, ...)
      if (deriv >= 2L) tick()
      z
    }
  } else {
    stopifnot(method %in% c("ncv", "qncv"))
    callback <- family$ncv
    family$ncv <- function(..., deriv = FALSE) {
      z <- callback(..., deriv = deriv)
      if (deriv > 0) tick()
      z
    }
  }
  family
}
