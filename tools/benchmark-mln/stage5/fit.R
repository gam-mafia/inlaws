# Internal worker. One complete gam() call per fresh R process.
suppressPackageStartupMessages(library("inlaws"))
# Reproduce the original stage 5 path, including mgcv's deletion gradients.
options(inlaws.mln.stage = as.integer(Sys.getenv("MLN_STAGE", "4")))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 6L)
out <- args[1L]
J <- as.integer(args[2L])
n <- as.integer(args[3L])
model <- args[4L]
selection <- args[5L]
profile <- args[6L] == "profile"
key <- paste(J, n, model, selection, args[6L], sep = "-")
path <- file.path(out, key)
source("tools/benchmark-mln/stage5/community.R")
if (profile) source("tools/benchmark-mln/stage5/profile.R")
sim <- community(J, n)
d <- sim$train
K <- J - 1L
stopifnot(n %% 3L == 0L)
f <- switch(model, multinomial = inlaws::multinomial(K),
            dirmult = inlaws::dirichlet_multinomial(K),
            mln0 = multinomial_logistic_normal(K),
            mln1 = multinomial_logistic_normal(K, rank = 1L),
            mln2 = multinomial_logistic_normal(K, rank = 2L),
            stop("Unknown family"))
control <- gam.control(trace = TRUE)
if (startsWith(model, "mln") && nzchar(Sys.getenv("MLN_THREADS"))) {
  threads <- as.integer(Sys.getenv("MLN_THREADS"))
  backend <- getFromNamespace(".mln_parallel", "inlaws")()
  stopifnot(threads > 0L, threads == 1L || backend != "serial")
  control <- gam.control(trace = TRUE, nthreads = threads, ncv.threads = threads)
  cat("MLN threads", threads, "backend", backend, "\n")
}
if (profile) {
  f <- profile_family(f)
  limit <- as.numeric(Sys.getenv("MLN_PROFILE_GRADIENTS", "Inf"))
  if (is.finite(limit)) f <- profile_prefix(f, selection, limit, path)
}
form <- c(list(y ~ s(x, k = 4, bs = "cr")), rep(list(~ s(x, k = 4, bs = "cr")), K - 1L),
          rep(list(~ 1), f$nlp - K))
method <- switch(selection, efs = "REML", bfgs = "REML", ncv = "NCV",
                 qncv = "QNCV", stop("Unknown selection method"))
optimizer <- if (selection == "efs") "efs" else c("outer", "bfgs")
nei <- if (method != "REML") {
  ends <- seq.int(3L, n, 3L)
  list(a = seq_len(n), ma = ends, d = seq_len(n), md = ends, jackknife = FALSE)
}
cat("BEGIN", key, "zero fraction", mean(d$y == 0), "predictors", f$nlp, "\n")
warnings_seen <- character()
invisible(gc(reset = TRUE))
if (profile) start_profile(paste0(path, ".prof"))
start <- proc.time()
fit <- tryCatch(withCallingHandlers(
  mgcv::gam(form, family = f, data = d, method = method, optimizer = optimizer,
            nei = nei, control = control),
  warning = function(w) {
    warnings_seen <<- unique(c(warnings_seen, conditionMessage(w)))
    invokeRestart("muffleWarning")
  }), error = identity)
timing <- proc.time() - start
if (profile) stop_profile()
ok <- !inherits(fit, "error")
converged <- ok && identical(fit$outer.info$conv, "full convergence") &&
  all(is.finite(coef(fit))) && length(fit$sp) == K && all(is.finite(fit$sp)) &&
  all(fit$sp > 0) && identical(fit$method, method)
res <- data.frame(J, n, model, selection, profile, zero = mean(d$y == 0),
                  nlp = f$nlp, coefficients = if (ok) length(coef(fit)) else NA_integer_,
                  n_sp = if (ok) length(fit$sp) else NA_integer_,
                  seconds = timing[["elapsed"]], cpu = sum(timing[1:2]),
                  status = if (inherits(fit, "prefix_done")) "prefix" else if (!ok)
                    "error" else if (converged) "converged" else "check",
                  iter = if (ok && length(fit$outer.info$iter)) fit$outer.info$iter else NA,
                  edf = if (ok) sum(fit$edf) else NA_real_,
                  criterion = if (ok) as.numeric(fit$gcv.ubre)[1L] else NA_real_,
                  message = if (ok) paste(fit$outer.info$conv, collapse = " ") else conditionMessage(fit),
                  warnings = paste(warnings_seen, collapse = " | "))
write.csv(res, paste0(path, ".csv"), row.names = FALSE)
print(res)
if (ok && !profile) saveRDS(fit, paste0(path, ".rds"), compress = FALSE)
if (profile && ok) saveRDS(c(coef(fit), fit$sp, fit$gcv.ubre), paste0(path, ".coef"))
if (!ok && !inherits(fit, "prefix_done")) quit(status = 2L)
