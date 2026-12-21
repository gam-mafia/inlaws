# Rscript --vanilla tools/benchmark-mln/stage7/compare-fits.R DIR_ONE DIR_FOUR OUT
# Inputs include stage5/collect.R summaries and the timed fit logs and RDS
# files produced with MLN_STAGE=8 and MLN_THREADS set to 1 and 4.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage6c/differences.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
dirs <- args[1:2]
out <- args[3L]
counts <- c(1L, 4L)
times <- lapply(file.path(dirs, "fits.csv"), read.csv)

inputs <- function(g) {
  settings <- c("K", "rank", "refcat", "sigma", "sd.group", "nodes", "rule",
                "factor_nodes", "anchors", "loading.map", "ncv.block", "ncv.cache")
  list(y = g$y, x = g$model$x, design = predict(g, type = "lpmatrix"),
       weights = g$prior.weights, offset = g$offset, family = g$family[settings],
       penalties = lapply(g$smooth, function(s) s$S))
}

# Predict mean proportions only after timing the fits.
parts <- function(g) {
  list(REML = g$gcv.ubre, gradient = g$outer.info$grad, hessian = g$outer.info$hess,
       coefficients = coef(g), links = predict(g, type = "link"),
       proportions = predict(g, type = "response"), sp = g$sp, log_sp = log(g$sp),
       edf = sum(g$edf), edf_by_coef = g$edf, logLik = g$l, deviance = g$deviance,
       null_deviance = g$null.deviance, lbb = g$lbb, db_drho = g$db.drho,
       Vp = g$Vp, Vc = g$Vc, Ve = g$Ve, V_sp = g$V.sp)
}

timing <- errors <- list()
for (rank in 0:2) {
  model <- paste0("mln", rank)
  key <- paste0("30-105-", model, "-bfgs")
  stem <- file.path(dirs, paste0(key, "-timed"))
  pair <- lapply(paste0(stem, ".rds"), readRDS)
  stats <- do.call(rbind, lapply(seq_along(pair), function(i) {
    g <- pair[[i]]
    marker <- paste("MLN threads", counts[i], "backend OpenMP")
    stopifnot(marker %in% trimws(readLines(paste0(stem[i], ".log"))),
              identical(g$family$nthreads, counts[i]), g$family$rank == rank,
              g$family$family == "multinomial_logistic_normal",
              identical(dim(g$y), c(105L, 30L)), g$method == "REML",
              identical(g$optimizer, c("outer", "bfgs")), length(g$sp) == 29L,
              all(is.finite(g$sp)), all(g$sp > 0),
              identical(g$outer.info$conv, "full convergence"))
    t <- times[[i]]
    r <- t[t$J == 30L & t$n == 105L & t$model == model & t$selection == "bfgs" & !t$profile, ]
    metrics <- c("iter", "trace_fits", "seconds", "cpu", "peak_MiB")
    stopifnot(nrow(r) == 1L, r$status == "converged", !r$worker_error, r$n_sp == 29L,
              r$iter == g$outer.info$iter, all(is.finite(as.matrix(r[metrics]))),
              all(r[metrics] > 0))
    r[metrics]
  }))
  stopifnot(identical(inputs(pair[[1L]]), inputs(pair[[2L]]), num.eq = FALSE))
  values <- lapply(pair, parts)
  delta <- differences(values[[1L]], values[[2L]])
  exact <- mapply(identical, values[[1L]], values[[2L]], MoreArgs = list(num.eq = FALSE))
  errors[[key]] <- data.frame(case = key, threads_1 = counts[1L], threads = counts[2L],
                              exact = unname(exact), delta)
  timing[[key]] <- with(stats, data.frame(
    case = key, backend = "OpenMP", threads_1 = counts[1L], threads = counts[2L],
    iter_1 = iter[1L], iter = iter[2L], trace_fits_1 = trace_fits[1L], trace_fits = trace_fits[2L],
    elapsed_1 = seconds[1L], elapsed = seconds[2L], speedup = seconds[1L] / seconds[2L],
    cpu_1 = cpu[1L], cpu = cpu[2L], peak_MiB_1 = peak_MiB[1L], peak_MiB = peak_MiB[2L],
    rss_change_pct = 100 * (peak_MiB[2L] / peak_MiB[1L] - 1),
    exact = all(exact), max_abs = max(delta$max_abs), max_scaled = max(delta$max_scaled)))
}
timing <- do.call(rbind, timing)
errors <- do.call(rbind, errors)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
write.csv(timing, file.path(out, "fits-comparison.csv"), row.names = FALSE)
write.csv(errors, file.path(out, "fits-agreement.csv"), row.names = FALSE)
print(timing, row.names = FALSE)
if (max(errors$max_scaled) >= 1e-7) stop("Scaled difference exceeds tolerance. See fits-agreement.csv.")
if (!all(errors$exact)) warning("Fits differ from exact equality. See fits-agreement.csv.")
