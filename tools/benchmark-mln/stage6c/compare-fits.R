# Rscript --vanilla tools/benchmark-mln/stage6c/compare-fits.R PACKED_DIR NEW_DIR [mln0 mln1 mln2]
# Supply both stage5/collect.R outputs and the corresponding timed RDS files.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage6c/differences.R")
args <- commandArgs(trailingOnly = TRUE)
models <- paste0("mln", 0:2)
stopifnot(length(args) >= 2L, all(args[-(1:2)] %in% models))
if (length(args) > 2L) models <- unique(args[-(1:2)])
dirs <- args[1:2]
times <- lapply(file.path(dirs, "fits.csv"), read.csv)

parts <- function(g) {
  stopifnot(g$outer.info$conv == "full convergence", length(g$sp) == 29L,
            all(g$sp > 0), g$method == "REML", identical(g$optimizer, c("outer", "bfgs")),
            g$family$family == "multinomial_logistic_normal")
  out <- list(REML = g$gcv.ubre, gradient = g$outer.info$grad, coefficients = coef(g),
              links = predict(g, type = "link"), proportions = predict(g, type = "response"),
              sp = g$sp, log_sp = log(g$sp), edf = sum(g$edf), edf_by_coef = g$edf,
              logLik = g$l, Vp = g$Vp)
  out$Vc <- g$Vc
  out
}
fit_times <- errors <- list()
for (model in models) {
  pair <- lapply(file.path(dirs, paste0("30-105-", model, "-bfgs-timed.rds")), readRDS)
  stopifnot(identical(pair[[1L]]$y, pair[[2L]]$y),
            all(vapply(pair, function(g) paste0("mln", g$family$rank) == model, logical(1L))))
  errors[[model]] <- data.frame(model, differences(parts(pair[[1L]]), parts(pair[[2L]])))
  timing <- do.call(rbind, lapply(times, function(t) {
    r <- t[t$J == 30L & t$n == 105L & t$model == model & t$selection == "bfgs" & !t$profile, ]
    stopifnot(nrow(r) == 1L, r$status == "converged", !r$worker_error,
              r$n_sp == 29L, is.finite(r$cpu), is.finite(r$peak_MiB))
    r[c("iter", "trace_fits", "cpu", "seconds", "peak_MiB")]
  }))
  fit_times[[model]] <- data.frame(model, implementation = c("stage6b", "stage6c"), timing,
                                   speedup = timing$cpu[1L] / timing$cpu,
                                   rss_change_pct = 100 * (timing$peak_MiB / timing$peak_MiB[1L] - 1))
}
tab <- do.call(rbind, fit_times)
comparison <- do.call(rbind, errors)
print(tab, row.names = FALSE)
print(aggregate(cbind(max_abs, max_scaled) ~ component, comparison, max), row.names = FALSE)
write.csv(tab, file.path(dirs[2L], "fits-comparison.csv"), row.names = FALSE)
write.csv(comparison, file.path(dirs[2L], "fits-agreement.csv"), row.names = FALSE)
if (max(comparison$max_scaled) > 1e-7)
  warning("Refits differ beyond 1e-7 scaled error. Check the matched evaluations.")
