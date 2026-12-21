# Compare full fits only after completing both runs, in separate processes.
# Both directories need stage5/collect.R output and the original timed RDS files.
suppressPackageStartupMessages(library("inlaws"))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 2:3)
implementation <- if (length(args) == 3L) args[3L] else "stage6a"
stopifnot(implementation %in% c("stage6a", "reordered", "stage6b"))
args <- args[1:2]
keys <- expand.grid(selection = c("ncv", "qncv"), model = paste0("mln", 0:2),
                    stringsAsFactors = FALSE)
# Only the two-factor fits at 30 categories have multiple blocks.
baseline <- if (implementation == "stage6b") "stage6a" else "stage5"
if (implementation == "stage6b") keys <- subset(keys, model == "mln2")
parts <- function(g) {
  stopifnot(g$outer.info$conv == "full convergence", length(g$sp) == 29L,
            all(g$sp > 0), is.finite(g$l), all(is.finite(g$Vp)))
  list(criterion = as.numeric(g$NCV), gradient = g$NCV1, Vg = g$Vg,
       held_out = attr(g$NCV, "eta.cv"), held_out_deriv = attr(g$NCV, "deta.cv"),
       coefficients = coef(g), links = fitted(g), proportions = predict(g, type = "response"),
       sp = g$sp, log_sp = log(g$sp), edf = sum(g$edf), logLik = g$l,
       Vp = g$Vp, Vc = g$Vc)
}
times <- lapply(args, function(path) read.csv(file.path(path, "fits.csv")))
fit_times <- errors <- list()
for (i in seq_len(nrow(keys))) {
  model <- keys$model[i]
  method <- keys$selection[i]
  name <- paste0("30-105-", model, "-", method, "-timed.rds")
  pair <- lapply(file.path(args, name), readRDS)
  stopifnot(identical(pair[[1L]]$y, pair[[2L]]$y),
            identical(pair[[1L]]$method, pair[[2L]]$method))
  a <- parts(pair[[1L]])
  b <- parts(pair[[2L]])
  id <- data.frame(model, method)
  differences <- t(mapply(function(x, y) {
    stopifnot(length(x) > 0L, length(x) == length(y), identical(dim(x), dim(y)))
    c(max_abs = max(abs(y - x)), max_scaled = max(abs(y - x) / (1 + abs(x))))
  }, a, b))
  stopifnot(all(is.finite(differences)))
  errors[[i]] <- data.frame(id, implementation, component = rownames(differences), differences, row.names = NULL)
  timing <- do.call(rbind, lapply(times, function(t) {
    r <- t[t$J == 30L & t$model == model & t$selection == method, ]
    stopifnot(nrow(r) == 1L, r$status == "converged", !r$worker_error,
              r$n_sp == 29L, is.finite(r$cpu), is.finite(r$peak_MiB))
    r[c("iter", "trace_fits", "cpu", "seconds", "peak_MiB")]
  }))
  fit_times[[i]] <- data.frame(id, implementation = c(baseline, implementation), timing,
                              speedup = timing$cpu[1L] / timing$cpu,
                              rss_change_pct = 100 * (timing$peak_MiB / timing$peak_MiB[1L] - 1))
}
tab <- do.call(rbind, fit_times)
comparison <- do.call(rbind, errors)
print(tab, row.names = FALSE)
print(aggregate(cbind(max_abs, max_scaled) ~ component, comparison, max), row.names = FALSE)
write.csv(tab, file.path(args[2L], "fits-comparison.csv"), row.names = FALSE)
write.csv(comparison, file.path(args[2L], "fits-agreement.csv"), row.names = FALSE)
if (implementation != "reordered" && max(comparison$max_scaled) > 1e-7)
  warning("Refits differ beyond 1e-7 scaled error. Check the matched evaluations.")
