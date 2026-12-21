# Compare profiled complete fits at successive stages, including model estimates.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
a <- readRDS(args[1L])
b <- readRDS(args[2L])
stopifnot(identical(a$case,b$case), identical(dim(a$final),dim(b$final)),
          identical(a$threads,b$threads), identical(a$nodes,b$nodes),
          length(a$sp) == length(b$sp), length(a$par) == length(b$par))
timing <- function(x) {
  total <- x$time[["elapsed"]]
  c(main = total - sum(x$post), x$post, total = total, calls = nrow(x$calls))
}
tab <- data.frame(phase = names(timing(a)), before = unname(timing(a)),
                  after = unname(timing(b)))
print(tab)
diffs <- data.frame(case = a$case, max_coef = max(abs(a$par - b$par)),
    max_log_sp = max(abs(log(a$sp / b$sp))), deviance = abs(a$deviance - b$deviance),
    null = abs(a$null_deviance - b$null_deviance), max_eta = max(abs(a$final - b$final)))
print(diffs, digits = 5)
write.csv(tab, paste0(args[3L], "-time.csv"), row.names = FALSE)
write.csv(diffs, paste0(args[3L], "-agreement.csv"), row.names = FALSE)
stopifnot(max(as.matrix(diffs[-1L])) < 1e-5)
