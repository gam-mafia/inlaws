# Read the two installations' results from separate Rscript processes.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
runs <- args[1L]
out <- args[2L]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
save_table <- function(x, file) write.csv(x, file.path(out, file), row.names = FALSE)
rss <- function(key) {
  lines <- readLines(paste0(key, ".log"))
  peak <- grep("maximum resident set size", lines, value = TRUE)
  if (length(peak)) as.numeric(sub(" .*", "", trimws(peak))) / 2^20 else NA_real_
}
cases <- c(paste0("mixed", 0:5), "product3", "large4", "large5")
read_case <- function(key, version) {
  path <- file.path(runs, paste(key, version, sep = "-"))
  result <- readRDS(paste0(path, ".rds"))
  if (key == "whole") {
    return(data.frame(version, seconds = result$seconds, rss_mib = rss(path),
        null = result$null, accuracy = result$accuracy,
        main = result$seconds - result$null - result$accuracy,
        sp = unname(result$sp), deviance = result$deviance,
        null_deviance = result$null_deviance))
  }
  cbind(version, result$result, rss_mib = rss(path))
}
old <- do.call(rbind, lapply(cases, read_case, version = "old"))
new <- do.call(rbind, lapply(cases, read_case, version = "final"))
stopifnot(identical(old$case, new$case), identical(old$p, new$p))
summary <- data.frame(old[, c("case", "rank", "p")],
    seconds_8d = old$seconds, seconds_8e = new$seconds, speedup = old$seconds / new$seconds,
    mib_8d = old$rss_mib, mib_8e = new$rss_mib,
    full_8d = old$full, full_8e = new$full, pilot_8e = new$evaluations - new$full,
    deviance_8d = old$deviance, deviance_8e = new$deviance,
    change = new$deviance - old$deviance)
save_table(summary, "null.csv")
whole <- rbind(read_case("whole", "old"), read_case("whole", "final"))
whole$version <- c("8d", "8e")
par0 <- readRDS(file.path(runs, "whole-old.rds"))$par
par1 <- readRDS(file.path(runs, "whole-final.rds"))$par
whole$max_coef_change <- c(0, max(abs(par1 - par0)))
save_table(whole, "whole.csv")
a <- read.csv(file.path(runs, "stress-old.csv"))
b <- read.csv(file.path(runs, "stress-final.csv"))
stopifnot(identical(a$i, b$i), nrow(a) == 54L)
stress <- data.frame(a[, c("i", "rank", "mode")], refined = b$refined,
    seconds_8d = a$seconds, seconds_8e = b$seconds,
    deviance_8d = a$value, deviance_8e = b$value,
    absolute_error = abs(a$value - b$value), relative_error = abs(b$value / a$value - 1))
save_table(stress, "stress.csv")
print(summary, digits = 5)
print(whole, digits = 9)
print(aggregate(stress[c("seconds_8d", "seconds_8e")], list(refined = stress$refined), sum))
print(max(stress$relative_error))
stopifnot(max(abs(summary$change / summary$deviance_8d)) < 1e-7,
    max(stress$relative_error) < 1e-7, max(whole$max_coef_change) < 1e-9,
    abs(diff(whole$sp)) < 1e-9, abs(diff(whole$deviance)) < 1e-7,
    abs(diff(whole$null_deviance)) < 1e-5)
