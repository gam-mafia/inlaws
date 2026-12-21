# Rscript --vanilla tools/benchmark-mln/stage6c/collect.R SUMMARY_DIR RUN_DIR ...
source("tools/benchmark-mln/stage6c/differences.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2L, all(dir.exists(args[-1L])))
out <- args[1L]
rx <- "^(30-105|70-180)-mln[012]-[0-9]+-[78][.](rds|log)$"
files <- list.files(args[-1L], pattern = rx, full.names = TRUE)
stems <- unique(sub("[.](rds|log)$", "", files))
stopifnot(length(stems) > 0L, !anyDuplicated(basename(stems)))
names(stems) <- basename(stems)
keys <- sort(unique(sub("-[78]$", "", names(stems))))

rss <- function(path) {
  line <- grep("maximum resident set size", readLines(path), ignore.case = TRUE, value = TRUE)
  stopifnot(length(line) == 1L)
  # macOS time -l reports bytes. GNU time -v reports KiB.
  bytes <- if (grepl("kbytes", line, fixed = TRUE)) as.numeric(sub(".*: *", "", line)) * 1024 else
    as.numeric(sub(" .*", "", trimws(line)))
  stopifnot(is.finite(bytes), bytes > 0)
  bytes / 2^20
}

timing <- errors <- list()
for (key in keys) {
  paths <- stems[paste(key, 7:8, sep = "-")]
  if (anyNA(paths) || !all(file.exists(paste0(paths, ".rds")), file.exists(paste0(paths, ".log"))))
    stop("Missing RDS or log in comparison ", key)
  pair <- lapply(paste0(paths, ".rds"), readRDS)
  x <- do.call(rbind, lapply(pair, "[[", "stats"))
  label <- sub("-[0-9]+$", "", key)
  r <- as.integer(sub("^.*-", "", key))
  expected <- paste(x$J, x$n, paste0("mln", x$rank), sep = "-")
  stopifnot(nrow(x) == 2L, all(x$stage == 7:8), all(expected == label),
            all(x$directions == x$J - 1L), x$block[1L] == x$block[2L],
            all(is.finite(x$cpu)), all(x$cpu > 0),
            identical(names(pair[[1L]]$value), c("l", "l0", "lb", "lbb", "d1H")))
  x$peak_MiB <- vapply(paste0(paths, ".log"), rss, numeric(1L))
  timing[[key]] <- data.frame(case = label, replicate = r, x)
  errors[[key]] <- data.frame(case = label, replicate = r,
                              differences(pair[[1L]]$value, pair[[2L]]$value))
}
timing <- do.call(rbind, timing)
errors <- do.call(rbind, errors)
summarise <- function(x) {
  a <- x[x$stage == 7L, ]
  b <- x[x$stage == 8L, ]
  stopifnot(all(a$replicate == b$replicate))
  err <- errors[errors$case == x$case[1L], ]
  data.frame(case = x$case[1L], repetitions = nrow(a),
             cpu_6b = median(a$cpu), cpu_6c = median(b$cpu),
             speedup = median(a$cpu) / median(b$cpu), paired_speedup = median(a$cpu / b$cpu),
             elapsed_6b = median(a$elapsed), elapsed_6c = median(b$elapsed),
             peak_MiB_6b = median(a$peak_MiB), peak_MiB_6c = median(b$peak_MiB),
             rss_change_pct = 100 * (median(b$peak_MiB) / median(a$peak_MiB) - 1),
             max_abs = max(err$max_abs), max_scaled = max(err$max_scaled))
}
results <- do.call(rbind, lapply(split(timing, timing$case), summarise))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
write.csv(timing, file.path(out, "evaluations.csv"), row.names = FALSE)
write.csv(errors, file.path(out, "agreement.csv"), row.names = FALSE)
write.csv(results, file.path(out, "summary.csv"), row.names = FALSE)
print(results, row.names = FALSE)
if (max(errors$max_scaled) >= 1e-7) stop("Scaled difference exceeds tolerance. See agreement.csv.")
