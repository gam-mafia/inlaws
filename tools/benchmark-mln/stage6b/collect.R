# Summarise one or more run directories without loading the fitted models.
# Rscript --vanilla tools/benchmark-mln/stage6b/collect.R SUMMARY_DIR RUN_DIR ...
# Add --reference=DIR to fill missing reference results from the stage 6a
# worker directory, e.g. after running evaluate.R with --stage=7.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2L)
out <- args[1L]
ref <- grep("^--reference=", args[-1L], value = TRUE)
dirs <- args[-1L][!args[-1L] %in% ref]
ref <- sub("^--reference=", "", ref)
stopifnot(length(dirs) > 0L, length(ref) <= 1L, all(dir.exists(c(dirs, ref))))
rx <- "^(30-105|70-180)-mln[012]-q?ncv(-full)?-[0-9]+-[67][.](rds|log)$"
files <- list.files(dirs, pattern = rx, full.names = TRUE)
stems <- unique(sub("[.](rds|log)$", "", files))
stopifnot(length(stems) > 0L, !anyDuplicated(basename(stems)))
names(stems) <- basename(stems)
keys <- sort(unique(sub("-[67]$", "", names(stems))))

rss <- function(path) {
  lines <- readLines(path)
  line <- grep("maximum resident set size", lines, ignore.case = TRUE, value = TRUE)
  stopifnot(length(line) == 1L)
  # macOS time -l reports bytes. GNU time -v reports KiB.
  bytes <- if (grepl("kbytes", line, fixed = TRUE)) as.numeric(sub(".*: *", "", line)) * 1024 else
    as.numeric(sub(" .*", "", trimws(line)))
  stopifnot(is.finite(bytes), bytes > 0)
  bytes / 2^20
}

compare <- function(x, ref) {
  components <- c("score", "gradient", "Vg", "eta", "deta", "l", "l0", "lb", "lbb", "dH")
  stopifnot(identical(names(x), components), identical(names(ref), components))
  # Compare Hessian derivatives one matrix at a time.
  difference <- function(a, b) {
    stopifnot(length(a) > 0L, length(a) == length(b), identical(dim(a), dim(b)),
              is.list(a) == is.list(b))
    if (is.list(a)) return(apply(mapply(difference, a, b), 1L, max))
    c(max_abs = max(abs(a - b)), max_scaled = max(abs(a - b) / (1 + abs(b))))
  }
  errors <- t(mapply(difference, x, ref))
  stopifnot(all(is.finite(errors)))
  data.frame(component = components, errors, row.names = NULL)
}

timing <- errors <- list()
for (key in keys) {
  ids <- paste(key, 6:7, sep = "-")
  paths <- stems[ids]
  if (is.na(paths[1L]) && length(ref)) paths[1L] <- file.path(ref, ids[1L])
  if (anyNA(paths) || !all(file.exists(paste0(paths, ".rds")), file.exists(paste0(paths, ".log"))))
    stop("Missing RDS or log in comparison ", key)
  pair <- lapply(paste0(paths, ".rds"), readRDS)
  x <- do.call(rbind, lapply(pair, "[[", "stats"))
  label <- sub("-[0-9]+$", "", key)
  r <- as.integer(sub("^.*-", "", key))
  expected <- paste(x$J, x$n, paste0("mln", x$rank), x$method, sep = "-")
  large <- x$J == 70L & x$rank > 0L
  if (endsWith(label, "-full")) {
    stopifnot(all(large))
    expected <- paste0(expected, "-full")
  }
  stopifnot(nrow(x) == 2L, all(x$stage == 6:7), all(expected == label),
            all(x$directions == x$J - 1L), all(is.finite(x$cpu)), all(x$cpu > 0),
            all(x$folds == ifelse(large & !endsWith(label, "-full"), 2L, x$n / 3L)))
  x$peak_MiB <- vapply(paste0(paths, ".log"), rss, numeric(1L))
  reused <- grep("^Reused rows: ", readLines(paste0(paths[2L], ".log")), value = TRUE)
  x$reused <- c(0L, if (length(reused)) as.integer(sub("^Reused rows: ", "", reused)) else NA_integer_)
  timing[[key]] <- data.frame(case = label, replicate = r, x)
  errors[[key]] <- data.frame(case = label, replicate = r,
                              compare(pair[[2L]]$value, pair[[1L]]$value))
  rm(pair)
  invisible(gc())
}
timing <- do.call(rbind, timing)
errors <- do.call(rbind, errors)

summarise <- function(x) {
  med <- function(y) as.numeric(tapply(y, x$stage, median))
  cpu <- med(x$cpu)
  rss <- med(x$peak_MiB)
  elapsed <- med(x$elapsed)
  err <- errors[errors$case == x$case[1L], ]
  ref <- x[x$stage == 6L, ]
  new <- x[x$stage == 7L, ]
  stopifnot(all(ref$replicate == new$replicate))
  data.frame(case = x$case[1L], folds = x$folds[1L], repetitions = nrow(x) / 2L,
             cpu_6a = cpu[1L], cpu_6b = cpu[2L], speedup = cpu[1L] / cpu[2L],
             paired_speedup = median(ref$cpu / new$cpu), reused_rows = median(new$reused),
             elapsed_6a = elapsed[1L], elapsed_6b = elapsed[2L],
             peak_MiB_6a = rss[1L], peak_MiB_6b = rss[2L],
             rss_change_pct = 100 * (rss[2L] / rss[1L] - 1),
             max_abs = max(err$max_abs), max_scaled = max(err$max_scaled))
}
results <- do.call(rbind, lapply(split(timing, timing$case), summarise))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
write.csv(timing, file.path(out, "evaluations.csv"), row.names = FALSE)
write.csv(errors, file.path(out, "agreement.csv"), row.names = FALSE)
write.csv(results, file.path(out, "summary.csv"), row.names = FALSE)
print(results, row.names = FALSE)
if (max(errors$max_scaled) >= 1e-7) stop("Scaled difference exceeds tolerance. See agreement.csv.")
