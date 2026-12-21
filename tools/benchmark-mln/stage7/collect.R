# Rscript --vanilla tools/benchmark-mln/stage7/collect.R SUMMARY_DIR RUN_DIR ...
# Compare each threaded trial with the single-threaded trial for that replicate.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2L, all(dir.exists(args[-1L])))
out <- args[1L]
rx <- "^(30-105|70-180)-mln[012]-(reml|q?ncv)-[0-9]+-[0-9]+[.](rds|log)$"
files <- list.files(args[-1L], pattern = rx, full.names = TRUE)
stems <- unique(sub("[.](rds|log)$", "", files))
stopifnot(length(stems) > 0L, !anyDuplicated(basename(stems)))
if (!all(file.exists(paste0(stems, ".log")), file.exists(paste0(stems, ".rds"))))
  stop("Every evaluation must have both an RDS file and a worker log")
groups <- split(stems, sub("-[0-9]+$", "", basename(stems)))

rss <- function(path) {
  line <- grep("maximum resident set size", readLines(path), ignore.case = TRUE, value = TRUE)
  stopifnot(length(line) == 1L)
  # macOS time -l reports bytes. GNU time -v reports KiB.
  bytes <- if (grepl("kbytes", line, fixed = TRUE)) as.numeric(sub(".*: *", "", line)) * 1024 else
    as.numeric(sub(" .*", "", trimws(line)))
  stopifnot(is.finite(bytes), bytes > 0)
  bytes / 2^20
}

compare <- function(x, ref, method) {
  components <- if (method == "reml") c("l", "l0", "lb", "lbb", "d1H") else
    c("score", "gradient", "Vg", "eta", "deta", "l", "l0", "lb", "lbb", "dH")
  stopifnot(identical(names(x), components), identical(names(ref), components))
  # Compare Hessian derivatives one matrix at a time.
  difference <- function(a, b) {
    stopifnot(length(a) > 0L, length(a) == length(b), identical(dim(a), dim(b)),
              is.list(a) == is.list(b))
    if (is.list(a)) return(apply(mapply(difference, a, b), 1L, max))
    stopifnot(is.numeric(a), is.numeric(b))
    delta <- abs(a - b)
    c(max_abs = max(delta), max_scaled = max(delta / (1 + abs(b))))
  }
  errors <- t(mapply(difference, x, ref))
  exact <- mapply(identical, x, ref, MoreArgs = list(num.eq = FALSE))
  stopifnot(all(is.finite(errors)))
  data.frame(component = components, exact, errors, row.names = NULL)
}

timing <- errors <- list()
for (key in names(groups)) {
  paths <- groups[[key]]
  counts <- as.integer(sub("^.*-", "", basename(paths)))
  if (length(paths) < 2L || !1L %in% counts || anyDuplicated(counts))
    stop("Missing baseline or parallel run, or duplicate thread count in ", key)
  label <- sub("-[0-9]+$", "", key)
  r <- as.integer(sub("^.*-", "", key))
  for (j in order(counts)) {
    z <- readRDS(paste0(paths[j], ".rds"))
    x <- z$stats
    stopifnot(nrow(x) == 1L, x$threads == counts[j],
              paste(x$J, x$n, paste0("mln", x$rank), x$method, sep = "-") == label,
              x$directions == x$J - 1L, is.finite(x$cpu), x$cpu > 0,
              is.finite(x$elapsed), x$elapsed > 0,
              x$folds == if (x$method == "reml") 0L else if (x$J == 70L) 2L else x$n / 3)
    x$peak_MiB <- rss(paste0(paths[j], ".log"))
    id <- basename(paths[j])
    timing[[id]] <- data.frame(case = label, replicate = r, x)
    if (x$threads == 1L) {
      ref <- z$value
      base <- x
    } else {
      stopifnot(x$backend == base$backend, x$block == base$block, x$V_diff == base$V_diff)
      errors[[id]] <- data.frame(case = label, replicate = r, threads = x$threads,
                                 compare(z$value, ref, x$method))
    }
    rm(z)
  }
  rm(ref)
  invisible(gc())
}
timing <- do.call(rbind, timing)
errors <- do.call(rbind, errors)
stopifnot(length(unique(timing$backend)) == 1L)
summarise <- function(x) {
  label <- x$case[1L]
  count <- x$threads[1L]
  ref <- timing[timing$case == label & timing$threads == 1L, ]
  ref <- ref[match(x$replicate, ref$replicate), ]
  err <- errors[errors$case == label & errors$threads == count, ]
  data.frame(case = label, backend = x$backend[1L], threads = count,
             folds = x$folds[1L], repetitions = nrow(x),
             elapsed_1 = median(ref$elapsed), elapsed = median(x$elapsed),
             speedup = median(ref$elapsed) / median(x$elapsed),
             paired_speedup = median(ref$elapsed / x$elapsed),
             cpu_1 = median(ref$cpu), cpu = median(x$cpu),
             peak_MiB_1 = median(ref$peak_MiB), peak_MiB = median(x$peak_MiB),
             rss_change_pct = 100 * (median(x$peak_MiB) / median(ref$peak_MiB) - 1),
             exact = all(err$exact), max_abs = max(err$max_abs), max_scaled = max(err$max_scaled))
}
parallel <- timing[timing$threads != 1L, ]
results <- do.call(rbind, lapply(split(parallel, paste(parallel$case, parallel$threads)), summarise))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
write.csv(timing, file.path(out, "evaluations.csv"), row.names = FALSE)
write.csv(errors, file.path(out, "agreement.csv"), row.names = FALSE)
write.csv(results, file.path(out, "summary.csv"), row.names = FALSE)
print(results, row.names = FALSE)
if (max(errors$max_scaled) >= 1e-7) stop("Scaled difference exceeds tolerance. See agreement.csv.")
if (!all(errors$exact)) warning("Results differ from exact equality. See agreement.csv.")
