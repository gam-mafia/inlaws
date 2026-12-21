# Render the archived results without any fitted model objects.
# Rscript --vanilla tools/benchmark-mln/stage6c/report.R RESULTS_DIR OUTPUT.html
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
read <- function(x) read.csv(file.path(args[1L], paste0(x, ".csv")))
bench <- read("summary")
fits <- read("fits-comparison")
errors <- read("fits-agreement")
checks <- read("agreement")
alloc <- read("allocations")
profile <- subset(read("profiles"), case == "70-180-mln2")
stopifnot(nrow(bench) == 6L, nrow(fits) == 6L, nrow(alloc) == 6L,
          nrow(checks) == 5L * sum(bench$repetitions))
data <- list(bench = bench, fits = fits, alloc = alloc, profile = profile,
             full = aggregate(max_abs ~ component, errors, max),
             evaluation = aggregate(max_abs ~ component, checks, max))
json <- jsonlite::toJSON(data, auto_unbox = TRUE, digits = 12L)
stopifnot(!grepl("</script", json, ignore.case = TRUE))
template <- readLines("tools/benchmark-mln/stage6c/report-template.html", encoding = "UTF-8")
parts <- strsplit(paste(template, collapse = "\n"), "DATA_HERE", fixed = TRUE)[[1L]]
stopifnot(length(parts) == 2L)
writeLines(paste0(parts[1L], json, parts[2L]), args[2L], useBytes = TRUE)
