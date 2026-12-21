# Make a standalone comparison from the CSV summaries, with no browser dependencies.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
out <- args[[1L]]
read_table <- function(name) {
  path <- file.path(out, paste0(name, ".csv"))
  read.csv(path, na.strings = c("", "NA"))
}
fields <- c("fits", "metrics", "profiles", "phases", "checks")
tables <- lapply(setNames(fields, fields), read_table)
d <- read_table("directions")
tables$directions <- merge(aggregate(cbind(dH_cpu, cv_cpu) ~ J + directions, d, median),
                           aggregate(max_diff ~ J + directions, d, max))
tables$solver <- data.frame()
if (file.exists(file.path(out, "solver.csv"))) {
  s <- read_table("solver")
  tables$solver <- merge(
    aggregate(cbind(derivative_loop_pct, cg_pct) ~ J + rank + predictors, s, median),
    aggregate(max_diff ~ J + rank, s, max)
  )
}
# Drop free text from worker logs before embedding the data in HTML.
tables$fits[c("message", "warnings")] <- NULL
json <- jsonlite::toJSON(tables, na = "null", digits = 12L)
stopifnot(!grepl("</script", json, ignore.case = TRUE))
template <- readLines("tools/benchmark-mln/stage5/report-template.html", encoding = "UTF-8")
parts <- strsplit(paste(template, collapse = "\n"), "DATA_HERE", fixed = TRUE)[[1L]]
stopifnot(length(parts) == 2L)
writeLines(paste0(parts[1L], json, parts[2L]), args[2L], useBytes = TRUE)
