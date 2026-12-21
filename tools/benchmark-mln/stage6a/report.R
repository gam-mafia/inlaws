# Render the archived results without loading any fitted models.
# Rscript --vanilla tools/benchmark-mln/stage6a/report.R RESULTS_DIR OUTPUT.html
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
read_table <- function(x) read.csv(file.path(args[1L], paste0(x, ".csv")))
fits <- read_table("fits-comparison")
fit_err <- read_table("fits-agreement")
evals <- read_table("evaluations")
eval_err <- read_table("agreement")
evals$case <- with(evals, paste(J, n, paste0("mln", rank), method, sep = "-"))
replay <- read_table("replay")
prefix <- read_table("prefix")

errors <- function(err, n) {
  groups <- split(err, err$component)
  stopifnot(length(groups) == n, all(is.finite(err$max_abs)), all(is.finite(err$max_scaled)))
  lapply(groups, function(x) c(max(x$max_abs), max(x$max_scaled)))
}
label <- function(rank, method, taxa = NULL) {
  paste0(if (length(taxa)) paste0(taxa, " taxa · ") else "",
         c("Common SD", "One factor", "Two factors")[rank + 1L], " · ", toupper(method))
}
build <- function(variant, stage) {
  fit <- lapply(which(fits$implementation == "stage5"), function(i) {
    id <- fits[i, ]
    x <- subset(fits, model == id$model & method == id$method)
    x <- x[match(c("stage5", variant), x$implementation), ]
    err <- subset(fit_err, model == id$model & method == id$method &
                    implementation == variant)
    stopifnot(!anyNA(x), nrow(err) == 14L)
    list(label = label(as.integer(sub("mln", "", id$model)), id$method),
         cpu = x$cpu, elapsed = x$seconds, peak_MiB = x$peak_MiB,
         info = paste(x$iter, collapse = " / "), err = errors(err, 14L))
  })
  stages <- c(4L, stage)
  evaluation <- lapply(sort(unique(evals$case)), function(key) {
    x <- subset(evals, case == key & stage %in% stages)
    err <- subset(eval_err, case == key & stage == stages[2L])
    stopifnot(length(unique(x$stage)) == 2L, nrow(err) == 5L * nrow(x))
    med <- function(y) as.numeric(tapply(y, x$stage, median))
    list(label = label(x$rank[1L], x$method[1L], x$J[1L]),
         cpu = med(x$cpu), cv_cpu = med(x$cv_cpu), peak_MiB = med(x$peak_MiB),
         elapsed = med(x$elapsed), info = x$folds[1L], err = errors(err, 10L))
  })
  blocked <- subset(replay, is.finite(block))
  rp <- blocked[match(stages, blocked$stage), ]
  p <- prefix[match(stages, prefix$stage), ]
  stopifnot(length(fit) == 6L, length(evaluation) == 6L, !anyNA(rp), !anyNA(p))
  list(fit = fit, eval = evaluation,
       stats = list(cpu = p$fit_cpu, solver = rp$deletion_pct,
                    regen = rp$regenerated_pct[2L], share = p$deletion_pct))
}
data <- list(ordered = build("stage6a", 6L), reordered = build("reordered", 5L),
             reps = length(unique(evals$replicate)))
if (file.exists(file.path(args[1L], "allocations.csv"))) {
  alloc <- read_table("allocations")
  group <- strsplit(alloc$key, "-", fixed = TRUE)
  rank <- as.integer(sub("mln", "", vapply(group, "[", "", 3L)))
  taxa <- vapply(group, "[", "", 1L)
  alloc$label <- label(rank, alloc$method, taxa)
  data$allocations <- alloc
}
json <- jsonlite::toJSON(data, auto_unbox = TRUE, digits = 14L)
stopifnot(!grepl("</script", json, ignore.case = TRUE))
template <- readLines("tools/benchmark-mln/stage6a/report-template.html", encoding = "UTF-8")
parts <- strsplit(paste(template, collapse = "\n"), "DATA_HERE", fixed = TRUE)[[1L]]
stopifnot(length(parts) == 2L)
writeLines(paste0(parts[1L], json, parts[2L]), args[2L], useBytes = TRUE)
