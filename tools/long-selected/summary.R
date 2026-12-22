# Rscript --vanilla tools/long-selected/summary.R RESULTS [cell IDs]
library("mgcv")
pkgload::load_all(".", export_all = FALSE)
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
source(file.path(here, "design.R"))
source(file.path(here, "analyse.R"))
args <- commandArgs(TRUE)
out <- args[1]
ids <- if (length(args) > 1) args[-1] else settings$id
stopifnot(dir.exists(out), all(ids %in% settings$id))
source(file.path(here, "metrics.R"))

# Each difference uses the same successful replicates for both alternatives.
compare <- function(id, all) {
  series <- do.call(c, unname(lapply(all, "[[", "per_draw")))
  contrast <- function(a, b) {
    v <- merge(series[[a]], series[[b]], by = "replicate")
    ok <- is.finite(v$rate.x + v$rate.y)
    av <- function(x) mean(x[ok])
    se <- function(x) mcse(x[ok])
    data.frame(
      id,
      first = a,
      second = b,
      n = sum(ok),
      coverage = av(v$rate.x - v$rate.y),
      mcse = se(v$rate.x - v$rate.y),
      width = av(v$width.x - v$width.y),
      width_mcse = se(v$width.x - v$width.y),
      mse = av(v$mse.x - v$mse.y),
      mse_mcse = se(v$mse.x - v$mse.y)
    )
  }
  pairs <- list()
  for (a in names(series)) {
    parts <- strsplit(a, ".", fixed = TRUE)[[1]]
    method <- parts[1]
    type <- parts[2]
    peers <- character()
    if (endsWith(type, "_sp")) {
      peers <- sub("_sp[.]", ".", a)
    }
    if (!startsWith(type, "model")) {
      peers <- c(
        peers,
        sub(
          type,
          if (endsWith(type, "_sp")) "model_sp" else "model",
          a,
          fixed = TRUE
        )
      )
    }
    if (method != "REML" && startsWith(type, "model")) {
      peers <- c(peers, sub(method, "REML", a))
    }
    if (method == "QNCV") {
      peers <- c(peers, sub("QNCV", "NCV", a))
    }
    if (startsWith(type, "probability")) {
      peers <- c(peers, sub("probability", "coefficient", a))
    }
    for (b in peers) {
      pairs[[length(pairs) + 1L]] <- contrast(a, b)
    }
  }
  rows(pairs)
}

cell <- function(id) {
  d <- study_design(settings[settings$id == id, ])
  batch <- read_cell(out, d)
  res <- lapply(methods3, function(m) summarise(d, m, evaluate(d, m, batch)))
  results <- list(paired = compare(id, res))
  for (k in c("flags", "intervals", "status", "points")) {
    results[[k]] <- rows(lapply(res, "[[", k))
  }
  cat(id, length(batch$fits), "replicates\n")
  flush(stdout())
  results
}
cells <- lapply(ids, cell)
for (key in names(cells[[1]])) {
  z <- rows(lapply(cells, "[[", key))
  write.csv(z, file.path(out, paste0(key, ".csv")), row.names = FALSE)
}
