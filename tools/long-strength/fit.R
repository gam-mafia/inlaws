# Rscript --vanilla tools/long-strength/fit.R OUTPUT [1000] [8] [cell IDs]
library("mgcv")
pkgload::load_all(".", export_all = FALSE)
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
source(file.path(here, "design.R"))
source(file.path(here, "rising.R"))
args <- commandArgs(TRUE)
out <- args[1]
n <- if (length(args) > 1) as.integer(args[2]) else 1000L
workers <- if (length(args) > 2) as.integer(args[3]) else 8L
if (.Platform$OS.type == "windows") {
  workers <- 1L
}
ids <- if (length(args) > 3) args[-(1:3)] else strengths$id
stopifnot(
  length(args) > 0,
  nzchar(out),
  n >= 2,
  workers >= 1,
  all(ids %in% strengths$id)
)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
capture.output(sessionInfo(), file = file.path(out, "session.txt"))

one_fit <- function(G, mode, method, nei) {
  notes <- character()
  ans <- tryCatch(
    withCallingHandlers(
      {
        m <- gam(G = G, method = method, nei = if (method != "REML") nei)
        notes <- c(
          notes,
          unlist(m$warn),
          if (isFALSE(m$converged)) "Not converged"
        )
        stopifnot(
          identical(m$method, method),
          length(m$sp) == 2,
          identical(as.numeric(G$y), as.numeric(m$y))
        )
        record_fit(m, mode)
      },
      warning = function(w) {
        notes <<- c(notes, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) list(error = conditionMessage(e))
  )
  ans$warning <- paste(unique(notes), collapse = " | ")
  ans
}

run <- function(s) {
  designs <- setNames(lapply(modes, function(mode) make_design(s, mode)), modes)
  stopifnot(identical(designs$known$truth, designs$estimated$truth))
  models <- lapply(designs, function(d) study_setup(setup(d)))
  set.seed(s$seed)
  y <- replicate(n, draw(designs$estimated), simplify = FALSE)
  job <- function(i) {
    lapply(setNames(modes, modes), function(mode) {
      G <- models[[mode]]
      G$y <- G$mf$y <- y[[i]]
      lapply(setNames(methods3, methods3), function(method) {
        one_fit(G, mode, method, designs[[mode]]$nei)
      })
    })
  }
  begin <- proc.time()[["elapsed"]]
  for (start in seq(1L, n, by = 100L)) {
    idx <- start:min(n, start + 99L)
    path <- file.path(out, sprintf("%s_%05d.rds", s$id, start))
    if (file.exists(path)) {
      z <- readRDS(path)
      stopifnot(
        identical(z$s, s),
        identical(z$idx, idx),
        identical(z$y, y[idx])
      )
      next
    }
    fits <- parallel::mclapply(
      idx,
      job,
      mc.cores = workers,
      mc.set.seed = FALSE
    )
    stopifnot(!any(vapply(fits, inherits, TRUE, "try-error")))
    batch <- list(s = s, idx = idx, y = y[idx], fits = fits)
    saveRDS(batch, paste0(path, ".tmp"), compress = FALSE)
    stopifnot(file.rename(paste0(path, ".tmp"), path))
    errors <- unlist(lapply(fits, function(pair) {
      lapply(pair, function(a) lapply(a, "[[", "error"))
    }))
    cat(
      s$id,
      max(idx),
      "draws,",
      length(errors),
      "fit errors in batch,",
      round(proc.time()[["elapsed"]] - begin, 1),
      "s\n"
    )
    if (length(errors)) {
      print(table(errors))
    }
    flush(stdout())
    if (length(errors) == length(idx) * 6L) stop("All fits failed")
  }
}
for (id in ids) {
  run(strengths[strengths$id == id, ])
}
