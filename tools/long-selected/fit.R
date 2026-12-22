# Rscript --vanilla tools/long-selected/fit.R OUTPUT [2000] [8] [cell IDs]
library("mgcv")
pkgload::load_all(".", export_all = FALSE)
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
source(file.path(here, "design.R"))
args <- commandArgs(TRUE)
out <- args[1]
reps <- if (length(args) > 1) as.integer(args[2]) else 2000L
workers <- if (length(args) > 2) as.integer(args[3]) else 1L
if (.Platform$OS.type == "windows") {
  workers <- 1L
}
ids <- if (length(args) > 3) args[-(1:3)] else settings$id
stopifnot(
  length(args) > 0,
  nzchar(out),
  reps >= 10L,
  workers >= 1L,
  all(ids %in% settings$id)
)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
capture.output(sessionInfo(), file = file.path(out, "session.txt"))

one_fit <- function(G, method, nei) {
  notes <- character()
  ans <- tryCatch(
    withCallingHandlers(
      {
        m <- gam(G = G, method = method, nei = if (method != "REML") nei)
        notes <- c(notes, unlist(m$warn))
        if (isFALSE(m$converged)) {
          notes <- c(notes, "Not converged")
        }
        stopifnot(
          identical(m$method, method),
          length(m$sp) == length(G$sp),
          identical(as.numeric(G$y), as.numeric(m$y))
        )
        extract(m)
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
  d <- study_design(s)
  G <- setup(d)
  set.seed(s$seed)
  draws <- replicate(reps, draw(d), simplify = FALSE)
  begin <- proc.time()[["elapsed"]]
  job <- function(i) {
    G$y <- G$mf$y <- draws[[i]]
    setNames(
      lapply(methods3, function(method) one_fit(G, method, d$nei)),
      methods3
    )
  }
  # Checkpoint independent batches. Resume only from matching batches in
  # the same output directory, keeping the simulation order fixed.
  for (start in seq(1, reps, by = 200)) {
    idx <- start:min(start + 199L, reps)
    path <- file.path(out, sprintf("%s_%05d.rds", s$id, start))
    if (file.exists(path)) {
      z <- readRDS(path)
      stopifnot(
        identical(z$s, s),
        identical(z$idx, idx),
        identical(z$y, draws[idx])
      )
      next
    }
    ans <- parallel::mclapply(idx, job, mc.cores = workers, mc.set.seed = FALSE)
    stopifnot(!any(vapply(ans, inherits, TRUE, "try-error")))
    batch <- list(s = s, idx = idx, y = draws[idx], fits = ans)
    saveRDS(batch, paste0(path, ".tmp"), compress = FALSE)
    stopifnot(file.rename(paste0(path, ".tmp"), path))
    fits <- do.call(c, ans)
    cat(
      s$id,
      max(idx),
      "draws,",
      sum(vapply(fits, function(f) !is.null(f$error), TRUE)),
      "errors in batch,",
      round(proc.time()[["elapsed"]] - begin, 1),
      "s\n"
    )
    flush(stdout())
  }
}
for (id in ids) {
  run(settings[settings$id == id, ])
}
