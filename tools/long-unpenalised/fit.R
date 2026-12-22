library("mgcv")
pkgload::load_all(".", export_all = FALSE)
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
source(file.path(here, "design.R"))
args <- commandArgs(TRUE)
out <- args[1L]
reps <- as.integer(args[2L])
workers <- as.integer(args[3L])
stopifnot(nzchar(out), reps >= 10L, workers >= 1L)
if (.Platform$OS.type == "windows") {
  workers <- 1L
}
dir.create(out, recursive = TRUE, showWarnings = FALSE)
extended <- if (length(args) > 3L) as.integer(args[4L]) else reps
stopifnot(extended >= reps)
settings$reps <- ifelse(
  settings$id %in% c("mn_rare_31", "dm_multi_31", "dm_rare_31"),
  extended,
  reps
)
capture.output(sessionInfo(), file = file.path(out, "session.txt"))
fit_one <- function(i, y, G, d) {
  notes <- character()
  ans <- tryCatch(
    withCallingHandlers(
      {
        G$y <- G$mf$y <- c(t(y))
        f <- gam(G = G, method = "REML")
        notes <- c(notes, unlist(f$warn))
        if (isFALSE(f$converged)) {
          notes <- c(notes, "Not converged")
        }
        b <- as.numeric(coef(f))
        V <- unname(vcov(f))
        if (
          length(b) != length(d$beta) ||
            any(!is.finite(c(b, V))) ||
            any(diag(V) <= 0)
        ) {
          stop("Non-finite coefficients or invalid variance")
        }
        if (!isTRUE(all.equal(f$y, G$y, check.attributes = FALSE))) {
          stop("Response mismatch")
        }
        ans <- list(beta = b, V = V, error = "")
        if (i <= 10L) {
          ans$case <- c(
            d[c("id", "dm", "Xb", "Xc", "Z")],
            list(
              replicate = i,
              y = y,
              beta = b,
              V = V,
              ll = as.numeric(logLik(f))
            )
          )
        }
        ans
      },
      warning = function(w) {
        notes <<- c(notes, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) list(error = conditionMessage(e))
  )
  ans$notes <- paste(unique(notes), collapse = " | ")
  ans$empty <- any(colSums(y) == 0)
  ans
}

run <- function(s) {
  reps <- s$reps
  d <- design_data(s)
  G <- setup(s, d)
  # Skip only the separate null-deviance optimisation, after fitting.
  # The private environment belongs to a local copy of the callback.
  if (d$dm) {
    finish <- G$family$finish
    environment(finish) <- list2env(
      list(.dirmult_null = function(...) NA_real_),
      parent = environment(finish)
    )
    G$family$finish <- finish
  }
  start <- proc.time()[["elapsed"]]
  set.seed(s$seed)
  # Generate first so the draws do not depend on parallel scheduling.
  draws <- replicate(reps, draw(d), simplify = FALSE)
  fits <- parallel::mclapply(
    seq_len(reps),
    function(i) fit_one(i, draws[[i]], G, d),
    mc.cores = workers,
    mc.set.seed = FALSE
  )
  stopifnot(!any(vapply(fits, inherits, TRUE, "try-error")))
  p <- length(d$beta)
  beta <- matrix(NA_real_, reps, p, dimnames = list(NULL, names(d$beta)))
  V <- array(NA_real_, c(p, p, reps))
  flags <- data.frame(
    id = s$id,
    replicate = seq_len(reps),
    error = vapply(fits, "[[", "", "error"),
    warning = vapply(fits, "[[", "", "notes"),
    empty = vapply(fits, "[[", TRUE, "empty")
  )
  good <- which(!nzchar(flags$error))
  if (!length(good)) {
    stop("All fits failed ", s$id, " ", flags$error[1])
  }
  for (i in good) {
    beta[i, ] <- fits[[i]]$beta
    V[,, i] <- fits[[i]]$V
  }
  saveRDS(
    lapply(fits[1:10], "[[", "case"),
    file.path(out, paste0("case_", s$id, ".rds"))
  )
  saveRDS(
    list(setting = s, beta = beta, V = V, flags = flags),
    file.path(out, paste0("fits_", s$id, ".rds"))
  )
  cat(
    s$id,
    length(good),
    "finite",
    sum(nzchar(flags$warning)),
    "warned",
    sum(flags$empty),
    "empty",
    round(proc.time()[["elapsed"]] - start, 2),
    "s\n"
  )
  flush.console()
}
for (j in seq_len(nrow(settings))) {
  run(settings[j, ])
}
