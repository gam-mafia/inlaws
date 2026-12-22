# Rscript --vanilla tools/long-fixed-penalty/fit.R OUTPUT [2000] [4]
library("mgcv")
pkgload::load_all(".", export_all = FALSE)
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
source(file.path(here, "design.R"))
source(file.path(here, "oracle.R"))
args <- commandArgs(TRUE)
out <- args[1]
reps <- if (length(args) > 1) as.integer(args[2]) else 2000L
workers <- if (length(args) > 2) as.integer(args[3]) else 1L
if (.Platform$OS.type == "windows") {
  workers <- 1L
}
stopifnot(length(args) > 0, nzchar(out), reps >= 10, workers >= 1)
if (length(list.files(out, pattern = "^fits_.*[.]rds$"))) {
  stop("Use a fresh output directory")
}
dir.create(out, recursive = TRUE, showWarnings = FALSE)
capture.output(sessionInfo(), file = file.path(out, "session.txt"))

one_fit <- function(G, y, d, ref, check) {
  notes <- character()
  ans <- tryCatch(
    withCallingHandlers(
      {
        G$y <- G$mf$y <- y
        m <- gam(G = G, method = "REML", sp = ref$sp)
        notes <- c(notes, unlist(m$warn))
        if (isFALSE(m$converged)) {
          notes <- c(notes, "Not converged")
        }
        stopifnot(
          !length(m$sp),
          length(m$full.sp) == 1L,
          abs(m$full.sp / ref$lambda - 1) < 1e-10,
          identical(as.numeric(m$y), as.numeric(y))
        )
        b <- as.numeric(coef(m))
        Vp <- unname(vcov(m))
        Ve <- unname(vcov(m, freq = TRUE))
        stopifnot(
          all(is.finite(c(b, Vp, Ve))),
          all(diag(Vp) > 0),
          all(diag(Ve) > 0)
        )
        z <- G$family$ll(y, G$X, b, G$w, G$family, deriv = 1L)
        P <- ref$lambda * d$S
        A <- solve(P - z$lbb)
        err <- c(
          step = max(abs(A %*% (z$lb - P %*% b))),
          vp = max(abs(A - Vp)),
          ve = max(abs(-A %*% z$lbb %*% A - Ve)),
          edf = abs(sum(m$edf) + sum(diag(A %*% z$lbb))),
          min_info = min(
            eigen(-z$lbb, symmetric = TRUE, only.values = TRUE)$values
          )
        )
        if (check) {
          # Check the ordinary post-fit callback, and the public predictions.
          full <- d$G
          full$y <- full$mf$y <- y
          f <- gam(G = full, method = "REML", sp = ref$sp)
          stopifnot(max(abs(coef(f) - b)) < 1e-8, max(abs(vcov(f) - Vp)) < 1e-8)
          pred <- if (d$dm) {
            predict_dirmult_long(f, se.fit = TRUE)
          } else {
            predict_multinomial_long(f, se.fit = TRUE)
          }
          t <- targets(d, b)
          j <- seq(3, length(y), 3)
          L <- t$L[d$n + seq_len(d$n), , drop = FALSE]
          se <- sqrt(rowSums((L %*% Vp) * L))
          stopifnot(
            max(abs(as.matrix(pred$fit)[j, 1] - t$value[, 2])) < 1e-8,
            max(abs(as.matrix(pred$se.fit)[j, 1] - se)) < 1e-8
          )
        }
        list(
          b = b,
          Vp = Vp,
          Ve = Ve,
          err = err,
          separated = m$long.separated,
          error = ""
        )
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

run <- function(d, ref, id, draws, seed) {
  G <- d$G
  # Skip the separate, post-fit null optimisation. Verify the ordinary
  # callback on the first replicate of every cell.
  if (d$dm) {
    finish <- G$family$finish
    environment(finish) <- list2env(
      list(.dirmult_null = function(...) NA_real_),
      parent = environment(finish)
    )
    G$family$finish <- finish
  }
  start <- proc.time()[["elapsed"]]
  fits <- parallel::mclapply(
    seq_len(reps),
    function(i) {
      one_fit(G, draws[[i]], d, ref, i == 1L)
    },
    mc.cores = workers,
    mc.set.seed = FALSE
  )
  stopifnot(!any(vapply(fits, inherits, TRUE, "try-error")))
  p <- length(d$beta)
  b <- matrix(NA_real_, reps, p)
  Vp <- Ve <- array(NA_real_, c(p, p, reps))
  flags <- data.frame(
    id = id,
    replicate = seq_len(reps),
    error = vapply(fits, "[[", "", "error"),
    warning = vapply(fits, "[[", "", "warning"),
    separated = NA
  )
  ok <- which(!nzchar(flags$error))
  if (!(1L %in% ok)) {
    stop(id, " initial fit: ", flags$error[1])
  }
  flags[names(fits[[1]]$err)] <- NA_real_
  for (i in ok) {
    f <- fits[[i]]
    b[i, ] <- f$b
    Vp[,, i] <- f$Vp
    Ve[,, i] <- f$Ve
    flags$separated[i] <- f$separated
    flags[i, names(f$err)] <- as.list(f$err)
  }
  saveRDS(
    list(
      id = id,
      model = d$model,
      n = d$n,
      shape = d$shape,
      seed = seed,
      ref = ref,
      b = b,
      Vp = Vp,
      Ve = Ve,
      flags = flags
    ),
    file.path(out, paste0("fits_", id, ".rds"))
  )
  cat(
    id,
    length(ok),
    "finite,",
    sum(nzchar(flags$warning)),
    "warnings,",
    round(proc.time()[["elapsed"]] - start, 1),
    "s\n"
  )
  flush(stdout())
}

for (model in c("mn", "dm")) {
  for (j in 1:3) {
    d <- design(model, c(61, 241, 61)[j], c("curve", "curve", "linear")[j])
    law <- support(d)
    z <- population(d, d$beta, law)
    stopifnot(max(abs(z$g)) < 1e-8, max(abs(z$H - z$B)) < 1e-8)
    if (j == 1) {
      sp <- penalties(d, z$H)
    }
    levels <- if (d$shape == "linear") "strong" else names(sp)
    refs <- lapply(sp[levels], function(s) oracle(d, s, law))
    seed <- 753100L + 10L * d$dm + j
    set.seed(seed)
    draws <- replicate(reps, draw(d), simplify = FALSE)
    for (level in levels) {
      id <- paste(model, d$shape, d$n, level, sep = "_")
      run(d, refs[[level]], id, draws, seed)
    }
  }
}
