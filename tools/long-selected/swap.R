# Follow-up experiment. Exchange the entire selected penalty vector between
# adjacent independent draws. Each draw retains its own response and both
# members use the same fitting criterion for the comparison at fixed sp.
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
workers <- if (length(args) > 1) as.integer(args[2]) else 1L
if (.Platform$OS.type == "windows") {
  workers <- 1L
}
ids <- if (length(args) > 2) args[-(1:2)] else settings$id[settings$n == 61]
stopifnot(
  dir.exists(out),
  all(ids %in% settings$id[settings$n == 61]),
  workers >= 1L
)
mcse <- function(x) sd(x) / sqrt(length(x))
q <- qnorm(.975)

swap <- function(d, method, batch) {
  fits <- lapply(batch$fits, "[[", method)
  G <- setup(d)
  n <- length(fits)
  stopifnot(n %% 2L == 0L)
  X <- list(log_ca = d$X[seq(3, nrow(d$X), 3), , drop = FALSE])
  if (d$two) {
    X$log_ba <- d$X[seq(2, nrow(d$X), 3), , drop = FALSE]
  }
  if (d$dm) {
    X$log_phi <- matrix(d$R, nrow = 1)
  }
  measure <- function(b, P, L) {
    err <- drop(L %*% (b - d$beta))
    se <- sqrt(rowSums((L %*% P) * L))
    stopifnot(all(is.finite(se)), min(se) > 0)
    c(
      coverage = mean(abs(err) <= q * se),
      width = 2 * q * mean(se),
      mse = mean(err^2)
    )
  }
  one <- function(i) {
    f <- fits[[i]]
    donor <- fits[[if (i %% 2) i + 1L else i - 1L]]
    notes <- character()
    ans <- tryCatch(
      withCallingHandlers(
        {
          stopifnot(is.null(f$error), is.null(donor$error))
          G$y <- G$mf$y <- batch$y[[i]]
          m <- gam(G = G, method = "REML", sp = donor$sp)
          notes <- c(notes, unlist(m$warn))
          stopifnot(
            length(m$sp) == 0,
            max(abs(log(m$full.sp / donor$sp))) < 1e-8
          )
          list(
            value = lapply(X, function(L) {
              c(measure(f$b, f$P, L), measure(coef(m), m$Vp, L))
            }),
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
  vals <- parallel::mclapply(
    seq_len(n),
    one,
    mc.cores = workers,
    mc.set.seed = FALSE
  )
  flags <- data.frame(
    id = d$id,
    method,
    replicate = seq_len(n),
    error = vapply(vals, "[[", "", "error"),
    warning = vapply(vals, "[[", "", "warning")
  )
  ok <- !nzchar(flags$error)
  pairs <- which(ok[seq(1, n, 2)] & ok[seq(2, n, 2)])
  stopifnot(length(pairs) > 1L)
  use <- c(rbind(2 * pairs - 1, 2 * pairs))
  results <- lapply(names(X), function(target) {
    x <- vapply(vals[use], function(f) f$value[[target]], numeric(6))
    # Both members of a pair share penalties, so the pair is the
    # independent unit for estimating Monte Carlo uncertainty.
    z <- (x[, seq(1, ncol(x), 2)] + x[, seq(2, ncol(x), 2)]) / 2
    delta <- z[4:6, ] - z[1:3, ]
    data.frame(
      id = d$id,
      method,
      target,
      pairs = length(pairs),
      selected = mean(z[1, ]),
      swapped = mean(z[4, ]),
      change = mean(delta[1, ]),
      mcse = mcse(delta[1, ]),
      width_change = mean(delta[2, ]),
      width_mcse = mcse(delta[2, ]),
      mse_change = mean(delta[3, ]),
      mse_mcse = mcse(delta[3, ])
    )
  })
  list(summary = do.call(rbind, results), flags = flags)
}

results <- list()
for (id in ids) {
  d <- study_design(settings[settings$id == id, ])
  batch <- read_cell(out, d)
  for (method in methods3) {
    r <- swap(d, method, batch)
    results[[length(results) + 1L]] <- r
    print(r$summary, digits = 4)
    flush(stdout())
  }
}
for (key in c("summary", "flags")) {
  tab <- do.call(rbind, lapply(results, "[[", key))
  write.csv(
    tab,
    file.path(out, paste0("swap-", key, ".csv")),
    row.names = FALSE
  )
}
