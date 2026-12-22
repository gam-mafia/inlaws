# Rscript --vanilla tools/long-strength/summary.R RESULTS [cell IDs]
library("mgcv")
pkgload::load_all(".", export_all = FALSE)
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
source(file.path(here, "design.R"))
source("tools/long-selected/metrics.R")
args <- commandArgs(TRUE)
out <- args[1]
ids <- if (length(args) > 1) args[-1] else strengths$id
stopifnot(dir.exists(out), all(ids %in% strengths$id))

# Both modes receive the same count array, with independent replicates.
# Form differences before taking means or Monte Carlo standard errors.
compare_pair <- function(known, estimated) {
  contrast <- function(a, b, key, comparison) {
    z <- merge(a, b, by = "replicate", suffixes = c(".a", ".b"))
    z <- z[is.finite(z$rate.a + z$rate.b), ]
    stopifnot(nrow(z) > 1L)
    level <- strsplit(key, ".", fixed = TRUE)[[1]]
    delta <- z$rate.b - z$rate.a
    dw <- z$width.b - z$width.a
    de <- z$mse.b - z$mse.a
    keep <- z$clean.a & z$clean.b
    data.frame(
      method = level[1],
      type = level[2],
      target = level[3],
      comparison,
      n = length(delta),
      first = mean(z$rate.a),
      second = mean(z$rate.b),
      change = mean(delta),
      mcse = mcse(delta),
      clean_n = sum(keep),
      clean_change = mean(delta[keep]),
      clean_mcse = mcse(delta[keep]),
      width_change = mean(dw),
      width_mcse = mcse(dw),
      mse_change = mean(de),
      mse_mcse = mcse(de)
    )
  }
  diffs <- lapply(names(known), function(k) {
    contrast(known[[k]], estimated[[k]], k, "estimated - known")
  })
  for (mode in modes) {
    series <- if (mode == "known") known else estimated
    for (k in grep("_sp[.]", names(series), value = TRUE)) {
      diffs[[length(diffs) + 1L]] <- contrast(
        series[[sub("_sp[.]", ".", k)]],
        series[[k]],
        k,
        paste(mode, "adjusted - conditional")
      )
    }
  }
  rows(diffs)
}

# EDF strata depend on the response and are descriptive only.
strata <- function(z) {
  by_target <- function(target) {
    method <- z$status$method
    a <- z$per_draw[[paste(method, "model_sp", target, sep = ".")]]
    a$edf <- z$flags[[if (target == "log_ca") "edf_c" else "edf_b"]][
      a$replicate
    ]
    a <- a[is.finite(a$rate), ]
    rows(lapply(split(a, a$edf < 1.05), function(v) {
      data.frame(
        method,
        target,
        near_linear = v$edf[1] < 1.05,
        n = nrow(v),
        coverage = mean(v$rate),
        rmse = sqrt(mean(v$mse)),
        width = mean(v$width)
      )
    }))
  }
  rows(lapply(c("log_ba", "log_ca"), by_target))
}

# Differences at individual sites, allowing for the paired counts.
site_contrast <- function(a, b) {
  stopifnot(identical(
    a$ref$targets[a$ref$targets != "log_phi"],
    b$ref$targets[b$ref$targets != "log_phi"]
  ))
  common <- intersect(a$idx, b$idx)
  shared <- seq_along(a$ref$values)
  stopifnot(max(abs(a$ref$values - b$ref$values[shared])) < 1e-10)
  extract_sites <- function(o) {
    j <- match(common, o$idx)
    error <- o$errors[shared, j, drop = FALSE]
    se <- o$se$model_sp[shared, j, drop = FALSE]
    list(error = error, hit = abs(error) <= q * se)
  }
  x <- extract_sites(a)
  y <- extract_sites(b)
  keep <- colSums(is.na(x$hit) | is.na(y$hit)) == 0
  delta <- (y$hit - x$hit)[, keep, drop = FALSE]
  de <- (y$error - x$error)[, keep, drop = FALSE]
  n <- ncol(delta)
  se <- function(z) sqrt(rowMeans((z - rowMeans(z))^2) / (n - 1))
  data.frame(
    n,
    change = rowMeans(delta),
    mcse = se(delta),
    bias_change = rowMeans(de),
    bias_mcse = se(de)
  )
}

cell <- function(id) {
  s <- strengths[strengths$id == id, ]
  designs <- setNames(lapply(modes, function(m) make_design(s, m)), modes)
  batch <- read_cell(out, designs$estimated)
  by_method <- function(method) {
    obj <- lapply(designs, function(d) {
      x <- list(fits = lapply(batch$fits, "[[", d$mode), y = batch$y)
      evaluate(d, method, x)
    })
    z <- lapply(designs, function(d) summarise(d, method, obj[[d$mode]]))
    collect <- function(key) {
      rows(lapply(modes, function(m) {
        data.frame(mode = m, z[[m]][[key]])
      }))
    }
    edf <- rows(lapply(modes, function(m) data.frame(mode = m, strata(z[[m]]))))
    delta <- compare_pair(z$known$per_draw, z$estimated$per_draw)
    ref <- subset(
      z$known$points,
      type == "model_sp",
      select = c(method, target, x)
    )
    sites <- cbind(ref, site_contrast(obj$known, obj$estimated))
    list(
      status = collect("status"),
      flags = collect("flags"),
      intervals = collect("intervals"),
      points = collect("points"),
      edf = edf,
      paired = delta,
      sites = sites
    )
  }
  z <- lapply(methods3, by_method)
  cat(id, length(batch$fits), "paired replicates\n")
  flush(stdout())
  lapply(setNames(names(z[[1]]), names(z[[1]])), function(key) {
    a <- rows(lapply(z, "[[", key))
    a$id <- id
    data.frame(amplitude = s$amplitude, a)
  })
}
res <- lapply(ids, cell)
for (key in names(res[[1]])) {
  a <- rows(lapply(res, "[[", key))
  write.csv(a, file.path(out, paste0(key, ".csv")), row.names = FALSE)
  if (key == "paired") {
    print(
      subset(
        a,
        target == "log_ba" &
          type == "model_sp" &
          comparison == "estimated - known",
        select = c(amplitude, method, n, first, second, change, mcse)
      ),
      digits = 4
    )
  }
}
