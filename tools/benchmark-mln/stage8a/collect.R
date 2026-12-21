# Inputs are the individual time logs and RDS files from fit.R and worker.R.
suppressPackageStartupMessages(library("inlaws"))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
dir.create(args[2L], showWarnings = FALSE, recursive = TRUE)
write <- function(x, name) {
  write.csv(x, file.path(args[2L], paste0(name, ".csv")), row.names = FALSE)
}
read <- function(name) readRDS(file.path(args[1L], paste0(name, ".rds")))
rss <- function(name) {
  lines <- readLines(file.path(args[1L], paste0(name, ".log")))
  line <- grep("maximum resident set size", lines, ignore.case = TRUE, value = TRUE)
  stopifnot(length(line) == 1L)
  bytes <- if (grepl("kbytes", line, fixed = TRUE)) as.double(sub(".*: *", "", line)) * 1024 else
    as.double(sub(" .*", "", trimws(line)))
  stopifnot(is.finite(bytes), bytes > 0)
  bytes / 2^20
}

fit <- read("fit")
g <- fit$fit
stopifnot(identical(g$outer.info$conv, "full convergence"), g$family$rank == 3L,
          g$optimizer[1L] == "efs", length(g$sp) == 29L)
time <- fit$time
timing <- data.frame(mode = "fit", J = ncol(g$y), n = nrow(g$y), rank = 3L,
                     p = g$family$nlp, order = 2L, nodes = g$family$factor_nodes,
                     threads = g$family$nthreads, elapsed = time[["elapsed"]],
                     cpu = sum(time[1:2]), peak_MiB = rss("fit"))
timing <- rbind(timing, cbind(read("hessian-7")$stats, peak_MiB = rss("hessian-7")))
agreement <- list()
for (m in c(7L, 11L)) {
  key <- paste(c("whole", "sliced"), m, sep = "-")
  a <- read(key[1L])
  b <- read(key[2L])
  stopifnot(identical(names(a$value), names(b$value)),
            identical(a$stats[2:8], b$stats[2:8]))
  timing <- rbind(timing, cbind(a$stats, peak_MiB = rss(key[1L])),
                  cbind(b$stats, peak_MiB = rss(key[2L])))
  agreement[[as.character(m)]] <- do.call(rbind, lapply(names(a$value), function(k) {
    x <- a$value[[k]]
    y <- b$value[[k]]
    stopifnot(identical(dim(x), dim(y)), identical(length(x), length(y)))
    data.frame(nodes = m, component = k, max_abs = max(abs(x - y)),
               max_scaled = max(abs(x - y) / (1 + abs(x))))
  }))
}
agreement <- do.call(rbind, agreement)
stopifnot(all(agreement$max_scaled < 1e-8))
print(timing, row.names = FALSE)
print(agreement, row.names = FALSE)
write(timing, "timings")
write(agreement, "agreement")

# Keep the axis alignment common to the scores and their uncertainties.
U <- fit$sim$U
B <- fit$sim$B
z <- multinomial_logistic_normal_scores(g, rotation = "procrustes", target = B)
L <- multinomial_logistic_normal_loadings(g, rotation = "procrustes", target = B)
write(data.frame(sample = rep(seq_len(nrow(U)), 3L),
                 axis = rep(1:3, each = nrow(U)), truth = c(U),
                 estimate = c(z$mean), conditional_sd = c(z$sd)), "scores")
write(data.frame(category = rep(rownames(L), 3L), axis = rep(1:3, each = nrow(B)),
                 truth = c(scale(B, scale = FALSE)),
                 estimate = c(scale(L, scale = FALSE))), "loadings")
