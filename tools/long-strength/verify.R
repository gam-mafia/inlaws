# Rscript --vanilla tools/long-strength/verify.R RESULTS [cell IDs]
# Refit the first paired draw with the package likelihood and postprocessing.
library("mgcv")
pkgload::load_all(".", export_all = FALSE)
source("tools/long-strength/design.R")
source("tools/long-strength/rising.R")
# Check both the per-category and repeated total-count cases across
# every integer count in the study, including exact zeros.
for (order in 0:3) {
  sizes <- rep(0:60, times = 7)
  la <- rep(c(-10, -2, 0, log(2), log(12), 5, 10), each = 61)
  stopifnot(identical(
    small_counts(la, sizes, order),
    original(la, sizes, order)
  ))
  for (m in c(0, 1, 60)) {
    fixed <- rep(log(12), 241)
    count <- rep(m, 241)
    stopifnot(identical(
      small_counts(fixed, count, order),
      original(fixed, count, order)
    ))
  }
}
args <- commandArgs(TRUE)
out <- args[1]
ids <- if (length(args) > 1L) args[-1L] else strengths$id
stopifnot(dir.exists(out), all(ids %in% strengths$id))

# Direct log mass, including the multinomial coefficient. Rows of eta
# are in the original group-major order for both fits and deletions.
mass <- function(y, eta) {
  count <- matrix(y, ncol = 3, byrow = TRUE)
  p <- exp(matrix(eta[, 1L], ncol = 3, byrow = TRUE))
  phi <- exp(eta[seq(1L, nrow(eta), 3L), 2L])
  shape <- phi * p / rowSums(p)
  n <- rowSums(count)
  sum(lgamma(n + 1) + lgamma(phi) - lgamma(phi + n)) +
    sum(lgamma(shape + count) - lgamma(shape) - lgamma(count + 1))
}

# Differentiate both selected log multipliers by independent fixed refits.
perturb <- function(G, nei, m) {
  cv <- m$method != "REML"
  held <- function(f) attr(f$NCV, "eta.cv")
  analytic <- rbind(m$db.drho, t(m$outer.info$grad), attr(m$NCV, "deta.cv"))
  n <- length(coef(m))
  h <- .001
  difference <- vapply(
    1:2,
    function(j) {
      value <- function(delta) {
        sp <- m$sp * exp((1:2 == j) * delta)
        f <- gam(
          G = G,
          method = m$method,
          sp = sp,
          nei = if (cv) nei,
          control = gam.control(epsilon = 1e-12)
        )
        stopifnot(
          !length(f$sp),
          max(abs(log(f$full.sp / sp))) < 1e-8,
          all(f$linear.predictors[, 2L] == log(12))
        )
        if (cv) {
          stopifnot(all(held(f)[, 2L] == log(12)))
        }
        c(coef(f), as.numeric(f$gcv.ubre), held(f))
      }
      (value(h) - value(-h)) / (2 * h)
    },
    numeric(nrow(analytic))
  )
  error <- abs(difference - analytic)
  c(
    db = max(error[seq_len(n), ]),
    criterion = max(error[n + 1L, ]),
    held = if (cv) max(error[-seq_len(n + 1L), ]) else NA_real_
  )
}

check <- function(id, mode) {
  z <- readRDS(file.path(out, paste0(id, "_00001.rds")))
  s <- strengths[strengths$id == id, ]
  d <- make_design(s, mode)
  set.seed(s$seed)
  stopifnot(identical(z$s, s), z$idx[1L] == 1L, identical(z$y[[1L]], draw(d)))
  G <- d$G
  G$y <- G$mf$y <- z$y[[1L]]
  do.call(
    rbind,
    lapply(methods3, function(method) {
      ref <- z$fits[[1L]][[mode]][[method]]
      m <- gam(G = G, method = method, nei = if (method != "REML") d$nei)
      fit <- record_fit(m, mode)
      stopifnot(
        is.null(ref$error),
        identical(m$method, method),
        isTRUE(m$family$qapprox) == (method == "QNCV")
      )
      err <- function(key) {
        a <- ref[[key]]
        b <- fit[[key]]
        stopifnot(
          length(a) > 0L,
          identical(dim(a), dim(b)),
          length(a) == length(b)
        )
        max(abs(a - b))
      }
      fd <- if (mode == "known") perturb(G, d$nei, m) else rep(NA_real_, 3)
      data.frame(
        id,
        mode,
        method,
        coefficient = err("b"),
        log_sp = max(abs(log(ref$sp / fit$sp))),
        covariance = max(vapply(
          c("P", "E", "W", "Vsp", if (method != "REML") c("J", "alpha")),
          err,
          0
        )),
        edf = err("smooth"),
        log_mass = abs(m$l - mass(m$y, m$linear.predictors)),
        held_mass = if (method == "NCV") {
          abs(as.numeric(m$NCV) + mass(m$y, attr(m$NCV, "eta.cv")))
        } else {
          NA_real_
        },
        db = fd[1],
        criterion = fd[2],
        held = fd[3],
        row.names = NULL
      )
    })
  )
}

tab <- do.call(
  rbind,
  lapply(ids, function(id) {
    do.call(rbind, lapply(modes, function(mode) check(id, mode)))
  })
)
write.csv(tab, file.path(out, "verification.csv"), row.names = FALSE)
print(tab, digits = 4)
stopifnot(
  nrow(tab) == 6L * length(ids),
  all(is.finite(as.matrix(tab[4:8]))),
  all(is.na(tab$held_mass) == (tab$method != "NCV")),
  all(is.na(tab$db) == (tab$mode != "known")),
  all(is.na(tab$criterion) == (tab$mode != "known")),
  all(is.na(tab$held) == (tab$mode != "known" | tab$method == "REML")),
  max(as.matrix(tab[4:9]), na.rm = TRUE) < 1e-7,
  max(as.matrix(tab[10:12]), na.rm = TRUE) < 1e-4
)
