# Cross-check the study's first draw against fresh, ordinary formula fits.
library("mgcv")
pkgload::load_all(".", export_all = FALSE)
source("tools/long-selected/design.R")
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:2, dir.exists(args[1]))
out <- if (length(args) == 2) args[2] else args[1]
dir.create(out, recursive = TRUE, showWarnings = FALSE)

check <- function(i) {
  s0 <- settings[i, ]
  d <- study_design(s0)
  z <- readRDS(file.path(args[1], paste0(d$id, "_00001.rds")))
  set.seed(d$seed)
  stopifnot(identical(z$s, s0), z$idx[1] == 1, identical(z$y[[1]], draw(d)))
  g <- data.frame(
    id = rep(seq_len(d$n), each = 3),
    taxon = factor(rep(letters[1:3], d$n)),
    x = rep(d$x, each = 3),
    v = rep(c(0, 0, 1), d$n),
    u = rep(c(0, 1, 0), d$n),
    y = z$y[[1]]
  )
  form <- y ~ taxon + s(x, by = v, bs = "cr", k = 6, pc = 0.5)
  if (d$two) {
    form <- update(form, . ~ . + s(x, by = u, bs = "cr", k = 6, pc = 0.5))
  }
  if (d$dm) {
    form <- list(form, ~1)
  }
  family <- if (d$dm) dirmult_long else multinomial_long
  predict_p <- if (d$dm) predict_dirmult_long else predict_multinomial_long
  row_c <- which(g$taxon == "c")
  checks <- list()
  for (method in methods3) {
    saved <- z$fits[[1]][[method]]
    V <- covariances(saved)
    t <- targets(d, saved$b)
    D <- t$L[d$n + seq_len(d$n), , drop = FALSE]
    scales <- if (method == "REML") {
      "model"
    } else {
      c("model", "coefficient", "probability")
    }
    for (scale in scales) {
      nei <- if (scale != "model") {
        long_nei(g$id, g$taxon, jackknife = TRUE, jackknife_scale = scale)
      }
      fit <- gam(
        form,
        data = g,
        family = family(g$id, g$taxon),
        method = method,
        nei = nei,
        knots = list(x = seq(0, 1, length.out = 6))
      )
      stopifnot(
        identical(fit$method, method),
        isTRUE(fit$family$qapprox) == (method == "QNCV"),
        is.null(fit$long.jackknife) == (scale == "model"),
        !is.null(fit$Vc),
        !is.null(fit$V.sp),
        !is.null(saved$W)
      )
      for (uc in c(FALSE, TRUE)) {
        key <- if (uc) paste0(scale, "_sp") else scale
        pred <- predict_p(fit, se.fit = TRUE, unconditional = uc)
        se <- sqrt(rowSums((D %*% V[[key]]) * D))
        checks[[length(checks) + 1L]] <- data.frame(
          id = d$id,
          method,
          covariance = key,
          log_sp = max(abs(log(fit$sp / saved$sp))),
          coefficient = max(abs(coef(fit) - saved$b)),
          covariance_error = max(abs(vcov(fit, unconditional = uc) - V[[key]])),
          raw_error = if (scale == "model") {
            NA_real_
          } else {
            max(abs(long_jackknife_covariance(fit) - saved$J))
          },
          p_c = max(abs(as.matrix(pred$fit)[row_c, 1] - t$value[, "p_c"])),
          se_c = max(abs(as.matrix(pred$se.fit)[row_c, 1] - se))
        )
      }
    }
  }
  do.call(rbind, checks)
}
checks <- do.call(rbind, lapply(seq_len(nrow(settings)), check))
write.csv(checks, file.path(out, "verification.csv"), row.names = FALSE)
stopifnot(all(
  is.na(checks$raw_error) == startsWith(checks$covariance, "model")
))
errors <- vapply(checks[-(1:3)], max, 0, na.rm = TRUE)
print(errors)
stopifnot(nrow(checks) == 14 * nrow(settings), max(errors) < 1e-7)
