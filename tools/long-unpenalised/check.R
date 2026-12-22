# Cross-check the abbreviated study fits against ordinary gam() fits.
library("mgcv")
pkgload::load_all(".", export_all = FALSE)
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
source(file.path(here, "design.R"))
out <- commandArgs(TRUE)[1]
check <- function(s) {
  z <- readRDS(file.path(out, paste0("fits_", s$id, ".rds")))
  cases <- readRDS(file.path(out, paste0("case_", s$id, ".rds")))
  i <- which(!vapply(cases, is.null, TRUE))[1L]
  x <- cases[[i]]
  d <- design_data(s)
  set.seed(s$seed)
  for (k in seq_len(i)) {
    y <- draw(d)
  }
  stopifnot(identical(y, x$y), all(rowSums(y) == d$N))
  G <- setup(s, d)
  G$mf$y <- G$y <- c(t(y))
  fit <- gam(G = G, method = "REML")
  b <- coef(fit)
  V <- vcov(fit)
  stopifnot(all(abs(b - z$beta[i, ]) < 1e-7), max(abs(V - z$V[,, i])) < 1e-7)
  p <- cbind(1, exp(drop(d$Xb %*% b)), exp(drop(d$Xc %*% b)))
  p <- p / rowSums(p)
  centre <- p[, 2] * d$Xb + p[, 3] * d$Xc
  D <- rbind(
    -centre * p[, 1],
    (d$Xb - centre) * p[, 2],
    (d$Xc - centre) * p[, 3]
  )
  se <- function(M) sqrt(rowSums((M %*% V) * M))
  as_long <- function(u) c(t(matrix(u, ncol = 3)))
  phat <- as_long(p)
  phat_se <- as_long(se(D))
  if (d$dm) {
    concentration <- exp(drop(d$Z %*% b))
    phat <- cbind(phat, rep(concentration, each = 3))
    phat_se <- cbind(phat_se, rep(concentration * se(d$Z), each = 3))
    pred <- predict_dirmult_long(fit, se.fit = TRUE)
  } else {
    pred <- predict_multinomial_long(fit, se.fit = TRUE)
  }
  data.frame(
    id = s$id,
    replicate = i,
    coef_error = max(abs(b - x$beta)),
    loglik_error = abs(as.numeric(logLik(fit)) - x$ll),
    vcov_error = max(abs(V - x$V)),
    prediction_error = max(abs(pred$fit - phat)),
    se_error = max(abs(pred$se.fit - phat_se))
  )
}
errors <- do.call(
  rbind,
  lapply(seq_len(nrow(settings)), function(j) check(settings[j, ]))
)
write.csv(errors, file.path(out, "checks.csv"), row.names = FALSE)
print(sapply(errors[3:7], max))
stopifnot(max(errors[3:7]) < 1e-6)
