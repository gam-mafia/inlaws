# Reproduce the first confirmed case of separation with ordinary gam().
# A direction that leaves observed c sites unchanged and lowers the c
# logit elsewhere increases the likelihood at every finite coefficient.
library("mgcv")
pkgload::load_all(".", export_all = FALSE)
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
source(file.path(here, "design.R"))
source(file.path(here, "support.R"))
out <- commandArgs(TRUE)[1]
flags <- read.csv(file.path(out, "flags.csv"))
selected <- subset(flags, id == "dm_rare_31" & separated & valid)
if (!nrow(selected)) {
  message("No separated fits in this batch")
  quit(status = 0)
}
s <- subset(settings, id == "dm_rare_31")
d <- design_data(s)
i <- selected$replicate[1L]
set.seed(s$seed)
for (k in seq_len(i)) {
  y <- draw(d)
}
h <- separation(d$x, d$z)
j <- which.max(drop(crossprod(h, y[, 3])))
direction <- h[, j]
stopifnot(max(abs(direction[y[, 3] > 0])) < 1e-10, all(direction < 1e-10))
idx <- which(colSums(abs(d$Xc)) > 0)
step <- numeric(length(d$beta))
step[idx] <- qr.solve(d$Xc[, idx], direction)
stopifnot(
  max(abs(d$Xc %*% step - direction)) < 1e-10,
  max(abs(d$Xb %*% step)) < 1e-10,
  max(abs(d$Z %*% step)) < 1e-10
)

g <- data.frame(
  id = rep(seq_len(d$n), each = 3),
  taxon = factor(rep(letters[1:3], d$n)),
  x = rep(d$x, each = 3),
  z = rep(d$z, each = 3),
  count = c(t(y))
)
g$xb <- g$x * (g$taxon == "b")
g$xc <- g$x * (g$taxon == "c")
g$zb <- g$z * (g$taxon == "b")
g$zc <- g$z * (g$taxon == "c")
fam <- dirmult_long(g$id, g$taxon)
notes <- character()
fit <- withCallingHandlers(
  gam(
    list(count ~ taxon + xb + xc + zb + zc, ~z),
    data = g,
    method = "REML",
    family = fam
  ),
  warning = function(w) {
    notes <<- c(notes, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
notes <- c(notes, unlist(fit$warn))
stopifnot(isTRUE(fit$long.separated), any(grepl("Logit separation", notes)))
cat("Replicate", i, "warnings", length(notes), "\n")
print(notes)
print(data.frame(estimate = coef(fit), se = sqrt(diag(vcov(fit)))))
z <- readRDS(file.path(out, paste0("fits_", s$id, ".rds")))
cat("Difference vs reused setup", max(abs(z$beta[i, ] - coef(fit))), "\n")
print(data.frame(x = d$x, z = d$z, y)[y[, 3] > 0, ])
write.csv(g, file.path(out, "separation-example.csv"), row.names = FALSE)
X <- model.matrix(fit)
distance <- c(0, 1, 2, 4, 8, 16, 32, 64)
ll <- vapply(
  distance,
  function(t) {
    fam$ll(g$count, X, d$beta + t * step, rep(1, nrow(g)), fam)$l
  },
  0
)
print(data.frame(distance, ll))
stopifnot(all(diff(ll) > 0))
