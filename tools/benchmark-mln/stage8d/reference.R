# Compare native packed derivatives with the R reference at matched rules.
suppressPackageStartupMessages(library("inlaws"))
out <- commandArgs(trailingOnly = TRUE)[1L]
eval_mass <- getFromNamespace(".mln_deriv", "inlaws")
study <- function(r, level) {
  previous <- options(inlaws.mln.stage = 0L)
  on.exit(options(previous))
  f <- multinomial_logistic_normal(r + 1L, rank = r, sparse_level = level, nodes = 9L)
  f$nthreads <- 2L
  y <- rbind(c(0, 2, 3, 1, 4, 0, 2)[seq_len(r + 2L)])
  eta <- rbind(0.18 * sin(seq_len(f$nlp)))
  eta[1L, r + 2L] <- log(0.25)
  reference <- eval_mass(y, eta, 1.3, f, 3L)
  options(inlaws.mln.stage = 8L)
  native <- eval_mass(y, eta, 1.3, f, 3L)
  error <- vapply(c("l0", "l1", "l2", "l3"), function(k)
    max(abs(native[[k]] - reference[[k]])), numeric(1L))
  stopifnot(max(error) < 1e-8)
  data.frame(rank = r, level, as.list(error))
}
grid <- expand.grid(rank = 4:5, level = 4:6)
errors <- do.call(rbind, Map(study, grid$rank, grid$level))
print(errors)
write.csv(errors, file.path(out, "reference.csv"), row.names = FALSE)
