# Is the effect of the near-boundary NCV and QNCV choices material? Hold the
# fitting grid fixed and vary only the smoothing parameter.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage8d/small.R")
out <- commandArgs(trailingOnly = TRUE)[1L]
a <- read.csv(file.path(out, "fits.csv"))
b <- read.csv(file.path(out, "stress-NCV.csv"))
q <- read.csv(file.path(out, "stress-QNCV.csv"))
sp <- subset(rbind(a, b, q), rank == 5 & method %in% c("NCV", "QNCV"))
sp <- sp[!duplicated(sp[c("method", "level")]), ]
d <- high_data(5L)
f <- multinomial_logistic_normal(5L, sigma = 0, rank = 5L, sparse_level = 5L,
                                   anchors = letters[2:6])
form <- multinomial_logistic_normal_formula(y ~ 1, f)
form[[1L]] <- y ~ s(x, k = 4)
reference <- list()
fits <- lapply(seq_len(nrow(sp)), function(i) {
  message("Fixed smoothing parameter ", sp$sp[i])
  g <- gam(form, family = f, data = d, method = "REML", optimizer = "efs",
           sp = sp$sp[i], control = gam.control(nthreads = 2L))
  stopifnot(length(g$sp) == 0L)
  p <- predict(g, type = "response")
  j <- g$smooth[[1L]]
  method <- sp$method[i]
  if (sp$level[i] == 5L) reference[[method]] <<- p
  stopifnot(!is.null(reference[[method]]))
  data.frame(method, source = if (sp$level[i] == 7) "product7" else paste0("L", sp$level[i]),
     sp = sp$sp[i], edf = sum(g$edf[j$first.para:j$last.para]),
     max_response_change = max(abs(p - reference[[method]])))
})
results <- do.call(rbind, fits)
print(results)
write.csv(results, file.path(out, "sensitivity.csv"), row.names = FALSE)
