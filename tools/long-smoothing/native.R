# From the Inlaws checkout
# Rscript --vanilla tools/long-smoothing/native.R OUTPUT 400 2
# The existing study supplies the three scenarios, RNG seeds and responses.
# The same counts are fitted under each smoothing criterion.
source("tools/long-jackknife-study.R")
methods <- c("NCV", "QNCV", "REML")
cases <- subset(design, label %in% c("pilot", "extra_b", "extra_c"))

one_fit <- function(i, method, G, nei, sim, setting) {
  warnings <- character()
  G$mf$y <- G$y <- sim$counts[, i]
  row <- data.frame(
    label = setting$label,
    replicate = i,
    method,
    sp = NA_real_,
    edf = NA_real_,
    loss = NA_real_,
    mse = NA_real_,
    contrast_mse = NA_real_,
    coverage = NA_real_,
    width = NA_real_,
    convergence = "",
    warnings = "",
    error = "",
    clean = FALSE,
    criterion = NA_real_,
    smoothing_variance = NA_real_
  )
  columns <- paste0("beta", seq_len(ncol(G$X)))
  row[columns] <- NA_real_
  ans <- tryCatch(
    withCallingHandlers(
      {
        fit <- if (method == "REML") {
          gam(G = G, method = "REML")
        } else {
          gam(G = G, method = method, nei = nei)
        }
        stopifnot(
          length(fit$sp) == 1L,
          !isFALSE(fit$converged),
          all(is.finite(coef(fit))),
          all(fit$y == G$y),
          !is.null(fit$Vc),
          fit$method == method
        )
        if (method != "REML") {
          stopifnot(identical(fit$jackknife.scale, "probability"))
        }
        warnings <- c(warnings, unlist(fit$warn))
        p <- predict_multinomial_long(fit)
        phat <- matrix(p, ncol = 3L, byrow = TRUE)
        stopifnot(
          all(is.finite(p)),
          min(p) > 0,
          max(abs(rowSums(phat) - 1)) < 1e-10
        )
        # Expected excess negative log mass of a new composition over the
        # multinomial evaluated at the true mean. The coefficient of log(p)
        # in the joint log mass is the count, whose expectation is N * truth.
        truth <- sim$truth
        loss <- setting$total * rowSums(truth * log(truth / phat))
        error <- phat - truth
        e <- error[, 3L] - error[, 1L]
        a <- which(sim$data$taxon == "a")
        D <- p * (G$X - rowsum(p * G$X, sim$data$id)[sim$data$id, ])
        C <- D[a + 2L, ] - D[a, ]
        V <- vcov(fit, unconditional = TRUE)
        # NCV and QNCV use a whole-group probability-scale jackknife. REML
        # retains its model-based covariance. All include smoothing uncertainty.
        h <- qnorm(.975) * sqrt(rowSums((C %*% V) * C))
        stopifnot(all(is.finite(h)))
        site <- cbind(
          loss = loss,
          mse = rowMeans(error^2),
          contrast_mse = e^2,
          coverage = abs(e) <= h,
          width = 2 * h,
          bias = e
        )
        row$sp <- as.numeric(fit$sp)
        row$edf <- sum(fit$edf)
        row[c(
          "loss",
          "mse",
          "contrast_mse",
          "coverage",
          "width"
        )] <- as.list(colMeans(site)[1:5])
        row$convergence <- if (is.null(fit$outer.info$conv)) {
          "unavailable"
        } else {
          fit$outer.info$conv
        }
        row$criterion <- as.numeric(fit$gcv.ubre)
        row$smoothing_variance <- sum(diag(V - vcov(fit)))
        row[columns] <- as.list(unname(coef(fit)))
        list(row = row, site = site)
      },
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      row$error <- conditionMessage(e)
      list(row = row, site = NULL)
    }
  )
  ans$row$warnings <- paste(unique(warnings), collapse = " | ")
  ans$row$clean <- !nzchar(ans$row$error) &&
    !nzchar(ans$row$warnings) &&
    ans$row$convergence == "full convergence"
  ans
}

main <- function() {
  results <- locations <- list()
  for (j in seq_len(nrow(cases))) {
    setting <- cases[j, ]
    sim <- generate(setting, reps)
    d <- sim$data
    d$y <- sim$counts[, 1L]
    G <- gam(
      y ~ taxon + s(x, by = v, bs = "cr", k = 6, pc = 0.5),
      data = d,
      family = multinomial_long(d$id, d$taxon),
      knots = list(x = seq(0, 1, length.out = 6L)),
      method = "NCV",
      fit = FALSE
    )
    nei <- long_nei(
      d$id,
      d$taxon,
      jackknife = TRUE,
      jackknife_scale = "probability"
    )
    for (method in methods) {
      id <- paste(setting$label, method)
      start <- proc.time()[["elapsed"]]
      fits <- parallel::mclapply(
        seq_len(reps),
        one_fit,
        method = method,
        G = G,
        sim = sim,
        nei = nei,
        setting = setting,
        mc.cores = workers,
        mc.set.seed = FALSE
      )
      stopifnot(!any(vapply(fits, inherits, logical(1), "try-error")))
      rows <- do.call(rbind, lapply(fits, "[[", "row"))
      valid <- rows$error == ""
      if (!any(valid)) {
        stop(rows$error[1L])
      }
      avg <- Reduce("+", lapply(fits[valid], "[[", "site")) / sum(valid)
      results[[id]] <- rows
      locations[[id]] <- data.frame(
        label = setting$label,
        method,
        x = unique(d$x),
        n = sum(valid),
        avg
      )
      write.csv(
        do.call(rbind, results),
        file.path(out, "native.csv"),
        row.names = FALSE
      )
      write.csv(
        do.call(rbind, locations),
        file.path(out, "native-sites.csv"),
        row.names = FALSE
      )
      cat(
        id,
        sum(valid),
        "fits,",
        sum(rows$clean),
        "clean,",
        sum(rows$edf[valid] < 3.05),
        "near linear, coverage",
        mean(rows$coverage[valid]),
        "elapsed",
        round(proc.time()[["elapsed"]] - start, 2),
        "s\n"
      )
      flush.console()
    }
  }
}
main()
