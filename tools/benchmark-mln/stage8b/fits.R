# Small end-to-end comparison with one estimated smoothing parameter.
# The data and model match the rank-three secondary test.
suppressPackageStartupMessages(library("inlaws"))

mln_fit_data <- function() {
  set.seed(8215)
  n <- 48L
  d <- data.frame(x = runif(n), z = runif(n, -1, 1))
  B <- 0.65 * rbind(a = c(-0.2, 0.3, 0.35), b = c(0.5, 0.05, 0.09),
                    c = c(0, 0, 0), d = c(0.1, -0.5, 0.15),
                    e = c(-0.3, 0.17, -0.1), f = c(-0.1, -0.1, -0.5))
  U <- matrix(rnorm(n * 3L), n)
  mu <- cbind(sin(6 * d$x), -0.1, 0, 0.25 * d$z, -0.2, 0.1)
  logits <- mu + tcrossprod(U, B)
  N <- sample(95:145, n, replace = TRUE)
  d$y <- t(vapply(seq_len(n), function(i) {
    drop(rmultinom(1L, N[i], exp(logits[i, ])))
  }, integer(6L)))
  colnames(d$y) <- rownames(B)
  d
}

mln_fit_study <- function(levels = 3:5, sizes = c(128L, 512L, 1024L, 2048L)) {
  d <- mln_fit_data()
  designs <- rbind(data.frame(method = "product", order = c(11L, 7L)),
                   data.frame(method = rep("sparse", length(levels)), order = levels),
                   data.frame(method = rep("nested", length(levels)), order = levels),
                   data.frame(method = rep("qmc", length(sizes)), order = sizes))
  reference <- NULL
  covariance <- function(g) multinomial_logistic_normal_covariance(g)[1L, , ]
  run <- function(i) {
    message("Fitting ", designs$method[i], " ", designs$order[i])
    method <- designs$method[i]
    order <- designs$order[i]
    ans <- data.frame(method, order, points = NA_integer_, degree = NA_integer_, seconds = NA_real_,
                      convergence = NA_character_, iterations = NA_integer_,
                      sp = NA_real_, relative_sp = NA_real_, max_abs_coef = NA_real_,
                      max_abs_mean = NA_real_, max_abs_cov = NA_real_, relative_cov = NA_real_,
                      loglik = NA_real_, loglik11 = NA_real_, delta_loglik11 = NA_real_,
                      max_abs_logmass = NA_real_, warnings = "", error = "")
    alerts <- character()
    start <- NULL
    failure <- tryCatch(withCallingHandlers({
      rule <- switch(method, product = NULL, sparse = mln_sparse_rule(3L, order),
                     nested = mln_sparse_rule(3L, order, nested = TRUE),
                     qmc = mln_qmc_rule(3L, order, degree = 8L))
      ans$degree <- if (method == "qmc") rule$degree else NA_integer_
      ans$points <- if (is.null(rule)) order^3 else nrow(rule$nodes)
      family <- multinomial_logistic_normal(5L, sigma = 0, rank = 3L, refcat = "c",
        factor_nodes = if (is.null(rule)) order else 7L, ncv_block_size = Inf)
      if (!is.null(rule)) family <- mln_with_rule(family, rule)
      form <- multinomial_logistic_normal_formula(y ~ 1, family)
      form[[1L]] <- y ~ s(x, k = 4)
      form[[3L]] <- ~ z
      gc()
      start <- proc.time()[["elapsed"]]
      fit <- gam(form, family = family, data = d, method = "REML",
                 optimizer = c("outer", "bfgs"))
      ans$seconds <- proc.time()[["elapsed"]] - start
      if (length(fit$outer.info$conv)) ans$convergence <- fit$outer.info$conv
      if (length(fit$outer.info$iter)) ans$iterations <- fit$outer.info$iter
      stopifnot(length(fit$sp) == 1L, length(fit$l) == 1L)
      ans$sp <- unname(fit$sp)
      ans$loglik <- fit$l
      stopifnot(is.finite(ans$loglik), is.finite(ans$sp), ans$sp > 0,
                all(is.finite(coef(fit))))
      if (i == 1L) {
        stopifnot(ans$convergence == "full convergence")
        reference <<- fit
      }

      # Rescore a candidate at its own fitted coefficients using the
      # reference family's production likelihood and the same contrasts.
      f <- reference$family
      stopifnot(identical(fit$family$loading.map, f$loading.map),
                identical(fit$family$refcat, f$refcat))
      evaluate <- function(family) {
        family$ll(d$y, NULL, NULL, NULL, family, eta = fit$linear.predictors)$l0
      }
      own <- evaluate(fit$family)
      common <- evaluate(f)
      stopifnot(abs(sum(own) - fit$l) < 1e-7, all(is.finite(common)))
      ans$max_abs_logmass <- max(abs(own - common))
      ans$loglik11 <- sum(common)
      ans$delta_loglik11 <- ans$loglik11 - reference$l
      ans$relative_sp <- ans$sp / unname(reference$sp) - 1
      ans$max_abs_coef <- max(abs(coef(fit) - coef(reference)))
      ans$max_abs_mean <- max(abs(fit$linear.predictors[, 1:5] -
                                  reference$linear.predictors[, 1:5]))
      V <- covariance(reference)
      delta <- covariance(fit) - V
      ans$max_abs_cov <- max(abs(delta))
      ans$relative_cov <- norm(delta, "F") / norm(V, "F")
      NULL
    }, warning = function(w) {
      alerts <<- c(alerts, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = identity)
    if (inherits(failure, "error")) {
      if (i == 1L) stop(failure)
      ans$error <- conditionMessage(failure)
      if (!is.null(start) && is.na(ans$seconds))
        ans$seconds <- proc.time()[["elapsed"]] - start
    }
    ans$warnings <- paste(unique(alerts), collapse = " | ")
    ans
  }
  do.call(rbind, lapply(seq_len(nrow(designs)), run))
}
