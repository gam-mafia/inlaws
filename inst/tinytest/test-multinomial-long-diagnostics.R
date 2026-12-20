source("helpers.R", local = TRUE)

# Neither whole groups nor the cells of a group are in category order.
i <- c(5, 2, 7, 11, 3, 10, 4, 12, 1, 8, 6, 9)
group <- factor(rep(c("C", "A", "B", "D"), each = 3))[i]
category <- factor(rep(c("c", "a", "b"), 4))[i]
y <- c(0, 5, 3, 2, 1, 0, 4, 3, 6, 0, 2, 9)[i]
wt <- rep(c(0.5, 1, 0, 2), each = 3)[i]
eta <- c(1, 2, -1, 0, 1, 2, -3, -2, 0, 4, 3, 3)[i]
total <- ave(y, group, FUN = sum)
p <- exp(eta) / ave(exp(eta), group, FUN = sum)
family <- multinomial_long(group = group, category = category)
d <- family$gratia_diagnostics(eta, wt, 1, y, eta)
expect_true(!d$independent && d$joint_available && !d$continuous)
expect_true(is.null(d$qf) && is.null(dim(d$mean)))
expect_numeric_equal(d$mean, total * p, 1e-12)
expect_numeric_equal(d$variance, total * p * (1 - p), 1e-12)
for (lower in c(TRUE, FALSE)) for (log_p in c(TRUE, FALSE)) {
  expect_numeric_equal(d$cdf(y, log_p, lower),
                       pbinom(y, total, p, log.p = log_p, lower.tail = lower), 1e-12)
  expect_numeric_equal(d$cdf_left(y, log_p, lower),
                       pbinom(y - 1, total, p, log.p = log_p, lower.tail = lower), 1e-12)
}
expect_numeric_equal(d$cdf(0), dbinom(0, total, p), 1e-12)
expect_identical(d$cdf_left(y + 0.5), d$cdf(y))

# A group shift to every logit leaves probabilities and joint draws unchanged.
shift <- rep(c(1000, -900, 20, -40), each = 3)[i]
shifted <- family$gratia_diagnostics(matrix(eta + shift), 1, 1, y, NULL)
expect_numeric_equal(shifted$mean, d$mean, 1e-12)
set.seed(119)
draw <- d$rd()
set.seed(119)
expect_identical(shifted$rd(), draw)
expect_true(is.null(dim(draw)) && all(draw == floor(draw) & draw >= 0))
expect_identical(ave(draw, group, FUN = sum), total)
expect_numeric_equal(d$diagnostic_residuals(draw, "response"), draw - total * p, 1e-12)

# The fitted model returns one joint deviance residual per group.
# The diagnostic factory instead supplies one signed residual per margin.
object <- list(family = family, y = y, prior.weights = wt,
               fitted.values = eta, linear.predictors = rep(0, length(y)))
contribution <- 2 * wt * y * log(pmax(1, y) / (total * p))
joint <- sqrt(ave(contribution, group, FUN = sum)[family$index$row[, 1L]])
res <- family$residuals(object, "deviance")
expect_length(res, nlevels(group))
expect_numeric_equal(res, joint, 1e-12)
response <- y - total * p
pearson <- sqrt(wt) * response / sqrt(total * p * (1 - p))
expect_numeric_equal(family$residuals(object, "response"), response, 1e-12)
expect_numeric_equal(family$residuals(object, "pearson"), pearson, 1e-12)
expect_numeric_equal(d$diagnostic_residuals(y, "pearson"), pearson, 1e-12)
loss <- dbinom(y, total, y / total, log = TRUE) - dbinom(y, total, p, log = TRUE)
expect_numeric_equal(d$diagnostic_residuals(y, "deviance"),
                     sign(response) * sqrt(2 * wt * loss), 1e-12)
expect_error(family$gratia_diagnostics(eta, wt, 1, y[-1], eta), "count")
expect_error(family$gratia_diagnostics(eta, wt, 1, y, eta[-1]), "logit")

# A single two-category group can have an almost certain category. Keep
# the reflected binomial tail even when the fitted probability rounds to one.
binary <- multinomial_long(c(1, 1), factor(c("b", "a")))
rare <- binary$gratia_diagnostics(c(40, 0), NULL, 1, c(3e9, 0), NULL)
tail <- pbinom(0, 3e9, plogis(-40), lower.tail = FALSE, log.p = TRUE)
expect_numeric_equal(rare$cdf_left(c(3e9, 0), log_p = TRUE)[1], tail, 1e-12)
expect_true(all(rare$variance > 0))
expect_true(sum(rare$rd()) == 3e9)

# Check residual dispatch and the fitted count distribution via the public API.
dat <- data.frame(y, group, category, wt)
fit <- gam(y ~ category, family = family, weights = wt, data = dat, method = "REML")
expect_numeric_equal(sum(residuals(fit)^2), deviance(fit), 1e-10)
expect_numeric_equal(residuals(fit, type = "response"),
                     y - total * predict_multinomial_long(fit), 1e-10)
