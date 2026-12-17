# Omit the same two rows as the missing-data model. For the first
# neighbourhood delete three observations and predict two in reverse
# order. For the second, predict only the middle observation.
d <- d[-c(2, 3), ]
nei <- list(
  a = c(3L, 4L, 5L, 10L, 11L, 12L),
  ma = c(3L, 6L),
  d = c(5L, 3L, 11L),
  md = c(2L, 3L),
  jackknife = FALSE
)
G <- gam(form, family = zipoisson(), data = d, weights = w, fit = FALSE)
setup_penalty <- getFromNamespace("Sl.setup", "mgcv")
reparameterise <- getFromNamespace("Sl.initial.repara", "mgcv")
fit_gam <- getFromNamespace("gam.fit5", "mgcv")
Sl <- setup_penalty(G)
X <- reparameterise(Sl, G$X, both.sides = FALSE)
# Fix both penalties at 2. Start the deletion fits and all numerical
# derivatives from the same full-data REML coefficients.
rho <- rep(log(2), length(G$sp))
gamma <- 1.2
start <- NULL
fit_at <- function(rho, score = "REML", deriv = 1L, quad = FALSE) {
  fam <- G$family
  fam$qapprox <- quad
  fit_gam(
    X,
    G$y,
    rho,
    Sl,
    weights = G$w,
    offset = G$offset,
    family = fam,
    scoreType = score,
    deriv = deriv,
    gamma = gamma,
    nei = nei,
    start = start,
    control = gam.control(epsilon = 1e-10)
  )
}
base <- fit_at(rho, deriv = 2L)
start <- base$coefficients
