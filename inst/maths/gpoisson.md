# GP-1 likelihood and derivatives

The implemented domain is mu > 0 and phi >= 1. Write t = log(phi - 1),
c = phi^(-1/2), b = 1-c, z = c*mu + b*y, and h = logistic(t). Then

    log p = log(mu) + log(c) + (y-1)*log(z) - z - lgamma(y+1).

Evaluation uses `dpois(y, z, log=TRUE) + log(mu) + log(c) - log(z)`
for positive counts, retaining R's stable Poisson calculation. For zero,
log p = -c*mu exactly. At phi=1 the distribution is exactly Poisson.

## Analytic derivatives

The derivatives of c with respect to t are

    c'  = -c*h/2
    c'' = c*(3*h^2/4 - h/2).

Put u=c/z, v=c'*(mu-y)/z. The derivatives used by `Dd` follow from

    L_mu   = 1/mu + (y-1)*u - c
    L_mu^k = (-1)^(k-1)*(k-1)! * (mu^(-k) + (y-1)*u^k), k >= 2
    u_t    = c'*y/z^2
    u_tt   = c''*y/z^2 - 2*u_t*v
    L_t    = -h/2 + (y-1)*v - c'*(mu-y)
    L_tt   = -h*(1-h)/2 + (y-1)*(c''*(mu-y)/z-v^2) - c''*(mu-y).

Differentiating the mu derivatives in t gives all mixed derivatives through
mu order four and t order two (total order at most four). Zero counts are
handled separately to avoid cancellation. No finite differences are used
in fitting. Zero-weight observations are excluded before evaluation.

## Saturated likelihood

For positive y, maximizing in a=c*mu gives

    a^2 - y*c*a - b*y = 0
    a_sat = (y*c + sqrt((y*c)^2 + 4*b*y))/2.

At zero the supremum is zero, attained as mu tends to zero. If S is the
saturated log likelihood, its derivatives are obtained by the envelope theorem:

    S_t  = L_t(mu_sat, t)
    S_tt = L_tt(mu_sat, t) - L_mut(mu_sat, t)^2 / L_mumu(mu_sat, t).

The family deviance is 2*w*(S-L); `ls` returns the weighted sum of S and
its dispersion derivatives. The likelihood constants are retained for AIC.
The extra scale is fixed at one. `fix.family.link()` clones the family
before `bam()` retains references for fitting and AIC calculation.

The latent immigrant count has distribution Poisson(c*mu). Its Fisher
information in mu is c/mu. The observed-data score is the conditional
expectation of the complete-data score given the total count, so c/mu is an
upper bound on observed-data Fisher information. `EDmu2 = 2*w*c/mu` gives
ordinary `bam()` positive working curvature even at zero counts. `EDmu3`
uses the expected complete-data third derivative, and `EDmu2th` is the
derivative of the working curvature with respect to t. At phi=1 the observed
data are Poisson and the working information is exact. The observed
likelihood derivatives, including the log-link curvature used in likelihood
optimization, are retained.

Fixed phi=1 has no internal nuisance coordinate: `getTheta()` returns
`numeric(0)` because mgcv's C interface rejects an infinite coordinate even
when fixed. `getTheta(TRUE)` returns one. Distribution helpers internally
use t=-Inf for the exact Poisson calculation.

## Distribution callbacks

The CDF sums actual probabilities through floor(q) in log-scaled blocks.
Quantiles sum until crossing the requested probability. Neither operation
renormalizes a finite support approximation. Both have a one-million-term
limit and fail explicitly if exhausted. Values at probability zero/one and
zero means are handled directly. Floating-point roundoff can affect extreme
tails near one.

Simulation uses a Poisson branching representation: draw Poisson(a)
immigrants, then independently generate Poisson(b) offspring per individual
until extinction. The sum over generations has the generalized Poisson
law. An explicit generation limit and integer-range checks prevent silent
nonconvergence or overflow. Weights do not change the sampling distribution.

## Signed curvature in GAM neighbourhood deletions

Write a = c*mu. The negative second derivative of an observation's log
likelihood with respect to the log mean, for unit case weight, is

    w2 = a - (y-1)*a*(z-a)/z^2.

This equals mu at phi = 1. For phi > 1 it can be negative. Deleting a
row x from the penalized observed Hessian H requires the one-step system
with matrix H - w2 x'x. A negative w2 therefore requires a Cholesky update.

In mgcv 1.9-5, `Rncv` in `src/ncv.c` tests the sign of `sqrt(abs(w2))`,
which always selects a downdate. Both NCV and QNCV use these deletion
predictors. The development snapshot labelled 1.9-6 tests w2 itself
for the first row in a neighbourhood. The loop over subsequent rows
still tests the unsigned quantity. Hence inlaws restricts deletions
using the size of each group in `nei$a`, independently of `nei$d`.

Before enabling larger groups, verify that the released mgcv corrects
both tests. Extend `tools/secondary-tests/test-gpoisson-ncv.R` to check
paired deletions above unit dispersion against the direct solve in
both orders. The snapshot and the eventual release can share a version
number, so the version alone cannot establish that both tests changed.

## Upstream ML limitation

In mgcv 1.9-4, an entirely unpenalized ML model with negative observed
log-link curvature can enter `MLpenalty1` in `src/gdi.c` with zero-dimensional
penalty range space. Its negative-weight correction calls SVD on a matrix
with zero columns, producing a LAPACK error. REML avoids that ML-only path;
penalized ML models also avoid the zero-dimensional correction. This family
does not change likelihood derivatives to disguise the upstream issue.
