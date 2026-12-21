# Multinomial logistic-normal counts

## Latent composition and choice of reference

Each sample has a vector of counts y with positive total N. For J categories
write m for the mean logits, with a zero in position r (the reference).
The other K = J - 1 entries are GAM predictors in response column order.
Let Z_j be independent standard normal variables, drawn afresh for each row.

    R_j = exp(m_j + s_j Z_j)
    S   = sum_j R_j
    p_j = R_j / S
    y | p, N ~ Multinomial(N, p)

The SDs can be fixed. When estimated, log(s_j) is predictor K + g_j,
where g_j assigns category j to a dispersion group. Categories in the
same group share the value of s_j and retain independent Z_j.

Let C have rows e_j - e_r for j different from r. The residual covariance
of the log ratios is

    Sigma = C diag(s^2) C' = diag(s[-r]^2) + s_r^2 11'.

For equal SDs every pairwise log ratio has variance 2s^2. Independent
errors on just the K non-reference logits correspond to s_r = 0.
With two categories only s_1^2 + s_2^2 is identifiable. For J >= 3 an
off-diagonal element of Sigma identifies the reference variance, and
subtracting it from each diagonal recovers the other variances. In a
finite sample the counts may give little information about some of them.

Subtracting a common value from all m_j preserves the conditional
probabilities. Re-expressing a fit with a different reference preserves
the likelihood when SDs stay attached to the original categories. A new
fit with different smooth penalties or covariates on the new contrasts
need not give equivalent estimates.

## Partial pooling of log SDs

Write b for the log SD intercepts. They can represent individual categories
or groups of categories that already share a common SD. Let Z be the
indicator matrix assigning each intercept to one pool. Define

    P = I - Z (Z'Z)^(-1) Z'.

P subtracts the mean log SD of each pool. The pooled fit subtracts
lambda b' P b / 2 from the weighted log likelihood. Every pool has its
own unpenalised mean and all pools share a positive precision lambda.
Equivalently, each within-pool contrast along a unit vector has Gaussian
prior variance 1/lambda on the penalised subspace. The penalty has rank
length(b) minus the number of pools. P is symmetric and idempotent, so
it is also its own square root. A singleton pool contributes no penalty.

The first-order condition for b equates its unpenalised log likelihood
score to lambda P b. The regression tests check this identity to catch
penalties accidentally applied to transformed coefficients or to the
mean predictors. The pool acts across parameters and leaves the residual
covariance formula above unchanged. With a factor, only the independent
log SDs receive this penalty.

## Integrated joint probability

Put q = exp(h). For fixed rates, multiplying the Poisson masses gives

    product_j Pois(y_j | q R_j) = q^N exp(-q S) product_j R_j^y_j / y_j!.

Integrate with respect to dh = dq / q. The integral involving q is
Gamma(N) / S^N. Multiplying by N gives the multinomial mass including its
counting constant. Taking expectations over the independent Z_j gives

    Pr(y | N) = N integral product_j E[Pois(y_j | exp(h) R_j)] dh.

This reduction uses independence of the logit deviations before forming
contrasts. Both levels are one-dimensional. At a fixed quadrature order
M the number of Poisson evaluations per row scales as J M^2. A prior
weight multiplies the resulting log probability and its derivatives once.
The identity requires N > 0 and permits zero counts in any category.

Adaptive Gauss-Hermite integration uses approximate modes and curvatures
for node placement. For a conditional Poisson log rate x at the inner mode,

    x + s^2 exp(x) = h + m + s^2 y.

A change of variable z -> z - c z^2 + c^2 z^3 reduces local skew. The
Jacobian 1 - 2cz + 3c^2 z^2 is positive. Both integrals use normalised
weights after subtracting the largest log weight. The fit checks the
change in individual log masses at a second quadrature order. This can
detect sensitivity to node placement but gives no bound on derivative
error. Fixing every SD at zero uses the grouped multinomial kernel.

## Derivatives of the integrals

The kernel differentiates the integrands and integrates the resulting
derivatives. The mode and grid are numerical devices. Differentiating a
finite sum with moving nodes may give slightly different results.

For one category at a given h write lambda = exp(h + m + s z). With
lambda0 = exp(x) at the mode, put b = 1/(1 + s^2 lambda0) and
a = s lambda0 b. Perturb m by d and log(s) by t. Choose the integration
coordinate so the logit deviation is s(z - a d) and hold a fixed. Then
the perturbed log rate is log(lambda) + b d. Up to additive constants
the perturbed log integrand is

    f(d,t) = y b d - lambda exp(b d) - t - (z - a d)^2 exp(-2t)/2.

This representation avoids large cancellations in the mean score at high
counts. The scores at zero are b(y - lambda) + a z and z^2 - 1. The
mixed second derivative is -2 a z. All higher integrand derivatives in
the code follow by differentiating f with a and b held fixed.

For either integration level, write L = log integral exp(f) and take
expectations with weights proportional to exp(f). Subscripts denote
partial derivatives and u_i = f_i - E[f_i]. The identities used are

    L_i   = E[f_i]
    L_ij  = E[f_ij + u_i u_j]
    L_ijk = E[f_ijk + u_i f_jk + u_j f_ik + u_k f_ij + u_i u_j u_k].

At a fixed h sum the inner log masses. Derivatives involving only one
log SD accumulate over its group, including the reference if applicable.
Mixed derivatives of a mean and a log SD can involve only that mean's
group. Integrating over h creates additional mixed terms across groups.
REML with outer BFGS and neighbourhood cross-validation need third
derivatives for free smoothing parameters. A packed third-order array for
n rows and P predictors has n P(P+1)(P+2)/6 entries. NCV and QNCV
work with blocks of these entries. REML with BFGS uses only contractions
of the third derivatives. EFS needs derivatives through order two.

## One residual factor

For each sample draw U from a standard normal independently of the Z_j.
Let a contain J loadings with a_r = 0. The log rates become

    log R_j = m_j + a_j U + s_j Z_j.

The covariance of C log R is C diag(s^2) C' + (C a)(C a)'. Changing the
reference subtracts the new reference loading from every category. The
unit variance of U fixes the scale. Reversing all loading signs changes
the orientation of the score without affecting the distribution. A
nonzero initial direction is necessary because zero loadings have zero
score. The start uses the leading direction of a centred residual
covariance after removing a preliminary mean fit and accounting for
multinomial sampling variation.

Write L0(y, m, s) for the joint probability from the preceding gamma
integral. The integrated row probability is

    integral phi(u) L0(y, m + a u, s) du.

At fixed u each derivative with respect to a_j equals u times the
corresponding mean derivative. Thus any conditional mixed partial with
k loading indices is the matching conditional partial times u^k. Apply
the log-integral identities above to combine them. The implementation
takes weighted moments up to u^3 and works in packed coordinates so the
expanded third derivative does not have a separate copy for each node.

The additional adaptive rule uses approximate posterior curvature. At
the conditional Poisson modes write lambda_j for the rates and
b_j = 1/(1+s_j^2 lambda_j). With w_j = lambda_j b_j and a_bar the
weighted mean of the loadings using w, the Schur complement for U
after eliminating the common log rate is

    1 + sum_j w_j (a_j - a_bar)^2.

The unit term comes from the prior. This step places the nodes. At each
node the full independent-logit likelihood is evaluated including its
counting constant. When all s_j are zero the conditional likelihood is
exactly multinomial and only the factor integral is needed. The same
normalised weights at the fitted predictors give the conditional mean
and SD of U for an observed sample. Holding the fitted coefficients fixed
omits their uncertainty in these empirical Bayes summaries.

## Multiple residual factors

Write B for the J by r matrix of loadings with a zero reference row and
U for a vector of r independent standard normal variables, with r from 2 to 5.
In the notation above replace a U by B U. The residual log-ratio covariance
is C diag(s^2) C' + (C B)(C B)'. For any orthogonal Q, B Q leaves this
covariance and the joint likelihood unchanged.

The unidentified rotation has r(r-1)/2 degrees of freedom. In the fitted
parameterisation, r selected rows of C B form a lower triangular block.
With three factors, entries (1,2), (1,3) and (2,3) in that block vanish.
A pilot estimate in the centred logit subspace supplies the directions.
Column pivoting on its transpose chooses the contrast with the largest
remaining length after projection off the previously selected directions.
Users can also specify the ordered anchor rows. QR on the transpose of
the selected block rotates the pilot into triangular form. A weak diagonal
element can give locally unstable coordinates, even with full rank
elsewhere. The structural zeros stay fixed during fitting, initialisation
of the null model and neighbourhood deletion.

For one sample, let l(m) denote the independent-logit log mass, evaluated
at mean contrasts m + (C B) u. The log density used to place the
quadrature nodes is l(m) - u'u/2, up to a constant. With A = C B, mean
gradient g and mean Hessian H, its gradient and negative Hessian are

    A' g - u,    I - A' H A.

After safeguarded Newton iteration, write R'R for the negative Hessian
at the mode v. For each product Gauss-Hermite pair (z,w) under N(0,I),
use the location and weight

    u = v + solve(R,z),
    w exp((z'z - u'u)/2) / prod(diag(R)).

This rule approximates the integral of the conditional probabilities.
The mode and curvature only place nodes. Derivatives are obtained by
differentiating the original integral. A partial with respect to B[j,k]
gives u[k] times the corresponding mean partial at fixed u. For mixed
partials, multiply by the product of the associated coordinates of u.
Accumulate the conditional derivatives and their centred products with
the normalised posterior weights. The packed maps share monomials up to
degree three. Including the constant, there are choose(r+3,3) such
monomials, giving 20, 35 and 56 for three, four and five factors. Compare fits at increasing integration orders, as an
accurate log mass alone need not imply accurate third derivatives.

For three to five factors the optional sparse grid uses univariate rules Q0,
Q1 and Q2 with 1, 3 and 9 nodes, respectively. All use standard normal
weights. To extend Q1, let S = Z^2 for Z standard normal. Retain the
squared nodes 0 and 3. Add the three roots of the monic cubic P satisfying
E[S^k (S - 3) P(S)] = 0 for k = 1, 2, 3. Matching the first five moments
of S and splitting each nonzero weight equally across the two signs gives
a nine-point rule exact through degree 15. For the nested Gaussian
construction see [Genz and Keister](https://doi.org/10.1016/0377-0427%2895%2900232-4).

With D0 = Q0, D1 = Q1 - Q0 and D2 = Q2 - Q1 the Smolyak sum is

    sum_{sum(i) <= L} D[i_1] x ... x D[i_r],   i_j in {0,1,2}.

The nested rules introduce 1, 2 and 6 new nodes on each axis. Thus
the sum of coefficients through degree L of (1 + 2 x + 6 x^2)^r
counts candidate points. Sum the weights at each point, discarding
cancellations relative to the sum of absolute contributions there.
For example at r = 5, L = 5 there are 4713 candidates. Each point with
two new level-two nodes and three zeros gets a factor of
1 + 3 (2/3 - 1) = 0 from the three zero coordinates. This removes
choose(5,2) times 6^2 = 360 points. Apply the same mode and curvature transform as for
the product rule to the remaining points.

| Factors | Level 4 | Level 5 | Level 6 | Product with 7 per axis |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 297 | 513 | full 9-point product | 343 |
| 4 | 753 | 1809 | 3537 | 2401 |
| 5 | 1561 | 4353 | 11673 | 16807 |

If t_j denotes the signed contribution of a node to a mass,
normalise its absolute value on the log scale first. Restore signs and
divide by the net fraction sum(t_j) / sum(abs(t_j)). Stop if this
fraction is nonfinite or no greater than the square root of double
precision machine epsilon. The signed derivative calculation uses the
same centred moments. Report posterior score covariances with the
default positive product weights. Finite signed measures need not have
positive semidefinite covariance.

For r factors, m product nodes per axis give m^r terms. Even the conditional
third derivatives for a single observation can be large. For 70 categories
and one shared SD, the 11^3 by choose(72,3) array takes about 606 MiB.
For large rules split the sum into disjoint slices with masses M_b.
Each slice uses normalised weights to form the derivatives of log M_b.
Then apply the same log-sum derivative identities to the slice log masses,
using weights M_b / sum_b M_b. This includes the between-slice score
covariance and third-order terms. At this step all derivatives are in the
full predictor coordinates. No loading multipliers are needed. Apply the
case weight only after the final merge.

For sparse grids, order positive terms before negative terms and split
at the sign change. Evaluate a slice with positive absolute weights.
When merging a negative slice, subtract its contribution by giving its
mass a negative sign. Each prefix that includes every positive term has
mass at least as large as the final mass. Check the net fraction over
the entire rule too. The NCV cache uses the actual node count. The
fixed signs are shared across observations and passes of a fit.

The native calculation targets 2^22 doubles for the largest conditional
derivative matrix in a slice. Keep smaller rules together when merging
would require comparable storage for the two inputs, their stacked copy
and the result. This target is separate from the NCV cache and the packed
third derivatives of the marginal likelihood.

The score mean and covariance are the weighted first moment and central
second moment of u. If B is reported as B Q, a row of scores is reported
as u' Q and its covariance as Q' V Q. Changing the reporting reference
subtracts a common vector from every row of B. Computing principal axes,
unnormalised varimax or an orthogonal Procrustes alignment after centring
the columns over all J categories makes these rotations independent of
that choice. Principal directions need not be stable at nearly tied
singular values.

For J categories and G log SD predictors the total number of predictors
is P = (J-1)(1+r) + G - r(r-1)/2. With 70 categories, r = 2, one common
SD and 105 samples, a single third derivative array is about 1.17 GiB.
For r = 3, P = 274 and the same array takes about 2.71 GiB.
Extended Fellner-Schall smoothing avoids forming this array.

## Computational details for the coefficient fit

In the independent-logit integral the cubic transformation has Jacobian
`J(t) = 1 + t (3 t - 2) = 3 (t - 1/3)^2 + 2/3`. Subtract the largest
log weight excluding this factor, exponentiate, then multiply by J(t)
before normalisation. Retain the log-Jacobian for counts above 100,000
or a joint log mass at the inner mode below log(DBL_MIN), where rounding
can affect the centred moments.

With zero independent variation, the conditional model is multinomial.
For totals up to 100,000, compute its counting constant once per sample.
For each shifted logit vector, exclude a maximum before computing the
log normaliser and use `-expm1(log p)` for the complement. The conditional
Hessian is `N (p p' - diag(p))` on the non-reference coordinates. Retain
probabilities and their complements and reconstruct its packed entries
for at most 64 nodes at a time. This avoids an array with one column
per pair and one row per sample and node. Eight independent sums within
each block use the same reduction tree for all thread counts. Larger
totals retain the conditional binomial calculation. Third derivatives
continue to use the original packed or contracted kernels.

### EFS initialisation

For four or five factors with free smoothing parameters, mgcv chooses
the initial smoothing parameters using the usual initial Hessian.
For the first penalised coefficient solve, the pilot automatically uses
the current reparameterised design and penalty S and the smaller product
rule described below. Keep offsets, weights, log SD groups and anchors
unchanged. A user-supplied coefficient start takes precedence.

Write g and H for the unpenalised score and Hessian. Take up to 12
Newton steps using the gradient g - S b and information S - H.
Scale each coordinate by the inverse square root of the absolute
information diagonal, flooring the diagonal scale at one millionth of
the largest absolute information entry. Floor eigenvalues of the scaled
information at 0.01. Bound the maximum coordinate change by two and
halve the step up to six times to increase the penalised log likelihood.
Stop for a predicted gain below the tolerance or a rejected step.

Compare the proposed and original starts using the requested quadrature
and the same penalty. Use the proposal only for a finite improvement.
On numerical failure retain the original start. mgcv then runs the full
optimisation. As with other multivariate likelihoods, changing starting
values can change the local optimum. Compare loading covariances as well
as smoothing parameters because entire columns may reverse sign.

## Null deviance

After smoothness selection, fit a separate unpenalised intercept for
each predictor, including free loadings and log SDs. Keep the case
weights, offsets, reference category, fixed SDs, SD groups and anchor
locations. Partial pooling applies only to the fitted model. The null
deviance is minus twice this intercept-only log likelihood. When the
only variation is multinomial sampling and offsets vanish, weighted
pooled counts give the optimum directly.

For r positive, a preliminary BFGS fit uses an adaptive positive
product of m = 5 nodes for one factor or m = 3 per axis for two or
more. Cap each independent-logit integration rule at nine nodes.
Skip this pilot if the requested factor rule has fewer than twice
m^r points. The reduced rule supplies only a starting vector b.

Back on the requested quadrature rule, sum the weighted gradients
and Hessians over samples. Factor the observed information at b as
R'R. Reuse this triangular factor while updating the full-rule score
g and log likelihood l. Each step solves

    R' v = g,     R delta = v,     b <- b + delta.

In the local quadratic model v'v estimates twice the gain at the
optimum. Accept the full-rule deviance when v'v is at most
1e-12 (sum of weights + abs(l)). Both sides scale with the weights.
Require a positive definite information matrix with reciprocal condition
estimate for R of at least 1e-6. Allow up to five updates, each of at
most 0.25 in any coordinate, with nondecreasing log likelihood. On
failure, restart BFGS from the original null initialisation using
the requested integration rule. No estimated sample score enters this
calculation. The sensitivity check on the fitted GAM is unchanged.

## Direct REML traces

Let D_i map coefficients to predictors for sample i, V be the inverse
penalized Hessian and b_s the coefficient derivative with respect to
log smoothing parameter s. For the weighted third log likelihood
derivatives T_i, define

    A_i = D_i V D_i'
    v_ia = sum_bc T_iabc A_ibc.

The trace of V times the derivative of the log likelihood Hessian is
sum_i v_i' D_i b_s. All smoothing parameters share the same v_i.
Pack the ordinary upper triangle of A_i using the Hessian order. Terms
off the diagonal enter a symmetric contraction twice. A shared design
column contributes to each predictor that uses it.

For one integration step with a fixed symmetric matrix A, let g be
the conditional score centred at its posterior mean, H the conditional
Hessian and T the conditional third derivatives. Contracting the
log-integral identity above before averaging gives

    v = E[T:A + g {tr(A H) + g' A g} + 2 H A g].

Use this identity at both the log-rate and factor integration steps.
At a factor node let B map a conditional score to its expanded score,
including the loading derivatives. The node's contribution from the
conditional third derivatives is B times the conditional contraction
with B' A B. The remaining terms use expanded scores and Hessians.
Apply the observation weight once, after integrating. For fixed zero
independent dispersion the conditional model is multinomial. Writing
p for its non-reference probabilities, the contraction is

    -N (diag(p) - p p') (diag(A) - 2 A p).

Here diag(A) denotes a vector. Evaluate the diagonal of the multinomial
covariance using accurate complements from the log probabilities.

This calculation replaces a cubic array with a vector per observation
and quadratic workspaces at each integration step. The design products,
Hessian and smoothing directions also require storage. Keep the same
adaptive integration batches as the packed path because several Newton
stopping tests are shared across observations.

## Parallel integration

The family reads `nthreads` and `ncv.threads` from `mgcv::gam.control()`
at fit setup. Use `nthreads` for the ordinary likelihood and REML
derivatives. Use `ncv.threads` for the additional derivative pass
requested by NCV and QNCV, any regeneration of third derivatives and
the held-out NCV likelihood. The neighbourhood deletion solver remains
serial. Each limit defaults to one. Neither changes global OpenMP settings.

OpenMP divides independent rows of the conditional likelihood between
workers. Compute the adaptive modes in the original Newton groups and
evaluate log factorials on the R thread. Each worker uses a private
quadrature workspace and writes a disjoint set of rows. A conditional
call with any count above 100,000 uses R's Poisson log mass for tail
accuracy and stays on the R thread.

At a factor node block, the workers share read-only conditional
derivatives. They divide the packed Hessian and third derivative columns
by first index, interleaving long and short slices. Each sum uses the
original node order. The direct REML trace still combines the Hessian
and scores in one thread after the parallel Hessian step. The family
allocates workspaces and checks interrupts outside parallel regions.
Small jobs run serially. Worker count does not alter neighbourhoods,
cache selection, quadrature order or the order of reductions.

## Computing smoothing gradients in blocks

The compiled kernels use the same quadrature rules, moments and packed
index order as the R calculations. The default block size is the number
of rows of third partials that fit in 64 MiB, with a minimum of one.
For the 70-category example, this is five rows. Set `ncv_block_size` to
a number of rows or to `Inf` to process all rows together. This target
only applies to the packed third partials in NCV and QNCV. Other storage includes conditional
quadrature at the factor nodes and the coefficient Hessian derivatives.

For each block, accumulate the log likelihood, coefficient gradient and
Hessian. For REML with BFGS accumulate the traces described above.
For NCV and QNCV accumulate one coefficient Hessian derivative matrix per
smoothing parameter. The penalized system and its derivatives are global.
For disjoint predictor columns each matrix entry receives one contribution
per block. Add it directly to the running matrix. Shared columns can
contribute more than once to an entry. Accumulate their terms in a
reusable work matrix first, then add the block total to preserve the
summation order. Only the completed matrices leave the accumulator.

NCV and QNCV retain the row scores and Hessians. A bounded block
cache may also hold the first few blocks of third partials. With P
predictors, rank r and M factor quadrature points, the budget accounts
for 8 times (choose(P + 2, 3) + M (r + 1)) bytes per retained row.
Here M is zero without factors. With factors the calculation uses the
requested node count raised to r, an upper bound if tail nodes are
omitted. The cache belongs to one likelihood evaluation and is independent
of the neighbourhoods and smoothing directions. No derivatives are stored
on the family or carried into another evaluation.

The second pass takes the union of deletion and prediction rows in
each batch of whole neighbourhoods. A single neighbourhood can exceed
the target. An exact match to a retained first-pass block reuses its
packed derivatives directly. If a batch has different rows or order,
a factor model constructs the adaptive grid for that batch. Conditional
quadrature groups can reuse derivatives only for identical ordered rows
and bitwise identical nodes and log weights. These checks matter because
convergence tests in the conditional integrator are shared within a group.
Evaluate the remaining groups at the full fit. With rank zero, recompute
any unmatched block. QNCV contracts the packed row Hessian and third
partials with the prediction change once and twice respectively.
Restore predictions and derivatives to their original order, including
repeated rows. Sum the criterion, gradient and crossproducts of gradient
contributions across batches. This trades extra quadrature for a smaller
peak array. Summation order and convergence of adaptive quadrature can
vary slightly with the block boundaries.

## Deletion derivatives for all smoothing parameters

Let D_i map coefficients to row i's predictors. Let g_i, W_i and T_i
be the first three weighted log likelihood derivatives on that scale.
For deleted rows A, use one Newton update with the full fit's negative
penalized Hessian H. The shift d solves

    P_A = H + sum_A D_i' W_i D_i
    P_A d = sum_A D_i' g_i.

Predict each requested row j at D_j (beta - d) plus its offset.
The deletion and prediction rows may differ. The inverse of H
preconditions the conjugate gradient solves for this neighbourhood.

Write b_s for the derivative of beta with respect to the log smoothing
parameter s. The matrix supplied as dH_s by mgcv is the derivative of
-H, including the penalty. Differentiating the system gives

    P_A d_s = dH_s d + sum_A D_i' (W_i - T_i[., ., D_i d]) D_i b_s.

The derivative of the held-out predictor is D_j (b_s - d_s). Offsets
are fixed. The default kernel processes all smoothing directions together.
By symmetry, the third-order term can be written as

    T_i[., ., D_i d] D_i b_s = T_i[., ., D_i b_s] D_i d.

Use the right side to retain mgcv's summation order. For one output
predictor, read a symmetric slice of the packed tensor, accumulating
contributions for all directions with the contracted predictor index
in increasing order. Then apply the deletion shift. With P predictors
and S directions the slice accumulator uses P S entries. As in mgcv,
the work is O(S P^3), but consecutive directions share packed reads
and index calculations. Retaining the summation order matters because
BFGS can follow different paths in response to very small changes in
the gradient.

For a shift u and smoothing direction v, the direct contraction with
(uv' + vu')/2 gives T_i[., u, v]. QNCV also uses the case u = v for
a prediction shift. These identities cover individual row products.
The first NCV pass additionally needs an entire Hessian derivative
per direction. Running quadrature afresh for each product would repeat
the integration for every direction and potentially every neighbourhood.
The current NCV and QNCV kernels share packed derivatives across them.

An alternative retained for benchmarking evaluates the left side.
It contracts the third partials with the shift just once per deleted
row, then multiplies the resulting symmetric matrix by all columns
D_i b_s. This costs O(P^3 + S P^2) and changes rounding. These costs
exclude design products and linear solves. Both paths reuse workspace
across neighbourhoods and keep the existing packed derivative blocks.
Score-only evaluations still use mgcv's deletion updates. Jackknife
calculations use a separate path.

## Prediction and checks

The compositional centre is softmax(m). The mean proportion integrates
over fresh deviations. The same gamma identity gives

    E[p_j]     = integral E[q R_j exp(-q S)] dh
    E[p_j p_k] = integral E[q^2 R_j R_k exp(-q S)] dh.

With factors, average these two moments over a fresh U. The marginal
count variance is N E[p_j](1 - E[p_j]) plus
N(N - 1) Var(p_j). The marginal count CDF averages binomial CDFs.
For four and five factors use positive weights for response moments
and CDFs regardless of the fitting rule. With at most seven categories,
project the combined loadings and independent errors onto the centred
logit space and integrate the resulting contrasts with a bounded Hermite
product. For more categories or sharp binomial margins, use 4096 Halton
points and their antithetic partners, matching second moments for up
to 256 Gaussian coordinates. The CDF calculation can also integrate the
independent error in an individual contrast conditionally. Extreme tails
and strong loadings deserve particular care.

For response standard errors, account for the orientation of the finite
rule. Let A denote the centred loading matrix, Q the orthonormal axes
chosen by successive projection and P the matrix selecting pivot rows.
Then L = P A Q is lower triangular. For a fixed pivot sequence, the
strict upper triangle of Q' dQ equals the negative strict upper triangle
of solve(L, P dA Q). Skew symmetry determines the lower triangle. Use
this correction in the derivative of A Q. At a tie in pivot selection,
this is the derivative within the selected orientation.

Joint draws sample every Z_j and any shared U once per row, then draw
the entire count vector given the resulting proportions. For held-out likelihood scoring, the
joint probability integral uses the held-out predictors. The product
of the marginal count probabilities is inappropriate for this score.

The tinytest files prefixed with test-multinomial-logistic-normal compare
against direct integration over one through five Gaussian contrasts, check
finite differences of mixed derivatives and exercise changes of reference.
The secondary scale test fits sparse 30- and 70-category examples.

The script in inst/validation/multinomial-logistic-normal-two.R fits
two factors on 30- and 70-category simulations. It compares centred
covariances and loading spaces, aligns observed scores to the generating
axes and scores independent test counts against a fitted rank-zero model.
