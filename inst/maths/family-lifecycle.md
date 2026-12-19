# Maintaining general-family hooks

## From formulas to a reusable setup

`gam()` builds a model frame, handles missing rows and evaluates the
family's `presetup` expression in its own frame. With list formulas,
`R/general-family.R` checks the extra model-frame columns for a separate
offset argument. Per-predictor offsets belong in formulas. Neighbourhood
indices reaching a family may already have changed during omission.
See `ncv-neighbourhood-audit.md` for the upstream ordering.

`fit = FALSE` stops before numerical fitting. Reusing the resulting `G`
skips formula processing. During fitting `preinitialize(G)` checks the
external scale again, then checks the resolved optimizer for EFS penalty
restrictions. The direct caller currently binds `optimizer` and `method`.
Check that assumption when upgrading mgcv. A caller that has no such
binding produces `NULL`. Keep the lookup in the adapter until mgcv passes
the resolved controls directly. The fitted object's optimizer field can
retain the original request.

Only named entries returned from preparation replace fields of the setup.
For example, grouped beta-binomial responses become success counts and
the totals move to the per-fit family. Censored families may encode the
second column as a response attribute. Keep these changes local so the
same constructor can fit another dataset. The shared adapter supplies the
historical EFS offset spelling after the family has shaped the offsets.

## Numerical fitting and deletion predictions

mgcv evaluates `initialize` in the fitter. The response and design can
already differ from those in the original model frame. The `lpi` attribute
maps predictors to coefficient columns. Shared columns contribute once
through each predictor. When building predictors from the design, include
the corresponding offsets. A supplied `eta` already contains them.

For the shared NCV path, `llf` contains weighted log likelihoods and
derivatives at the full fit. `R/gamlss-ncv.R` calls mgcv's internal
`gamlss.ncv` for deletion predictions and smoothing derivatives. It
assumes predictor-major derivative blocks and preserves the order and
multiplicity of prediction indices. Verify this layout against direct
solves before changing the adapter or using a new mgcv implementation.
For QNCV the Taylor expansion uses full-fit derivatives. Exact NCV
evaluates the held-out response, subsetting censoring bounds and any
row-specific family data along with it. See `betals.md` for a worked
score calculation.

## Residuals, postprocessing and diagnostics

Jackknife calculations can ask for residuals before `postproc` runs and
again with changed fitted values. Residual functions need a calculation
that works without cached deviances. A cache is valid only for the same
parameters, observations, weights and totals. Never carry it over to
simulated reference observations. Respect the separate upstream jackknife
guard until direct covariance comparisons pass for non-singleton groups.

At postprocessing, use the retained rows and fitted offsets for null
models. The positions omitted by `na.exclude` may be restored by public
accessors. Compare stored quantities on retained rows. Keep nuisance
parameters and names on the fitted family for serialization, and remove
temporary training data when prediction no longer needs it. See the
family compatibility vignette for input scales and simulation conventions.
