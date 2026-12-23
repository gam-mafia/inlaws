# NCV neighbourhood preprocessing audit

Inspected installed mgcv 1.9-4 (R 4.6.1) and inlaws main at `6a8bf59`.
This audit concerns omission and explicit neighbourhood adjustment only.
Existing likelihood, signed-curvature, QNCV and covariance protections remain
independent. No installed mgcv function is modified.

## Confirmed upstream failures

`nanei(nb, k)` computes new cumulative deletion boundaries `m` and prediction
boundaries `mi`, but assigns each only if a group becomes empty. Partial
removal from nonempty groups therefore leaves stale boundaries. Separately,
`nb$a[-kk]` and `nb$d[-ii]` return empty vectors when the removal positions
are `integer(0)`. Omissions absent from a set can therefore erase that set.
Neither failure depends on a likelihood or response distribution.

Removing an entire group can correctly update both boundaries. Prediction
groups paired with empty deletion groups are removed, and vice versa. These
are allowed when the result is valid. The tests specify this independently by
filtering each group's vectors, retaining pairs with two nonempty sets, then
mapping original indices to retained rows. They preserve order, repetitions
and different deletion/prediction subsets.

## Hook order and supported interception

`gam()` with a new setup:

1. `model.frame()` applies `subset`, then omission using response, every
   predictor formula, formula/argument offsets and weights.
2. With explicit `nei`, `nanei(nei, as.numeric(attr(mf, "na.action")))` runs.
   A missing `a`, `ma`, `d` or `md` already raises an upstream error here.
3. Family construction/resolution and **general-family** `presetup` run.
4. Model matrix and `G` setup run. `fit = FALSE` returns this setup.
5. `estimate.gam()` recognizes NCV/QNCV or non-NULL `nei`, builds default
   leave-one-out if needed, sets `qapprox`, then validates indices/boundaries.
6. Family fixing, `preinitialize`, link fixing and numerical initialization
   follow. Extended-family `preinitialize` can request `G` using `needG`, but
   this is too late for malformed-boundary errors and does not receive `nei`.

`.inlaws_ncv_family()` installs `.inlaws_check_ncv_nei()` as `check.nei` and
prepends its call to any existing `presetup`. Installation is idempotent,
including for `cgen_gammalss()` derived from `gen_gammalss()`. No global state,
frame inspection or replacement fitting route is used. The check applies to
complete data and adjusted neighbourhoods. It tests for nonempty paired
groups, strictly increasing integer boundaries ending at the index-vector
lengths and finite integer indices within the retained model frame. On
complete data it respects mgcv's leave-one-out and implicit prediction
defaults. It never rewrites the groups. After omission the diagnostic
identifies the installed mgcv version.

With `G` supplied, `gam()` skips model-frame processing and `nanei()`: any new
neighbourhoods must already refer to the retained `G` rows. No omission guard
is appropriate merely because `G$mf` records past omissions.
For both reused setups and extended families, `estimate.gam()` checks ranges
and increasing group boundaries but can leave trailing indices outside
every group. The shared NCV check at `initialize` therefore compares the
two terminal boundaries with the index lengths before any deletion update,
even when the jackknife is disabled. This takes constant time per call.

`bam()` resolves/fixes families before `model.frame()`, calls the same
`nanei()` afterward, and validates/normalizes explicit NCV neighbourhoods
before presetup, preinitialize or initialize. Its early link-fixing hook has
neither the model frame nor the adjusted neighbourhoods. `preinitialize` cannot
protect this path. `gam(discrete = TRUE)` delegates its setup to `bam(fit =
FALSE)` and inherits that early validation limit. General families are not
supported by BAM in any case. `bam()` NCV is discrete-only; QNCV is not a
supported BAM method. `nei` under BAM fREML/REML does not request the GAM-style
NCV diagnostic calculation, though the preprocessing still runs when supplied.

## Family inventory at the original audit

The table records the routes at `6a8bf59`. For current support, see the
family compatibility vignette. All NCV-capable general families, including
`dirichlet()`, `gpdlss()` and `nbls()`, now use the shared setup check.

| Families | Relevant routes | Protection and limits |
| --- | --- | --- |
| `betals`, `beta_binomial`, `cgammals`, `clognormalls`, `log_logisticls`, `cmpls`, `pigls`, `gen_gammalss`, `cgen_gammalss`, `scatlss`, `egpdlss`, `dirmult`, `zinb`, `zanb` | GAM NCV; QNCV where supported; `nei` during REML | Shared presetup guard before validation; incomplete-list errors can precede it. QNCV restrictions are unchanged. |
| `pig`, `log_logistic`, `cumulative_link` | GAM NCV/QNCV requests and `nei` during REML; discrete BAM NCV | No supported interception before upstream validation. No new inlaws guard coverage claimed. QNCV numerical support must follow existing family qualifications. |
| `cgamma`, `clognormal`, `cmp`, `gpoisson` | GAM requests as above; discrete BAM NCV | Existing independent GAM rejection in preinitialize on 1.9-4, including complete data/default LOO. Malformed explicit neighbourhoods can fail before that rejection. BAM has the same interception limit. |
| `dirichlet`, `gpdlss`, `nbls`, `zoibetals` | No supported NCV callback/route | Not added to the shared NCV guard. mgcv may warn/reset NCV to REML or an EFS route; a returned fit is not evidence of NCV. Explicit `nei` may still encounter upstream validation before the unsupported request is diagnosed. |
| `ordbeta` | NCV unsupported; GAM REML/ML only | No new supported NCV route or guard coverage claimed. |

Tests distinguish successful fitting (requested method, convergence and finite
criterion/NCV values) from informative inlaws rejection and generic upstream
failure. Existing direct `gam.fit5()` numerical tests are run separately; they
cannot test model-frame/neighbourhood preprocessing.

## scatlss integration

`scatlss()` integrates the shared guard from main `db29cb9` through
`.inlaws_ncv_family()` after constructing its diagnostic family. The installer
prepends the shared preprocessing check and preserves its existing presetup
BFGS optimizer selection. The duplicated `.scatlss_check_nei()` implementation
and constructor check field/call have been removed. The family uses the
`ncv-neighbourhoods` roxygen template and appears in the constructor regression
suite in `inst/tinytest/test-ncv-neighbourhoods.R`. Broader model comparisons
run weekly in `tools/secondary-tests/test-ncv-neighbourhoods-models.R`.

Its independent fully unpenalized jackknife-covariance guard, signed-curvature
deletion solves and local QNCV/offset handling remain intact. The shared
integration tests cover NCV/QNCV and REML-with-`nei` guard routes and installer
idempotence. Student-t model tests additionally check successful whole-group
omission against complete-case rebuilt neighbourhoods, and retained BFGS
selection. Numerical score/gradient, signed-deletion and covariance references
remain in `inst/tinytest/test-scatlss-ncv.R`.
