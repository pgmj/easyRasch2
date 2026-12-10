# Batch 2: DIF impact (uncommitted diff)

Files: R/dif_impact.R, R/utils-dif-impact.R (new), tests/testthat/test-dif_impact.R.
Reviewed with `/code-review high` on 2026-12-10 in a separate session. The
reviewer's log is `../dif-impact-2026-12-10.md` (findings DS1-DS8). This file
records the verification in the main session, 2026-12-10, and the fixes
(user, same day: "1: do both; 2: real fix + host script; 3: fix, DS4
details first").

| # | File:line | Finding | Severity | Status |
|---|---|---|---|---|
| DS1 | dif_impact.R:935 | Per-item impact SE is the shift-only form `abs(imp_q / d_hat[q]) * sqrt(Vd[q, q])`, which the joint SE moved away from (undercovered to .31 with compare_var) | important | confirmed (reading); fixed |
| DS2 | dif_impact.R:1093 | Projection SE: `Gpj` differentiates over the `nd` shifts only, then uses `Vd`. Leaves out the other split parameters (full `V`), the latent moments when `target$mean`/`sd` default (`Vms`), and `cell_mom` with compare_var. The rates (lines 980-1047) do propagate `V` and `Vms` | important | confirmed (reading); fixed |
| DS3 | utils-dif-impact.R:156 | `.dimp_check_shifts()` checks each split item alone; a group at the joint bound of 2+ split items passes and the shifts diverge silently | important | **confirmed, reproduced**: see below; fixed (a + b) |
| DS4 | dif_impact.R:848 | Stop on NA latent SE even when "latent" is not in `estimators` | nit | confirmed, but the proposed fix is too broad: see below; fixed (option a: stop kept, message + docs) |
| DS5 | dif_impact.R:196 | No blank `#'` before `\strong{Size of the impact.}`, so it runs into the previous paragraph | nit | confirmed (reading); fixed |
| DS6 | dif_impact.R:677 | Partly named `target` vector (`c(B = 1000, 3000)`) silently taken as positional | nit | confirmed (reading); fixed |
| DS7 | utils-dif-impact.R:937-939 | `.dimp_rates_one()` uses unnormalised weights `dnorm(grid, mu, sd) * 0.02` on the fixed ±10 grid; only `target$sd > 0` is checked (line 707) | nit | confirmed (arithmetic); fixed |
| DS8 | test-dif_impact.R:29, utils-dif-impact.R:6-7 | "Agreed to 1e-6 with the dev pipeline" predates the 2026-12-10 influence-value impact SE | nit | confirmed (reading); fixed |

## DS3 reproduction

Script: scratchpad `ds3b.R` (not kept). Six dichotomous items; reference
group n = 300 simulated from a Rasch model; focal n = 200 with raw scores
1-6 drawn at random and every person at the joint minimum
`x1 + x2 = max(0, r - 4)`, with x1 and x2 alternating at r = 5, so neither
item alone sits at its bound. `RMdifImpact(X, g, items = c("I1", "I2"),
output = "list")`:

- no error and **no warning** (not even a convergence warning)
- shifts I1 = 15.75 (SE 75.4), I2 = 14.74 (SE 75.4)
- impact still reported with narrow intervals: WLE mean -5.35 (SE 0.42),
  sum score -1.12 (SE 0.047)

The construction is extreme. Real data reach it more easily with a small
focal group and few items. A first attempt where some focal persons were
off the bound gave finite shifts, as expected.

Fix options: (a) a post-fit check that stops when a shift or its SE is
implausibly large (simple, catches any cause of divergence, needs a
threshold); (b) an exact pre-fit check of joint bounds. Checking every
subset of split items is exponential in `nd`, but `nd` is small in practice.

## DS4 nuance

The NA-SE stop guards more than the latent estimator. `Vms` (lines 986-988)
is built from `sp$lat[[g]]$vcov1`, and it enters the rates SE (`cut`) and the
projection with default target moments. Dropping the stop whenever "latent"
is not in `estimators` would let NaN into those SEs. Condition it on
`"latent" %in% estimators || !is.null(cut) || !is.null(target)`, or check
only the parts that each output uses.

## DS7 arithmetic

The grid is `seq(-10, 10, by = 0.02)`. Sum of weights:

- `target$sd = 0.005`, mean 0: about 1.6, since the grid point at 0 has
  density 79.8 × 0.02
- mean 10: about 0.5
- mean beyond ±10: about 0

Normalising `w` (as `.dimp_quad()` does) fixes the scale. Very small SDs
still need a floor or a finer grid.

## Fixes (2026-12-10)

- **DS3b, before the fit:** `.dimp_check_shifts()` checks every subset of 2
  or more split items as well as single items, in each group, against the
  bounds of the summed score given the raw score. It reports only sets
  whose subsets pass, and checks up to 12 split items (4095 sets). Why
  subsets suffice: each person's feasible item-score vectors on the split
  items form a box cut by a slab in the sum direction. The facet normals of
  the sum of such polytopes are ±1_B for subsets B, so these are the
  directions in which a group's shift likelihood can run off. This covers
  directions in the shifts with the other parameters held fixed; DS3a
  catches anything else. Message: "I1 + I2 (lowest possible summed scores
  in group 'B')", class `easyRasch2_category_error`, `items` = the set.
- **DS3a, after the fit:** `.dimp_estimate()` stops when a shift is beyond
  10 logits or its SE above 5 (same error class, names the items and shows
  shift and SE). On the DS3 data it reports shift 15.8, SE 75.4.
- **DS1:** each per-item impact SE now uses influence values, as the joint
  impact does: the keep-q refit (Hessian, CML scores, `.dimp_delta_lin()`
  Jacobian, `.dimp_ddelta_dp()`) replaces the pooled fit, and the split
  side (`IFs`, `Js`, `ds`) is shared. NA with a warning if the refit's
  information matrix or a cell's latent fit is not positive definite. On
  the test data: DIF-group design within 0.8 to 1.25 of the old form
  (test); compare_var at equal shares about 3x the old SE (0.0052 vs
  0.0016 for I3, sum score).
- **DS2:** the projection SE uses all `np` split parameters with the full
  `V`, plus the moments taken from the data: the DIF groups' (mu, log sd)
  when `target` leaves them at their defaults (`Vms`), or with compare_var
  the used cells' (mu, log sd) (`Vm`, cell vcov1 / cell n). The moments
  follow the item parameters through `Jm`, the same chain as the rates.
  `ms_hat`, `Vms` and `Jms` moved out of the rates block, so the rates and
  the projection share them.
- **DS5:** blank `#'` added; Rd regenerated (roxygen2 8.1.1, as DESCRIPTION
  records).
- **DS6:** `target` elements that name some but not all groups stop: "must
  name both groups or neither".
- **DS7:** `.dimp_rates_one()` normalises its weights. `.dimp_check_target()`
  requires `target$sd >= 0.1` and `|mean| + 4 sd <= 10` (sd taken as 0 when
  it defaults). `@param target` updated.
- **DS8:** comments in test-dif_impact.R and utils-dif-impact.R now say the
  estimates were checked against the dev pipeline, and that the impact,
  per-item and projection SEs changed on 2026-12-10, with their checks in
  dev/dif_impact_crossed/PLAN.md.
- **Help page, Intervals:** describes the new per-item and projection SEs.
  It says the earlier simulations used the older forms and that the
  present forms are not yet checked by simulation. **Update this once
  crossed_sim3 has run.**

Tests: test-dif_impact.R 234 pass, 0 fail, 0 warnings (new: joint bound
before the fit, divergence after the fit, target moment checks + weights,
per-item SE vs old form between DIF groups, projection SE depends on
whether the moments are taken from the data).

**Cost:** the projection SE now refits the projection 2 x np times (each
with four latent MML fits). In the slowest crossed cell (10 four-category
items, 1000 persons, compare_var + cut + target, two DIF items) one call
takes 24 s, against about 6 s per replication in crossed_sim2.R (one DIF
item, old projection SE, so not strictly comparable); 62% of it is `.dimp_project_mix()`, mostly the latent MML
refits. Possible later speed-up: a one-Newton-step linearisation of the
projection, as `.dimp_delta_lin()` does for the impact.

**Follow-ups:**
- Host run of `dev/dif_impact_crossed/crossed_sim3.R` (coverage of the new
  per-item and projection SEs; supersedes crossed_sim2.R). Smoke passed.
- `vignettes/dif.Rmd.orig` shows `table = "items"` and the projection: its
  numbers change. Re-knit after the user's review of the vignette.

## DS4 decision (user, 2026-12-10: option a)

Correction to the nuance above: without the stop, the impact SE would not
only get NaN. `.dimp_ddelta_dp()` and `.dimp_delta_lin()` take the latent
step for all three estimators at once, so a missing `vcov1` crashes with an
opaque R error even when only sum and WLE are requested.

Option (a) applied: the stop stays. Its message now says that the latent
fit is needed even when "latent" is not in `estimators` (local-bias range,
rates, projection, impact SE of every estimator), names the usual cause,
and suggests merging groups or removing respondents. `@param estimators`
says the same, and the Rd was regenerated. test-dif_impact.R: 234 pass.


## CI follow-up (2026-12-10): DS3 check order

GitHub Actions R CMD check (ubuntu-latest) failed 3 expectations in
test-dif_impact.R:406-408 ("a diverging shift stops after the fit"): a plain
"covariance matrix of the split model could not be computed" error instead
of the classed "no usable estimate" error. Cause: on the joint-bound data
both shifts run to about 53 logits and the Hessian is singular (smallest
eigenvalue 0). In the container `solve()` still returns an inverse (SE about
2e5), so the runaway check fired; on Ubuntu's BLAS `solve()` fails,
`vcov` is NULL, and the covariance stop came first. Fix in
`.dimp_estimate()`: the runaway check (|shift| > 10 or SE > 5) now runs
before the vcov stop, with "SE not computable" when vcov is NULL. New test
forces `vcov = NULL` via `local_mocked_bindings()` so that path is tested on
every platform. test-dif_impact.R: 238 pass, 0 fail.
