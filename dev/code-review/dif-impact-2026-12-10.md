# /code-review high, 2026-12-10: RMdifImpact after the influence-value impact SE

Files: `R/dif_impact.R`, `R/utils-dif-impact.R`, `tests/testthat/test-dif_impact.R` (uncommitted, 1.4.0.9016). This follows [dif_impact.md](dif_impact.md) (2026-11-19) and [dif-impact-compare-var.md](dif-impact-compare-var.md) (2026-12-09).

I checked the cited lines by reading the code in the main session. Nothing was run, and nothing has been fixed yet.

## Status

| # | Where | Finding | Severity | Status |
|---|---|---|---|---|
| DS1 | dif_impact.R:935 | Per-item impact SE is shift-only, the form the Details call too narrow for compare_var | important | confirmed (reading) |
| DS2 | dif_impact.R:1093 | Projected impact SE perturbs only the shifts, leaving out the non-shift parameters, the default latent moments and the compare_var cell moments | important | confirmed (reading) |
| DS3 | utils-dif-impact.R:156 | `.dimp_check_shifts()` checks each split item on its own, so a joint divergence over 2+ DIF items is not caught | important | plausible (reading, not reproduced) |
| DS4 | dif_impact.R:848 | Stops if any latent fit's SE is NA, even when `estimators` excludes "latent" | nit | confirmed (reading) |
| DS5 | dif_impact.R:196 | No blank `#'` before `\strong{Size of the impact.}`, so it merges with the previous paragraph | nit | confirmed (reading) |
| DS6 | dif_impact.R:677 | A partly named `target` vector, e.g. `c(B = 1000, 3000)`, is silently taken as positional | nit | confirmed (reading) |
| DS7 | utils-dif-impact.R:939 | `.dimp_rates_one()` uses unnormalised Riemann weights on the fixed ±10 grid. This is wrong for a tiny target SD or a target mean near the grid edge, and `target$sd` is only checked for > 0 | nit | plausible (reading) |
| DS8 | test-dif_impact.R:29, utils-dif-impact.R:6-7 | Comments say the SEs match the validated dev pipeline to 1e-6. The impact SE changed on 2026-12-10, so this is unverified for it | nit | confirmed (reading) |

## Important

**DS1.** `se = abs(imp_q / d_hat[q]) * sqrt(Vd[q, q])` scales only SE(DIF_q). The joint impact SE was moved to per-person influence values because the shift-only form undercovered with compare_var and equal shares (coverage down to .31). The per-item rows (`table = "items"`) still use the old form. Options: (a) influence values from the keep-q refit and the split fit, matching the joint SE; (b) document the per-item intervals as unvalidated and possibly too narrow with compare_var.

**DS2.** In the projection, `Gpj` is a finite difference over the `nd` shifts only, followed by `Gpj %*% Vd %*% t(Gpj)`. Three sources are left out: the remaining split parameters (full `V`), the latent moments when `target$mean`/`sd` default to the estimates (`Vms`), and `cell_mom` with compare_var. The rates code already propagates these (fix DI2, 2026-11-19), so the projected impact is the inconsistent one. It matters most for compare_var with similar shares.

**DS3.** Proposed scenario: dichotomous, R = 4, DIF items 1 and 2, every focal person at r = 3 with x1 + x2 = 1. No single item sits at its bound, but d1 + d2 is unbounded. Fix: also check each group's summed score over the split items against its joint bounds given r, or check after the fit for diverging shifts and SEs. Not reproduced yet. With BFGS it may surface as a convergence warning instead of passing silently.

## Nits

**DS4.** The `anyNA(c(keep$group[, "se"], sp$group[, "se"], spc$group[, "se"]))` check should apply only when "latent" is in `estimators`.

**DS5.** Add a blank `#'` line before line 196.

**DS6.** In `ord()`, stop when some but not all names are non-empty.

**DS7.** Normalise `w` to sum to 1, as `.dimp_quad()` does, or bound `target$sd`/`target$mean` to what the grid supports. Note that `.dimp_compare` uses `.dimp_span()` for its grid, but `.dimp_rates_one()` defaults to the fixed ±10 grid.

**DS8.** Update both comments to say which SEs were rechecked after the influence-value change, or rerun the 1e-6 comparison against `dev/dif_impact_ext_sim*.R`.
