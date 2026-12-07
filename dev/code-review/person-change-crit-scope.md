# Code review: RMpersonChange crit_scope update (uncommitted)

Run 2026-12-07, `/code-review medium`, on the uncommitted changes to `R/person_change.R` and `R/person_change_exact.R` (crit_scope rename, per-respondent default, `critical = "conditional"`, tie fix; plan in dev/rci_change_update/PLAN.md). PC1 and PC2 were reproduced with `load_all` in the container; PC3-PC5 come from reading the code.

Status key as in utils-theta.md.

## Findings

| # | Where | Finding | Status | Reaches users? |
|---|---|---|---|---|
| PC1 | person_change_exact.R:317 | With `critical = "conditional"` and `alpha >= 0.5`, an extreme total has one split with mid-P 0.5, so no split is accepted. `max(stat[accepted])` gives -Inf with a warning, the bounds become lower = Inf, upper = -Inf, and `.pc_classify` labels the respondent "decrease" whatever the RCI sign. Repro: 4 items, n = 60, `alpha = 0.6` gave 3 warnings and 5 false "decrease" | fixed | yes, but only at alpha >= 0.5 |
| PC2 | person_change.R:1627 (and 587) | Numeric `critical` (e.g. 1.96): the default `crit_scope = "respondent"` is never overwritten, so the kable shows constant Crit lower/upper columns (-1.96/1.96) and `settings$crit_scope` says "respondent" although the argument is ignored. Before the change both were hidden / FALSE | fixed | yes, cosmetic |
| PC3 | person_change.R:510 | `critical = "simulate"` now defaults to per-respondent cutoffs, each from `sim_iter = 1000` (~25 draws per tail), so verdicts near the cutoff change between seeds. Help page notes it; no message at call time. Old default pooled | fixed | yes, behaviour change |
| PC4 | person_change.R:494 | easyRasch2jmv `personchange.b.R:254, 525` still pass `conditional_crit`, so every jamovi analysis will warn once the pinned SHA is bumped (G9). A logical `crit_scope = TRUE` fails with the bare `match.arg` error; `conditional_crit = NA` maps silently to "pooled" | fixed (easyRasch2 part) | jamovi, after SHA bump |
| PC5 | person_change.R:872 `.pc_band` | The RCI grid `g` is rebuilt with `outer()` inside the loop over baseline scores though it does not depend on `i`, and `.pc_score_dist_retest` runs twice per cell (21 nodes under `null = "retest"`). 40 items x 4 categories: 121 x 121 grid built 121 times, ~29k quadrature calls | fixed (partly) | yes, slow plots |

## Status

Fixed 2026-12-07 (uncommitted). `test-person_change.R`: 174 expectations pass with NOT_CRAN=true, 1 skip, no warnings.

- PC1: `critical = "conditional"` stops for `alpha >= 0.5`. Below 0.5 the smallest statistic on a total always has mid-P >= 0.5, so an acceptance region always exists; `.pc_cond_test()` now stops with an internal error if it ever does not, instead of returning flipped bounds. Test added.
- PC2: a numeric `critical` records `crit_scope` as `NA` (attribute and settings), so the kable no longer shows constant Crit columns. Docs updated. Test added.
- PC3: user chose a message over a pooled default. `critical = "simulate"` with per-respondent cutoffs messages when fewer than 100 draws fall in a tail (so the default `sim_iter = 1000` messages). Details, NEWS updated. Test added. Existing simulate tests with small `sim_iter` now print this message; they still pass.
- PC4: a non-character `crit_scope` errors with a pointer to the old logical argument; `conditional_crit` must be TRUE or FALSE (NA no longer maps silently to "pooled"). Test added. The jamovi switch to `crit_scope` stays in jmv PLAN G9.
- PC5: the RCI grid is built once before the loop. Caching `d1`/`d2` by `tn[j]` was not done: the null location depends on both scores of the cell, so values rarely repeat.
