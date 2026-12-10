# /code-review medium, 2026-12-09: RMdifImpact compare_var + estimators

Scope: uncommitted tree after 1307448. New `compare_var` and `estimators`
options in `RMdifImpact()` (R/dif_impact.R, R/utils-dif-impact.R), plus the
reworded low-iteration notices across the bootstrap functions.

What the reviewer probed and found sound: test-dif_impact.R passes;
`compare_var` identical to `dif_var` reproduces the result without it; row
tracking with NAs in both variables and with matrix row names; ordering of
named `target$n` / `target$share`; vignette WLE figures; reproducibility
table SEs and ranges.

| ID  | Severity  | Where | Finding | Checked | Status |
|-----|-----------|-------|---------|---------|--------|
| DC1 | important | R/dif_impact.R:483 | A `dif_var` x `compare_var` cell with 2 respondents passes the "at least 2, or none" check. If both have the same raw score the latent distribution cannot be fitted. With `cut`: opaque "information matrix is not positive definite" stop from `.dimp_rates_compare()` (R/utils-dif-impact.R:913). With `target`: projection silently uses latent N(mu, ~0) for that cell (R/dif_impact.R:938), only a convergence warning. Reproduced on phq9 (gender DIF, q9; group B = 143 men + 2 women with equal raw score). | reviewer reproduced; reproduced again 2026-12-09 | fixed |
| DC2 | nit | R/dif_impact.R:1083 | Rates table sorts with `match(rates$Group, c(grp_lab, cmp_lab))`. When `compare_var` labels overlap `dif_var` labels, the compared groups can come out focal first. Sort on `key[, 2L]` within each `By` block. | reviewer reproduced | fixed |
| DC3 | nit | R/utils-dif-impact.R:957 | With `cut` + `compare_var`, `.dimp_rates_compare()` repeats the 2*np `.dimp_rate_parts()` calls already made in `.dimp_estimate()`, holds all score-probability matrices at once (about 120 MB at 20 polytomous items), and runs even when `table` is not "rates". Affects every replication of dev/dif_impact_crossed/crossed_sim.R. | yes (code read) | fixed |
| DC4 | nit | R/cfa_cutoff.R:667 | RMdimCFA() with 400-999 iterations no longer warns; the notice is only in the kable caption, so `output = "dataframe"` is silent. Below 400 the warning became a once-per-session message. Matches the other bootstrap functions; confirm intended and add to NEWS.md. | yes | fixed (option 1) |
| DC5 | nit | R/conditional_infit.R:325 (also dif_partgam.R:268, local_dependence.R:259, ld_partgam.R:266) | Reworded comment line is about 120 characters; rewrap to 80. | yes | fixed |

## Fixes (user: "fix 1-3 and 5", 2026-12-09)

- **DC1:** new `.dimp_check_cells()` (R/dif_impact.R), called after the
  target check. With a `cut`, every non-empty cell must have at least two
  distinct raw scores; with only a `target`, the cells the target gives
  weight. It stops before estimation and names the cell (`dif_var` = F with
  `compare_var` = B, n, the raw score). After fitting, `.dimp_stop_cell_fit()`
  stops, naming the cell, when a cell fit did not converge or has no
  positive-definite information matrix: in the cut path (replacing the
  unnamed stop) and in the projection for cells the target uses (was a
  warning). Cells the target does not use keep the warning. Checked on
  phq9: raw scores 0/1 and 5/6 in a 2-person cell stop after fitting, 10/25
  runs.
- **DC2:** rates sorted on a temporary `.side` column (ref/focal key),
  dropped before return.
- **DC3:** `.dimp_rates_compare()` split into `_setup()` (cell fits, Jmc,
  point estimates), `_grad()` (column p from the `pt_u` / `pt_l` already
  built in `.dimp_estimate()`'s loop, then discarded) and `_se()`. No
  duplicate `.dimp_rate_parts()` calls, and one pair of matrices in memory
  at a time. Not changed: rates are still computed whenever `cut` is given,
  whatever `table` is (output = "list" returns all tables).
  Check: phq9, items q9 + q3, compare_var = age split, sum and theta cuts,
  rates/impact/projection tables: outputs `identical()` before and after.
- **DC5:** rewrapped in the four files.
- Tests: two added to test-dif_impact.R (DC1 stops by name with cut and
  with a target, not with a target that gives the cell no weight; DC2 order
  with shared labels). test-dif_impact.R passes.

## DC4 (user: "option 1", 2026-12-09)

Kept the new tiers (they already applied to the other bootstrap functions
in the committed code; RMdimCFA() was the one still warning). Added a NEWS
bullet under Changes and rewrapped the RMdimCFA() roxygen paragraph
(R/cfa_cutoff.R:586) to 80 columns; man/RMdimCFA.Rd regenerated. Not
chosen: a dataframe-output notice between 400 and 999 (option 2), which
would apply to all six bootstrap functions.
