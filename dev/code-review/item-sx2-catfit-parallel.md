# /code-review medium, 2026-12-08: RMitemSX2 + catfit parallel default

Scope: uncommitted tree after 5e383c4. New `RMitemSX2()` (R/item_sx2.R,
tests), `parallel = TRUE` default in `RMitemCatFit()` / `RMitemCatFitPlot()`,
dev/sx2_cml step 2c/5 scripts.

Each finding was checked against the code after the review.

| ID  | Severity  | Where | Finding | Checked | Status |
|-----|-----------|-------|---------|---------|--------|
| SX1 | important | R/item_sx2.R:459 | Literal en dash in `.sx2_cell_table()`, the only non-ASCII character in R code (others are in roxygen comments), so R CMD check warns. Use `"\u2013"`. | yes | fixed |
| SX2 | important | R/item_sx2.R:506 | `.sx2_simulate()` drops parallel worker errors as refit failures. All draws failing gives the "empty category" error instead of the real cause. The code comment acknowledges this. | yes | fixed |
| SX3 | important | R/item_cat_fit.R (`.catfit_simulate`), `.catplot_residual_band` | Same worker-error problem. The `parallel = TRUE` default makes it the normal path, and it fails with `$ operator is invalid for atomic vectors`. | partly (default flip confirmed; failure path not run) | fixed |
| SX4 | important | rasch_book chapters/category-fit.qmd:400,406,413; scripts/category-fit/*.R | Book calls do not pass `parallel`. Without mc.cores they warn, and with it they nest daemons inside mclapply. Add `parallel = FALSE`. | yes (qmd calls) | fixed |
| SX5 | important | dev/sx2_cml/step5_wy_holm.R:75 | `p_floor` uses fixed B = 400. Replications with dropped draws have a higher floor and are not counted. `holm_floor` assumes the same. | yes | fixed |
| SX6 | nit | R/item_sx2.R:211 | `set.seed()` without restoring the caller's RNG. The same applies to RMitemCatFit. | yes | fixed |
| SX7 | nit | tests/testthat/test-item_sx2.R:235 | The probe's daemon is still running when the parallel call starts. Call `daemons(0)` after the probe. | yes | fixed |

## Fixes (user: "fix all seven", 2026-12-08)

- **SX1:** `"\u2013"`. R/ has no non-ASCII characters outside roxygen comments.
- **SX2, SX3:** one check in the shared `.maybe_parallel_lapply()`
  (R/person_fit.R). Any `mirai::is_error_value()` result stops with the
  worker's message plus a hint about `load_all()` versus the installed
  package. This covers RMitemSX2, RMitemCatFit, RMitemCatFitPlot and
  RMpersonFit. Checked directly: a worker `stop("boom")` gives "A parallel
  worker failed: ... boom in worker", and a clean run is unchanged.
- **SX4:** `parallel = FALSE` on the calls that use it (RMitemCatFit, and
  RMitemCatFitPlot residuals with `fit`). rasch_book chapters/category-fit.qmd
  lines 400, 413, 471; rasch_book scripts/category-fit/residual_band_check.R and
  restscore_discrimination_check.R; and the same two dev originals in
  dev/category_conditional_null/R/. Saved results are unaffected, because
  parallel and sequential runs agree.
- **SX5:** the floor is per replication, `1/(B - draws_dropped + 1)`. `holm_floor` is
  kept as the nominal value at full B, and the summary now stores the
  `dropped` distribution. Rerun: null and every misfit column except `p_floor`
  are identical. `p_floor` changed in 5 of 52 cells, all step 4a poly n = 150
  (max +.12). Step 2a Holm detection still equals `p_floor` (max diff 1e-16),
  so the dev qmd text stands, and the qmd does not show `p_floor`.
- **SX6:** fixed by the house convention, not as proposed.
  `?easyRasch2-reproducibility` documents that seeded functions advance and do not
  restore `.Random.seed` (17 functions). Restoring it in RMitemSX2 alone would
  break that convention. RMitemSX2 was missing from the documented list and is
  added now. Its `seed` parameter already links the page.
- **SX7:** `mirai::daemons(0L)` after the probe.

Tests: person_fit, item_cat_fit, item_sx2 all pass, with mc.cores = 2 and the
package installed, so the parallel SX2 test ran and was not skipped.
