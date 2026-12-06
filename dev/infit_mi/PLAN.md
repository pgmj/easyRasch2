# Corrected p-values for RMitemInfitMI() and RMitemInfitCutoffMI()

Plan written 2026-11-27. No code has been changed. Every "now" statement below
was checked against the source on that date.

## Where the pair stands now

| | Complete data | Imputed data |
|---|---|---|
| Cutoff function | `RMitemInfitCutoff()` | `RMitemInfitCutoffMI()` |
| `iterations` | 400, one simulated dataset each | 500 in total, split across the `m` imputations |
| `hdci_width` | 0.95 (descriptive) | 0.999 (decision rule) |
| Flagging | Westfall-Young corrected p (`p_value = NULL`) | interval only |
| Arguments | `data, cutoff, p_value, correction, alpha, output, sort, statistic` | `mids_object, cutoff, output, sort` |
| Outfit | `statistic = "outfit"` | not available |

`RMitemInfitCutoffMI()` runs `RMitemInfitCutoff()` once per completed dataset
and stacks the simulations. `RMitemInfitMI()` pools the observed infit with
Rubin's rules and flags it against the interval from the stacked simulations.
`RMitemInfit()` already refuses an MI cutoff object (`conditional_infit.R:267`).

jamovi `iteminfitmi` defaults to `hdciWidth = 99` (0.99) and 500 iterations, so
it already differs from the package's 0.999.

## Step 0: the iteration-column bug (independent of everything else)

`infit_cutoff_mi.R:288` overwrites the stacked `iteration` column with
`seq_len(nrow %/% k)`. Rows come item-within-iteration, so the recycled
vector gives each item of a simulated dataset a different iteration number.
Reproduced 2026-11-27 (k = 6, m = 2, 20 iterations): iteration 1 holds item 1
from three different simulated datasets. The comment below the line says the
original numbering is kept, the opposite of what the code does.

- **Effect now:** none on results. The interval uses each item's marginal
  distribution, and `RMitemInfitPlot()` uses the marginals too.
- **Why it matters:** any Westfall-Young step-down needs the items of one
  simulated dataset together, keyed by `(imputation, iteration)`.
- **Fix:** delete the line and the comment. Add a test that every
  `(imputation, iteration)` pair holds `k` rows, one per item. Can ship on its
  own with no NEWS entry beyond a one-line bug fix, since no output value moves.

## The statistical question

The complete-data p-value compares an observed infit vector with infit vectors
simulated under the fitted model, then corrects across items with the
Westfall-Young max-t step-down (Johansson, 2026). Under imputation, the observed
quantity is the pooled infit, the mean over `m` completed datasets. What null
should it be compared with?

Two features of imputed data matter.

1. **Spread.** Written before Stage 1: "averaging shrinks the spread". Stage
   1 showed the comparison that matters is with complete data, and there the
   pooled infit is about 20% *wider* (see the Stage 1 results below).
   Averaging narrows it only relative to a single imputed dataset.
2. **The imputation model can bias infit.** `polr` and `pmm` impute each item
   from the other items. That is close to, but not the same as, the Rasch
   model, and imputed responses may agree with the rest of the scale more or
   less than Rasch data would. The likely sign is overfit (infit below 1) on
   items with many imputed cells, but this is a hypothesis to measure, not an
   established result. Complete-data simulations contain no imputed cells, so
   no null built from them can carry this bias.

### Option A: pooled observed against the stacked null

Use the current cutoff object (after Step 0) unchanged. Compare the pooled
infit with the stacked per-imputation simulations.

- Cost: nothing beyond the current cutoff run.
- Problem: the stacked null is simulated from complete datasets, so it has
  the spread of complete-data infit. Stage 1 found the pooled infit about 20%
  wider than that, so A should flag **more** often than its nominal level.
  (The pre-Stage 1 version of this line predicted the opposite.) Point 2 is
  not modelled at all.

### Option B: test within each imputation, then combine

Run the complete-data test in each completed dataset against that dataset's
own simulations, then combine the `m` corrected p-values per item, for example
by their median.

- Cost: the same model fits as now, but `iterations` would have to mean "per
  imputation", since 500 split over m = 5 leaves 100 each.
- Problem: point 2 is not modelled. The plain median of `m` dependent p-values
  is not guaranteed to be valid. Twice the median is valid under any
  dependence, at a cost in power. Which of the two holds up here is an
  empirical question.

### Option C: simulate the whole pipeline (recommended target)

Each replicate does what the analyst did:

1. Simulate a complete dataset from the fitted Rasch model (CML thresholds and
   resampled WLE locations from a randomly chosen completed dataset, the same
   `dgp = "resample"` as `RMitemInfitCutoff()`).
2. Delete the cells that were missing in the real data (`mids_object$where`).
3. Re-impute with the analyst's own `mice` settings, read from the `mids`
   object (`method`, `predictorMatrix`, `visitSequence`, `blocks`, `post`,
   `m`, and `iteration` as `maxit`).
4. Compute the pooled infit over the `m` re-imputed datasets.

The replicates then form a null for the pooled statistic itself, imputation
included. `.bootstrap_pvalues()` and the step-down apply unchanged, one row per
replicate and one column per item.

- Models both points 1 and 2.
- The package already keeps the real missingness pattern in its cutoff
  simulations elsewhere (the Q3 resample keeps NA masks), so this is in line
  with house practice.
- Cost: one `mice` run per replicate on top of `m` model fits. Measured in the
  container on 500 respondents, 9 phq9 items, 10% missing, m = 5, maxit = 10:
  **polr 11.5 s per run, pmm 1.0 s**, and five infit fits together 0.5 s. At
  400 replicates that is about 80 min single-core for polr (around 8 min on
  10 workers) and 7 min single-core for pmm. The host will be faster. polr is
  the cost problem.
- Limit: the fixed mask treats missingness as unrelated to the simulated
  values. Under MAR on item scores that is an approximation, which the
  calibration study should test.

## Calibration study

Johansson (2026) covers complete data only, so nothing here ships without its
own null calibration. Staged so that the cheap stage decides whether the
expensive one is needed. **Ask before running anything.** Per CLAUDE.md, only
smoke tests run in the container (4 workers, small reps). Full runs are
written as host scripts. Outputs go in `.gitignore` before the first run, and
the study becomes a rasch_book chapter with its dev qmd rendered to Typst.

**Stage 1: what imputation does to infit under the null (no bootstrap).**
Reduced 2026-11-28 to 8 cells: 2 item sets (phq9, 20 dichotomous) x n = 250,
500 x pmm, polr, all at 25% MCAR, 500 replicates. MAR moves to the Option C
stages. Each replicate is paired: infit on the complete data (T0), then on
the same data after deletion and imputation.
Simulate Rasch data, mask, impute, and compare three distributions per item:
complete-data infit, single-imputation infit, and pooled infit. This measures
points 1 and 2 directly, in sign and size. Cost is one `mice` run per
replicate: 1000 replicates with polr is about 3 CPU hours. If the pooled
distribution matches the stacked one closely in centre and spread, Option A
may be enough and Stage 3 shrinks.

**Stage 1b: rf and restscore imputation (added 2026-12-02).** The Stage 1
grid with mice `rf` and a restscore pmm (`rspmm`), paired with the Stage 1 pmm
cells. Criterion: agreement of the pooled infit with complete-data infit
(correlation, RMSE, paired MSE difference against pmm), plus cost. Script
`dev/infit_mi/stage1b_rf_restscore.R`. See the 2026-12-02 log entries.

**Stage 2: familywise error of A and B under the null.**
Reduced 2026-11-28 to the Stage 1 grid (8 cells: phq9, dich20 x n = 250, 500
x pmm, polr, 25% MCAR), with C moved to its own stage. Script
`dev/infit_mi/stage2_fwer_ab.R`. Same seeds as Stage 1, so each replicate
reuses Stage 1's complete data, mask and imputations. Per replicate:
reference (complete-data test, B = 100), Option A (pooled infit vs the
stacked 5 x 100 simulations, the current default of 500 split over m = 5),
and Option B (each completed dataset against its own 100 simulations,
combined by the median and twice the median of the corrected p). Infit and
outfit are both tested from the same simulations. 500 replicates per cell
(Monte Carlo SE about 1 point at 5%). The reference at the same B = 100
shows how much of any excess is the iteration count: Westfall-Young gave
6.8% at 100 and 4.3% at 400 on complete data.

**Stage 3a: pmm vs polr, detection power with an oracle null.** Added
2026-11-30, before any Option C run. Under C the null re-imputes with the
analyst's method, so both methods are calibrated by construction under MCAR
and the choice rests on power and cost. Script
`dev/infit_mi/stage3a_power_pmm_polr.R`: phq9 parameters, 25% MCAR, n = 250 and
500, I5 misfitting (underfit: second dimension rho = 0.85; overfit: GPCM slope
1.6), 500 paired replicates per cell (the same masked data imputed by both
methods). The pooled infit is tested against Stage 1's null for the same
method and n (Westfall-Young), and complete-data infit against Stage 1's T0
null as the reference. **Decision rule, agreed before the run:** power = I5
flagged in the right direction at corrected p < .05. If polr's power is at
most 3 points above pmm's in every cell, use pmm; otherwise use polr. The
full C calibration then runs with the chosen method only.

**Stage 3: polr and detection.**
Option C with polr in a reduced grid (one n, 200 replicates, B = 100), plus
detection at the paper's realistic misfit (rho = .85 on q5). Run only for the
options that pass Stage 2.

Rough cost of Option C cells: replicates x B x one mice run. With pmm, a
Stage 2 cell is about 500 x 200 x 1.5 s, roughly 40 CPU hours. A polr cell
at the same settings would be around 300, hence the reduced Stage 3 grid.
Recompute these from a host timing run before committing to a grid.

## Implementation, after calibration

Written for Option C. B or A would reuse most of it.

**`RMitemInfitCutoffMI()`**
- `iterations` becomes the number of pipeline replicates, default 400, not a
  total split across imputations. **Breaking: the meaning of the argument
  changes.**
- `hdci_width` default 0.95, as in `RMitemInfitCutoff()`, once flagging uses
  the p-value.
- `$results`: one row per replicate and item, with `iteration`, `Item`,
  `InfitMSQ`, `OutfitMSQ` holding pooled values. `RMitemInfitPlot()` then
  shows the null of the statistic it is compared with, unchanged.
- A new field marking the null type (for example `null = "pipeline"`), so
  `RMitemInfitMI()` can recognise old stacked objects and fall back to
  interval flagging for them with a message.
- Failed replicates (mice or CML failure) dropped and reported with
  `.notify_dropped_resamples()`, as elsewhere.
- Reuse the per-iteration simulator from `infit_cutoff.R` for step 1.

**`RMitemInfitMI()`**
- Arguments in the complete-data order:
  `mids_object, cutoff, p_value = NULL, correction, alpha, output, sort,
  statistic`. `p_value = NULL` resolves as in `RMitemInfit()`.
- Columns and `Flagged` coding as in `RMitemInfit()`: `p_infit`,
  `padj_infit`, `Flagged` as `"underfit"` / `"overfit"` / `""`.
- `statistic = "outfit"` for parity, since the cutoff object already stores
  `OutfitMSQ`.
- The iteration-count reminders (`.notify_low_iterations()`, the caption note)
  apply unchanged.

**Tests:** `test-infit_mi.R`, the snapshot tests, and a null smoke test that
the p-values are roughly uniform at small B. Full suite, since the cutoff
object shape changes.

**Docs:** remove the "planned" paragraphs in both help pages, the section on
interval width, add the run-time section below to
`RMitemInfitCutoffMI()`, NEWS (breaking: `iterations` meaning, `hdci_width` default,
flagged items change), README if it shows the MI pair, `_pkgdown.yml` needs
nothing. Link the new rasch_book chapter from both help pages.

**Help-page text for `RMitemInfitCutoffMI()`, run time (draft 2026-12-04,
numbers from Stage 4, `dev/infit_mi.qmd` Table 3).** To go into a
`@section Run time:` once Option C is implemented. Re-time on the
implemented function before release, since the package version may differ
from the study script.

> Each of the `iterations` replicates simulates a dataset, deletes the same
> cells as in `mids_object`, imputes it again with the same `mice` settings
> and fits the model to every completed dataset, so the run time is roughly
> `iterations` times one call to `mice()` plus `m` model fits. Most of it is
> `mice()`, whose cost grows faster than the number of items and slowly with
> the number of respondents. Median times with the default
> `iterations = 400`, on one core of an Apple M4 Max, `mice` with `pmm`,
> `m = 5`, `maxit = 5`, 25% of responses missing:
>
> | Items | Respondents | Time |
> |---|---|---|
> | 9, four categories | 250 | about 1.5 min |
> | 9, four categories | 500 | about 2 min |
> | 20, dichotomous | 250 | about 4.5 min |
>
> The time scales about linearly with `iterations`, `m` and `maxit`, and
> drops with the number of parallel workers (`parallel = TRUE`). The
> complete-data `RMitemInfitCutoff()` takes 7 to 17 seconds for the same
> data. A predictor matrix from `mice::quickpred()` makes each `mice()` call
> cheaper on long scales, and the null uses whatever imputation model the
> `mids` object holds. Smaller `iterations` (100 to 200) keep the error rate
> but give p-values that vary more between seeds. Use them to explore, and
> the default or more before reporting, in particular when an item's
> p-value is close to `alpha`.

Check before shipping: whether "linearly with `m` and `maxit`" holds (not
measured; maxit 10 to 5 saved about 27% on phq9 in the smoke tests, so it is
less than linear because the model fits are a fixed part), and the parallel
argument name in the implemented function.

**jamovi (ask first, package boundary):** `iteminfitmi.a.yaml` `hdciWidth`
99 -> 95, `iterations` 500 -> 400 and its label "Total simulation
iterations", a p-value option, and the caption. Pinned by GitHub SHA, so it
follows the package commit.

## Decisions (user, 2026-11-28)

1. **Option C is the target. The cheap options (A, B) are calibrated first.**
2. **Yes** to the breaking change in what `iterations` means.
3. **Step 0 waits.** Run the calibration first and see how much is done
   before easyRasch2 1.5.0 goes to CRAN.
4. **Yes** to `statistic = "outfit"`, if it is very cheap. It should be: the
   cutoff object already stores `OutfitMSQ`, and `RMitemInfit()` has the
   column-name plumbing to copy.
5. **polr is the preferred imputation method**, but it needs its own
   calibration. The user's observation, anecdotal so far, is that the pooled
   infit SE has always been smaller with polr than with pmm. A smaller SE is
   only better if it is still calibrated, so Stage 1 compares Rubin's pooled
   SE with the empirical SD of the pooled infit under both methods.

6. **Default `iterations = 400` (user, 2026-12-04)** for the Option C
   `RMitemInfitCutoffMI()`, as for `RMitemInfitCutoff()`. Stage 4 showed
   B = 100, 200 and 400 all calibrated, so B is chosen for stability of the
   p-value between seeds (Monte Carlo SE near p = .05: .022, .015, .011)
   and consistency with the complete-data function. Cost at 400: 1.5 to
   4.5 min per test on one core for 9 to 20 items. Help page gets run-time
   examples (draft text in the implementation section).

7. **Implementation details (user, 2026-12-04, before coding):**
   - `RMitemInfitMI()` **errors** on a complete-data `RMitemInfitCutoff()`
     object, mirroring `RMitemInfit()`'s refusal of an MI object. Comparing
     the pooled infit with a complete-data null is Option A (Stage 2: FWER
     12-18%).
   - `Infit_SE` (Rubin's pooled SE) **stays**. With `statistic = "outfit"`
     it becomes `Outfit_SE`, from iarm's `Outfit.se`.
   - The pooled null values in `$results` stay **unrounded**, as Stage 4
     calibrated them.
   - `statistic = "outfit"` is optional; the default stays `"infit"`.
   - Failed replicates are reported in the caption with `.attrition_clause()`,
     as `RMitemInfitCutoff()` does, not with `.notify_dropped_resamples()`,
     whose message is about bootstrap resamples. The object also keeps a
     table of failure reasons (validation, mice, fit).

8. **No auxiliary variables (user, 2026-12-04).** The package keeps refusing
   non-item columns in the mids object. Option C reads the mice settings
   from the mids, and jamovi `iteminfitmi` currently imputes with `auxVars`
   and then strips them with `complete(action = "long")` +
   `mice::as.mids()` on the items. Checked: that round trip leaves
   `iteration = 0`, mice's default `method` (not the analyst's) and an
   items-only `predictorMatrix`, so an Option C null built from it would
   re-impute with no iterations and a different model, silently. Hence:
   - **Guard:** `RMitemInfitCutoffMI()` stops on a mids with
     `iteration == 0`, saying the null needs the mice settings of the
     imputation that was analysed.
   - **jamovi:** remove `auxVars` from `iteminfitmi` when the module is
     updated to the Option C package version (ask first, package boundary),
     and pass the mids object directly, no round trip.
   - Auxiliary support (an `items` argument, resampling whole respondents
     with their auxiliary values and mask row) would need its own
     calibration and is not planned.

## Log

- 2026-11-28: Stage 1 script written, `dev/infit_mi/stage1_null_shift.R`
  (first 32 cells, then reduced to 8 the same day, see Stage 1). Calls package internals
  through `load_all()`, so it does not depend on the Step 0 bug. Smoke test
  run in the container (4 workers, 4 reps per cell): all 32 cells ran, no
  failed replicates, imputed shares hit the 10% / 25% targets under both
  mechanisms. One cell (dich20, n = 500, 25%, MAR, polr) took 5.1 min once
  and 0.2 min on a rerun alone. A single polr mice run on that cell's data
  takes 10.7 s with no warnings or fallbacks, so the 5.1 min was transient
  container load. Full-run estimate for the reduced 8-cell grid: about 6-7 CPU
  hours, roughly 40 min on 10 host workers.

## References still needed

None of these are in `articles/`. Full texts to be supplied by the user
before anything is cited. Not verified, not fetched.

- Schomaker, M., & Heumann, C. (2018). Bootstrap inference when using
  multiple imputation. *Statistics in Medicine*. On combining resampling with
  imputation, the closest precedent for Option C.
- Eekhout, I., van de Wiel, M. A., & Heymans, M. W. (2017). Methods for
  significance testing of categorical covariates in logistic regression
  models after multiple imputation. *BMC Medical Research Methodology*. The
  median-p rule in Option B.
- Vovk, V., & Wang, R. (2020). Combining p-values via averaging.
  *Biometrika*. The validity of twice the median under arbitrary dependence.

- 2026-11-28: **Stage 1 results** (host run, 8 cells x 500 replicates, all 5
  imputations succeeded in every replicate, imputed share 25.0%, item 1 left
  out as it is never imputed). Bootstrap SE of an SD ratio about 0.035.
  1. **Spread is the large effect.** sd(Tbar) / sd(T0) = 1.20 to 1.24 per cell
     (items 1.13 to 1.32), every item in every cell above 1. A single imputed
     dataset: 1.32 to 1.40. Same for pmm and polr. So the pooled infit varies
     about 20% more than complete-data infit, and any null simulated from
     complete data (Options A and B) is too narrow. Rough normal-approximation
     consequence: a per-item two-sided 5% test would reject about 11% of the
     time. This is an approximation, not a measured rate. Stage 2 measures it.
  2. **Shift is small.** pmm: |mean Tbar - T0| at most 0.009, at most 0.14 SD
     of T0. polr on dich20: small shifts in both directions (at most 0.014, 0.24
     SD), but beyond 2.5 SE in 10 of 19 items at n = 250 and 5 at n = 500.
     polr on phq9: a consistent underfit shift on I4, I8 and I9 (+0.009 to
     +0.022, 0.10 to 0.26 SD, 3 to 7 SE), smaller at n = 500 for I4 and I8 but not
     I9. These are q4, q8, q9: the two hardest items, both with narrow
     threshold spread, and the easiest one. Why polr does this is not
     measured.
  3. **polr vs pmm SE.** Rubin's pooled SE is smaller with polr in 52 of 54
     item comparisons, but only by 1-3% (dich20 3.4%, phq9 1-2%), from a 1-12%
     smaller between-imputation SD. The empirical SD of the pooled infit is
     the same under both (ratio 0.98-1.02, polr smaller in only 28 of 54). So
     the user's observation holds in direction. But the smaller polr SE is
     not more precision: it reflects slightly less between-imputation
     variance for the same actual variability.
  4. **Rubin SE overstates the empirical SD** by 10-26% under both methods. The
     iarm SE on complete data overstates it by 12-35% already (Mueller 2020's
     point), so pooling adds no further miscalibration.
  **Implication for the plan:** A and B are both expected to be liberal, A by
  the ~20% spread inflation and B by more (single imputed datasets, ~35%).
  This favours C. Stage 2 should measure the FWER of A and B before anything
  else is built.
- 2026-11-28: Stage 2 script written, `dev/infit_mi/stage2_fwer_ab.R`. Smoke
  test in the container (4 workers, 4 reps, B = 20): all 8 cells ran, no failed
  replicates, all 5 imputations kept. T0 and the pooled infit match Stage 1's
  cells to 1e-9, which confirms the shared seeds. Timing of one replicate at
  B = 100, single core in the container: phq9 n = 500 polr 40 s, pmm 31 s,
  dich20 n = 500 polr 28 s. Full run (4000 replicates) about 25-30 CPU hours,
  2-3 hours on 10 host workers. Saved in blocks of 50 replicates, so a restart
  loses at most one block per cell. `stage2_reps*.rds` added to `.gitignore`
  (per-replicate rows). `stage2_summary.rds` (FWER table plus per-item
  uncorrected rejection rates) is tracked.
- 2026-11-29: **Stage 2 results** (host run, 8 cells x 500 replicates, no
  failed replicates, all 5 imputations kept. Simulation attrition only in phq9
  n = 250, mean 99.5 of 100 per imputation, minimum 67). Monte Carlo SE about
  1 point at 5%, 1.6 at 16%. Nominal FWER 5%, B = 100 throughout.
  1. **Infit, familywise error (%):** reference 1.0-5.4, Option A 11.8-18.4,
     B median 12.0-17.2, B twice-median 5.2-8.0. polr is 0-3 points above
     pmm in most cells.
  2. **Infit, uncorrected per-item rate (%):** reference 3.4-5.0, A 8.5-11.0,
     a single imputed dataset (B1) 11.2-14.2. The Stage 1 normal
     approximation (about 11% for A) was close, slightly high.
  3. **Outfit:** phq9 like infit (A 10.4-14.6, twice-median 3.2-5.8). dich20
     outfit FWER is not inflated (A 0.8-2.2, reference 1.6-2.2), even though
     its per-item A rate is 5.0-5.4 against 3.2. Not investigated.
  4. **Reference on dich20 infit is conservative** (FWER 1.0-3.2, per item
     3.4-3.6). Not investigated. It is the complete-data method at B = 100.
  **Implication:** A and B-median are liberal by a factor of about three, so
  neither can ship. Twice the median is the only cheap rule near 5%, but it
  sits 2-5 points above the reference in the same cells, and its validity
  argument (Vovk & Wang) assumes valid per-imputation p-values, which item 2
  shows they are not (11-14% per item). It would also cost power. Option C is
  the next step.
- 2026-11-30: Stage 3a script written, `dev/infit_mi/stage3a_power_pmm_polr.R`,
  decision rule fixed with the user before running. Smoke test in the
  container (4 workers, 4 reps): all 4 cells ran, no failures, all 5
  imputations kept for both methods. Injected misfit lands where intended:
  mean complete-data I5 infit 1.29-1.33 (underfit) and 0.74-0.81 (overfit),
  against about 1.25 and 0.80 in the earlier calibrations. Oracle nulls: 500
  pooled-infit rows per method and n, 1000 complete-data rows. Full run
  estimate about 4-5 CPU hours, 30 min on 10 host workers.
  `stage3a_reps*.rds` added to `.gitignore`.
- 2026-11-30: **Stage 3a results** (host run, 4 cells x 500 paired
  replicates, no failures, all 5 imputations kept for both methods). Injected
  misfit: mean complete-data I5 infit 1.24-1.25 (underfit), 0.78 (overfit).
  Corrected power for I5 in the right direction (oracle null, Westfall-Young,
  alpha .05), polr - pmm with paired SE:
  | Cell | complete | pmm | polr | polr - pmm |
  |---|---|---|---|---|
  | n = 250 underfit | 57.8 | 40.2 | 33.8 | -6.4 (1.7) |
  | n = 250 overfit | 44.2 | 27.0 | 18.4 | -8.6 (1.5) |
  | n = 500 underfit | 87.4 | 64.4 | 66.4 | +2.0 (1.6) |
  | n = 500 overfit | 90.4 | 69.2 | 68.0 | -1.2 (1.6) |
  **Decision by the pre-agreed rule: pmm** (polr at most 2.0 points ahead in
  every cell). Notes: (1) at n = 250 polr is clearly worse, and dilutes
  overfit more (mean pooled I5 0.794 vs pmm 0.782). (2) Uncorrected power
  favours polr at n = 500 (underfit 92.0 vs 83.2, overfit 93.6 vs 90.4),
  but not after correction. Its I5 null SD there is smaller (0.066 vs
  0.073). Why the gap closes under Westfall-Young is not investigated. (3)
  The upper 95% bound of the +2.0 is about 5 points, so a polr advantage of
  up to 5 at n = 500 underfit is not excluded. The rule was set on the point
  estimate. (4) 25% missingness costs 17-23 points of corrected power against
  complete data, under either method. Next: Option C calibration with pmm
  only.
- 2026-12-02: **Read Yanarateş (2026, APM, `articles/`)**, which compares mice
  cart, rf, pmm, norm and boot for CFA, with rf closest to the complete-data
  results. It does not change the plan, for four reasons. (1) It measures only
  the mean difference from the complete-data CFI/TLI and factor congruence.
  That is our "shift", which Stage 1 found small. Spread, Type I error and
  coverage are not studied, and "rf gives lower SE" refers to the Monte Carlo
  SE of that mean. (2) Its ordinal arm (n = 500, congruence only) shows no
  method difference (0.998-1.000, differences below the SDs) and has no polr.
  (3) MAR looks better than MCAR because only X1-X5 were amputed, so the
  missing share differs. (4) maxit is not reported, rf uses 10 trees, and the
  ANOVAs on cell summaries test nothing useful. Table 8 PMM MAR rho .6 20%
  reads -0.0011, probably -0.0111. **What we borrow:** paired agreement with
  the complete-data statistic is the right criterion for comparing imputation
  methods under Option C, where every method is calibrated by construction and
  the choice rests on power. From the Stage 1 cells (median over items 2..k):
  | Cell | cor(T0, Tbar) pmm / polr | RMSE(Tbar - T0) pmm / polr | cor(T0, T1) pmm |
  |---|---|---|---|
  | dich20 n = 250 | .775 / .767 | .044 / .046 | .694 |
  | dich20 n = 500 | .778 / .782 | .032 / .032 | .706 |
  | phq9 n = 250 | .779 / .771 | .064 / .063 | .693 |
  | phq9 n = 500 | .785 / .781 | .044 / .044 | .697 |
  pmm and polr cannot be told apart. Pooling over m = 5 raises the correlation
  from about .70 (one imputed dataset) to .78, so the pooled infit keeps about
  60% of the complete-data variance, in line with Stage 3a's power loss.
  Decision (user): add rf and restscore imputation to Stage 1 as Stage 1b.
- 2026-12-02: **Stage 1b script written**, `dev/infit_mi/stage1b_rf_restscore.R`.
  Adds two methods to the Stage 1 grid (phq9, dich20 x n = 250, 500, 25% MCAR,
  m = 5, maxit = 10, 500 reps):
  - `rf`: mice random forest (ranger, the mice default of 10 trees) on numeric
    item scores, one thread per worker.
  - `rspmm`: restscore pmm, a custom `mice.impute.rspmm()` that runs pmm with
    one predictor, the sum of the other items' current values. Under the Rasch
    model an item depends on the others only through that restscore, so this
    matches the analysis model. The run sets `eps = 0` and
    `remove.collinear = FALSE` so mice never drops an item from the sum, and
    the method stops if a column is missing. (My idea, not from the paper.
    Under Option C it would need to be exported, because the re-imputation
    reads the method names from the `mids` object.)
  Seeds are those of the Stage 1 pmm cell with the same arm and n, so complete
  data, T0 and the mask are identical rep for rep, and the summary has a paired
  MSE difference against pmm per item. polr (different Stage 1 seeds) enters
  unpaired. mice run time per replicate is recorded.
  **Smoke test** (container, 4 workers, 4 reps): all 8 cells ran, no failures,
  all 5 imputations kept, imputed share 0.243-0.246, T0 matches Stage 1 pmm to
  2e-8. Median mice time per run in the container (pmm about 1 s in Stage 1):
  rf 1.9 s (phq9 n = 250), 2.9 s (phq9 500), 5.8 s (dich20 250), 9.8 s
  (dich20 500). rspmm 0.2-0.9 s. Four replicates say nothing about the
  agreement metrics. Full run estimate about 4 CPU hours, roughly 25 min on 10
  host workers. Output covered by `.gitignore` (`*cells*/`, `*smoke*.rds`).
  `stage1b_summary.rds` is tracked, its dated copy is ignored.
- 2026-12-02: **Stage 1b results** (host run, 8 cells x 500 replicates, no
  failed replicates, all 5 imputations kept, imputed share 25.0%, T0 identical
  to the Stage 1 pmm cells in every paired row). Medians over items 2..k.
  | Cell | cor(T0, Tbar) pmm / polr / rf / rspmm | RMSE pmm / rf / rspmm | sd(Tbar)/sd(T0) pmm / rf / rspmm |
  |---|---|---|---|
  | dich20 n = 250 | .775 / .767 / .780 / .781 | .044 / .042 / .041 | 1.21 / 1.14 / 1.11 |
  | dich20 n = 500 | .778 / .782 / .787 / .767 | .032 / .031 / .030 | 1.24 / 1.20 / 1.15 |
  | phq9 n = 250 | .779 / .771 / .772 / .766 | .064 / .063 / .060 | 1.24 / 1.16 / 1.13 |
  | phq9 n = 500 | .785 / .781 / .790 / .778 | .044 / .043 / .042 | 1.24 / 1.19 / 1.14 |
  1. **Correlation with T0 does not improve.** All four methods sit at
     .77-.79. The per-item correlation SE at 500 reps is about .017, so these
     differences are noise.
  2. **Paired MSE against pmm (same replicates):** rf 6-11% lower, rspmm 8-13%
     lower (medians over items). Items significantly better at 2.5 SE: rf 2-6
     per cell, rspmm 2-6. Significantly worse: none for either.
  3. **The gain comes from less added spread, not more retained signal.**
     sd(Tbar)/sd(T0) drops from 1.20-1.24 (pmm) to 1.14-1.20 (rf) and
     1.11-1.15 (rspmm), with the correlation unchanged.
  4. **Shift:** rspmm has none (0 of 54 item-cells beyond 2.5 SE, max 0.07
     SD). rf shifts 7 of 54, up to 0.20 SD (phq9 I9 underfit at n = 500, the
     same item polr shifted). pmm 10, polr 22.
  5. **Rubin SE overstates the empirical SD more under rspmm** (21-32%, against
     8-16% for pmm), because its spread is smaller while the SE is not.
     Irrelevant for Option C, which does not use the Rubin SE.
  6. **Cost per mice run (host):** rf 1.2-5.4 s, rspmm 0.2-0.7 s. Stage 1 did
     not time pmm on the host. In the container pmm was about 1 s.
  **Reading:** rspmm is the most promising (no shift, narrowest null, lowest
  MSE, cheapest), rf is dominated by it. But a narrower null only buys power
  if the misfit signal survives, and an imputation model built on the Rasch
  restscore could dilute misfit, especially multidimensional misfit, which
  the restscore does not see. Stage 1b cannot tell, because it runs under the
  null only. **Next, needs a yes:** add rspmm to the Stage 3a power design
  (same data, same decision rule against pmm).
- 2026-12-02: **Stage 3b script written**, `dev/infit_mi/stage3b_power_rspmm.R`
  (user said yes to the rspmm power check). Stage 3a's design and seeds, so
  each replicate's misfit data, T0, mask and mice seed are identical. Only
  the rspmm imputation is new, and pmm's pooled infit is read from
  `stage3a_reps.rds` and paired rep for rep (the script stops if T0 differs).
  Oracle nulls: pmm from Stage 1, rspmm from Stage 1b (500 each). The I5 null
  SD is already about 10% narrower under rspmm (n = 250: 0.087 vs 0.098;
  n = 500: 0.067 vs 0.073). Whether power gains depends on how much of I5's
  misfit rspmm keeps.
  **Decision rule, proposed, needs the user's confirmation before the host
  run:** adopt rspmm only if it beats pmm by more than 3 points of corrected
  power in at least one cell AND is no more than 3 points behind in any cell.
  Otherwise keep pmm. It leans towards pmm because rspmm means exporting a
  custom mice method.
  **Smoke test** (container, 4 workers, 4 reps): all 4 cells ran, no
  failures, all 5 imputations kept, T0 matches Stage 3a to 1e-8, rspmm mice
  run 0.25-0.37 s. `stage3b_reps*.rds` added to `.gitignore`. Full run: one
  rspmm mice run plus 5 infit fits per replicate, 2000 replicates, roughly
  30-40 CPU min, a few minutes on 10 host workers.
- 2026-12-02: **Stage 3b results** (host run, 4 cells x 500 paired replicates,
  no failures, all 5 imputations kept, T0 identical to Stage 3a, pmm power
  reproduces Stage 3a exactly). The run went ahead without an explicit
  confirmation of the proposed rule. The outcome is pmm under that rule and
  under both alternatives that were offered (symmetric, or rspmm ahead in
  both underfit cells), so it does not hinge on the choice.
  Corrected power for I5 in the right direction (oracle null, Westfall-Young,
  alpha .05), rspmm - pmm with paired SE:
  | Cell | complete | pmm | rspmm | rspmm - pmm |
  |---|---|---|---|---|
  | n = 250 underfit | 57.8 | 40.2 | 44.0 | +3.8 (1.7) |
  | n = 250 overfit | 44.2 | 27.0 | 26.4 | -0.6 (1.4) |
  | n = 500 underfit | 87.4 | 64.4 | 59.8 | -4.6 (1.6) |
  | n = 500 overfit | 90.4 | 69.2 | 63.0 | -6.2 (1.7) |
  **Decision: pmm** (rspmm ahead by more than 3 in one cell, but more than 3
  behind in two).
  1. **rspmm dilutes the misfit, in both directions.** Mean pooled I5 infit:
     overfit T0 0.780, pmm 0.780-0.782, rspmm 0.806-0.808; underfit T0
     1.241-1.249, pmm 1.234-1.240, rspmm 1.213-1.221. About 12% of the
     distance from 1 is lost under rspmm, almost none under pmm. The I5 null
     SD is 9-11% narrower under rspmm, so the two roughly cancel. The net is a
     small gain at n = 250 underfit and a loss at n = 500.
  2. The expected weak spot (second-dimension underfit, which the restscore
     cannot see) was not the worst cell. Dilution was similar for underfit and
     overfit. Why rspmm dilutes is not measured.
  3. Uncorrected power differs by at most 1.6 points between the methods.
  4. Any false flag among the other eight items: rspmm 5.8-11.2% vs pmm
     9.4-13.8% at n = 500, equal at n = 250. In the overfit cells the
     complete-data reference is 11-14% too, the cascade from an overfitting
     I5, not a calibration failure.
  **Implication:** Stage 1b's lower MSE under the null came from pulling
  pooled infit towards 1, which also pulls real misfit towards 1. Agreement
  with complete data under the null is not a sufficient criterion for an
  imputation method. Power under misfit is. rf, which shrank the null spread
  less, was not power-tested. Nothing in Stage 1b suggests it would beat pmm.
  rspmm is not exported. **Next: Option C calibration with pmm, as before.**
- 2026-12-02: **Stage 3c script written**, `dev/infit_mi/stage3c_power_rf.R`.
  rf under misfit, plus a descriptive comparison of all four methods (pmm,
  polr, rf, rspmm) on the same Stage 3a replicates. **No decision rule (user):**
  the aim is to see how the methods compare in signal, noise and power,
  not only point estimates. Only rf is imputed here (mice "rf", 10 trees,
  one ranger thread per worker). pmm and polr come from `stage3a_reps.rds`,
  rspmm from `stage3b_reps.rds`, paired rep for rep (stops if T0 differs).
  All tests are recomputed against the oracle nulls (pmm, polr: Stage 1; rf,
  rspmm: Stage 1b). Per cell and method, for I5:
  - signal: mean pooled infit - 1, and retention = (mean Tbar - 1) /
    (mean T0 - 1), with a bootstrap SE over replicates (2000 resamples)
  - noise: sd(Tbar), sd(Tbar - T0) (the noise imputation adds), cor(T0, Tbar)
  - null: SD and 2.5 / 97.5% quantiles of the I5 null
  - separation: (mean Tbar - null mean) / null SD
  - power: corrected and uncorrected with binomial SE, paired difference
    against pmm with SE
  - cascade: any of the other eight items flagged
  - cost: median rf mice time
  Long tables of I5 under misfit and under the null (`i5_misfit`, `i5_null`
  in the summary) are saved for distribution plots in the dev qmd.
  **Smoke test** (container, 4 workers, 4 reps): all 4 cells ran, no
  failures, all 5 imputations kept, T0 matches Stages 3a and 3b to 1e-8, and
  the recomputed corrected p for pmm, polr and rspmm equal the stored Stage 3a
  and 3b values exactly. rf mice run 1.8-3.6 s in the container (host in
  Stage 1b: 1.2-2.0 s for phq9). `stage3c_reps*.rds` added to `.gitignore`.
  Full run: 2000 replicates, about 1 CPU hour, roughly 6-10 min on 10 host
  workers.
- 2026-12-02: **Stage 3c results** (host run, 4 cells x 500 paired replicates,
  no rf failures, all 5 imputations kept, T0 identical to Stages 3a and 3b).
  All four methods on the same replicates, I5 only. Retention = (mean Tbar -
  1) / (mean T0 - 1), bootstrap SE about 0.01. Added noise = sd(Tbar - T0).
  Separation = (mean Tbar - null mean) / null SD.
  | Cell | Method | Retention | Added noise | Null SD | Separation | Power (SE) | vs pmm (SE) |
  |---|---|---|---|---|---|---|---|
  | n250 underfit | complete | 1 | 0 | .083 | 3.00 | 57.8 (2.2) | +17.6 (2.2) |
  | | pmm | .97 | .076 | .098 | 2.47 | 40.2 (2.2) | |
  | | polr | .92 | .072 | .101 | 2.36 | 33.8 (2.1) | -6.4 (1.7) |
  | | rf | .94 | .070 | .092 | 2.44 | 35.6 (2.1) | -4.6 (1.6) |
  | | rspmm | .89 | .069 | .087 | 2.54 | 44.0 (2.2) | +3.8 (1.7) |
  | n250 overfit | complete | 1 | 0 | .083 | -2.66 | 44.2 (2.2) | +17.2 (2.1) |
  | | pmm | 1.00 | .054 | .098 | -2.20 | 27.0 (2.0) | |
  | | polr | .95 | .054 | .101 | -1.97 | 18.4 (1.7) | -8.6 (1.5) |
  | | rf | .86 | .050 | .092 | -2.16 | 23.0 (1.9) | -4.0 (1.4) |
  | | rspmm | .88 | .048 | .087 | -2.22 | 26.4 (2.0) | -0.6 (1.4) |
  | n500 underfit | complete | 1 | 0 | .058 | 4.09 | 87.4 (1.5) | +23.0 (2.0) |
  | | pmm | .97 | .050 | .073 | 3.13 | 64.4 (2.1) | |
  | | polr | .95 | .050 | .066 | 3.46 | 66.4 (2.1) | +2.0 (1.6) |
  | | rf | .96 | .049 | .072 | 3.04 | 57.8 (2.2) | -6.6 (1.5) |
  | | rspmm | .88 | .048 | .067 | 3.12 | 59.8 (2.2) | -4.6 (1.6) |
  | n500 overfit | complete | 1 | 0 | .058 | -3.82 | 90.4 (1.3) | +21.2 (1.9) |
  | | pmm | 1.00 | .038 | .073 | -3.06 | 69.2 (2.1) | |
  | | polr | .97 | .038 | .066 | -3.18 | 68.0 (2.1) | -1.2 (1.6) |
  | | rf | .90 | .035 | .072 | -2.92 | 62.2 (2.2) | -7.0 (1.7) |
  | | rspmm | .88 | .034 | .067 | -2.97 | 63.0 (2.2) | -6.2 (1.7) |
  1. **pmm is the only method that keeps essentially all of the misfit**
     (retention .97-1.00). polr keeps .92-.97, rf .86-.96 (worst for
     overfit), rspmm .88-.89 everywhere.
  2. **pmm also adds the most noise.** rf and rspmm add 5-12% less (sd(Tbar
     - T0)), and their null SDs are narrower. Across methods, less added
     noise goes with more dilution, a signal-noise trade-off. Why each method
     dilutes is not measured.
  3. **The trade-off nets out close to even**, and the mean-based measure
     (separation) and power agree in direction in all but one comparison
     (polr vs pmm at n500 overfit: separation favours polr by 0.12, power
     favours pmm by 1.2 points, both within noise).
  4. **rf is below pmm in power in all four cells** (-4.0 to -7.0, each
     beyond 2.5 SE), with the lowest separation of the imputed methods at
     n = 500. Its null is shifted up (mean 1.009-1.013), the Stage 1b shift.
  5. **No method beats pmm clearly in any cell.** The largest gains are rspmm
     +3.8 (1.7) at n250 underfit and polr +2.0 (1.6) at n500 underfit, and
     both methods lose 4.6-8.6 points elsewhere.
  6. Cascade (any other item flagged): within 4 points across methods in
     every cell, no consistent ordering.
  7. Imputation costs 17-23 points of corrected power against complete data
     whichever method is used. The method choice moves power by up to about 9.
  8. Cost per mice run on the host: rf 1.25-1.97 s, pmm and rspmm about 0.2 s.
  **Reading:** pmm is the best general choice of the four: no dilution,
  never clearly beaten, cheapest with rspmm. The Option C calibration goes
  ahead with pmm. The dev qmd / book chapter should show the I5
  distributions under misfit and under the null per method (saved as
  `i5_misfit`, `i5_null` in `stage3c_summary.rds`), which shows the trade-off
  better than the table.
- 2026-12-02: **Dev qmd drafted**, `dev/infit_mi.qmd` (+ `dev/infit-mi-refs.bib`,
  Johansson 2025 and Yanarateş 2026 only). Covers Stages 1, 1b, 2 and 3a-3c.
  Every number is computed inline from the saved summaries. Figure 1: I5
  pooled infit under the null and under misfit per method (median, 50% and
  95% bars), checked in colour and greyscale (Okabe-Ito blue/vermillion plus
  open/filled points and solid/dashed bars). Stage 3c table in the appendix.
  The dev history (3a/3b decision rules) is kept as an HTML comment. Open:
  an Option C section, an optional Stage 2 figure, and the remaining MI
  method references (Schomaker & Heumann, Eekhout, Vovk & Wang) if they are
  to be cited, which need the PDFs.
- 2026-12-02: **Stage 4 (Option C calibration) script written**,
  `dev/infit_mi/stage4_optionC.R`. pmm only, B = 400 (user), MCAR first, MAR
  via `MI4_MECH=MAR` as a second run (user agreed to stage it). MCAR cells
  reuse the Stage 1 pmm seeds, so observed data, mask and imputation equal
  Stages 1 and 2. `pipeline_null()` needs only the mids object (random
  completed dataset -> `.wle_theta_pool()` -> resampled WLE -> category check
  -> `mids$where` -> mice with the mids settings -> pooled infit/outfit), as
  a package version would. Reference: complete-data test on the same data at
  B = 400. Null matrices saved in the cell files so FWER at B = 100 and 200
  can be recomputed from subsets. `stage4_reps*.rds` added to `.gitignore`.
  **Smoke test** (container, 4 workers, 4 reps, B = 20): all cells ran, no
  failures, all 20 pipeline replicates usable, T0 and Tbar equal Stage 1 to
  2e-8. **Cost is the problem.** Seconds per pipeline replicate in the
  container: phq9 n250 0.7, phq9 n500 1.1, dich20 n250 3.0, dich20 n500 6.5.
  mice is about 90% of it (dich20 n500: mice maxit 10 4.7 s, maxit 5 2.3 s,
  5 CML + infit fits 0.5 s). At B = 400 and 500 reps the MCAR run is about
  630 CPU hours in the container, very roughly 300-400 on the host (30-40 h
  on 10 workers). dich20 n500 alone is 58%. Design to be cut before the host
  run (options put to the user).
- 2026-12-02: **Stage 4 design cut (user: "row 4")**: maxit 5 (mice default)
  instead of 10, 300 outer replicates instead of 500, dich20 n = 500 dropped
  (phq9 n = 250, 500 and dich20 n = 250 remain). B = 400 kept. Env switches:
  `MI4_ALL_CELLS=1` restores dich20 n = 500, `MI4_REPS` overrides 300. With
  maxit 5 the pooled infit no longer equals Stage 1's (maxit 10). The
  complete data and T0 still do, so the reference test and Stage 2's
  options A and B were run on the same complete datasets. Monte Carlo SE of
  FWER about 1.3 points at 5%. **Smoke re-run** (old smoke cells removed):
  3 cells ran, no failures, T0 equals Stage 1 to 1e-8, one phq9 n = 250 null
  lost 1 of 20 pipeline replicates (attrition is counted in `b_c`). Seconds
  per pipeline replicate in the container: phq9 n250 0.7, phq9 n500 0.6,
  dich20 n250 2.2 (noisy with 4 parallel workers). Estimate for the MCAR
  run: about 120 CPU hours in the container, very roughly 6-8 h on 10 host
  workers.
- 2026-12-03: **Stage 4 MCAR results** (host, 10 workers, about 7 h, 3 cells
  x 300 replicates, B = 400 for both C and the reference, no failed
  replicates, all 5 imputations kept, T0 equals Stage 1 exactly). Monte
  Carlo SE 0.7-1.4 points. Summary in `stage4_summary_MCAR.rds`.
  1. **Infit FWER (%), C vs reference at B = 400:** phq9 n250 6.0 vs 5.0,
     phq9 n500 2.7 vs 4.7, dich20 n250 2.0 vs 2.0. At B = 100: 4.7/4.0/1.7
     (ref 5.0/4.0/3.0). At B = 200: 5.3/3.3/1.3 (ref 6.0/4.0/2.0). Every C
     value is within about 1.5 MCSE of the reference in the same cell. For
     comparison, Stage 2 in the same cells (B = 100, 500 reps): A 11.8-16.6,
     B median 12.0-14.8, B twice-median 5.6-7.4, reference 1.0-5.4.
  2. **Outfit FWER (%), C vs ref at B = 400:** 4.3 vs 3.3, 2.7 vs 3.0,
     3.7 vs 2.0. Also calibrated.
  3. **Uncorrected per-item rate at .05 (%):** C infit 3.7-5.1, ref 3.4-4.6.
     Per-item rejection under WY is 1.3-7.0% for C and 1.7-6.3% for ref, no
     item stands out (300 reps, MCSE about 1.3).
  4. **C and the reference disagree on which datasets they flag.** Raw infit
     p of C and ref correlate about .50. Datasets with any WY rejection:
     phq9 n250 C 18, ref 15, both 5. This is the imputation noise from
     Stage 1 (sd(Tbar - T0) 0.04-0.06), not miscalibration. Both tests are
     valid, but an analysis with missing data will not reproduce the
     complete-data verdict item by item.
  5. **Attrition** only in phq9 n250 (empty categories in simulated data).
     C: 58 of 300 replicates lost at least one pipeline replicate, mean b_c
     398.3, minimum 253 (rep 199). Ref: 14 replicates below 400. FWER among
     lossy replicates 3.4% vs 6.6% among full ones (58 reps, no sign of
     inflation from attrition).
  6. **Cost per test (one core, host):** median C 98 s (phq9 n250), 128 s
     (phq9 n500), 256 s (dich20 n250), reference 7-17 s. C is 8-38 times the
     reference, mostly mice.
  **Implication:** Option C with pmm is calibrated under MCAR, for infit and
  outfit, and B = 100-200 is as well calibrated as 400 (resolution of p
  aside). Stage 2's options A and B are clearly worse. Next: the MAR run
  (`MI4_MECH=MAR`), which tests the fixed-mask assumption.
- 2026-12-04: **Stage 4 MAR results** (host, about 7 h, 3 cells x 300
  replicates, B = 400, new seeds (cells 9-11), no failed replicates, all 5
  imputations kept). Mechanism as Stage 1: every item except item 1 is
  missing with probability plogis(a + z1), z1 the standardised always-observed
  item 1 (logit slope 1 per SD), a set so the rate is 25%.
  1. **Infit FWER (%), C vs ref at B = 400:** phq9 n250 5.0 vs 6.3, phq9 n500
     4.3 vs 2.7, dich20 n250 2.7 vs 2.3. B = 200: 5.0/4.7/2.3, B = 100:
     7.3/3.0/2.7 (ref 6.0/3.0/2.3). Within about 1.5 MCSE of the reference.
  2. **Outfit FWER (%) at B = 400:** C 4.3/3.0/2.3, ref 5.3/4.0/3.0.
  3. **Uncorrected per-item rate at .05 (%):** C infit 4.0-5.8, ref 3.4-5.3.
     Per-item WY rejection 2.0-7.3% (C), 1.3-6.7% (ref).
  4. **No shift:** mean Tbar 0.998-1.000 against mean T0 1.000. sd(Tbar - T0)
     0.04-0.06 and raw-p correlation C vs ref about .49, as under MCAR.
  5. **Attrition** again only phq9 n250: 62 of 300 replicates lost at least
     one pipeline replicate, minimum b_c 346, mean 399.
  6. **Cost** unchanged from MCAR (median 98/128/257 s per test).
  **Implication:** resampling WLE locations and reusing the observed mask
  did not break calibration under this MAR mechanism. Limits: one MAR
  mechanism of moderate strength, driven by a fully observed item that is in
  the imputation model. Stronger MAR, MAR on partly observed items, and MNAR
  are untested. Stage 4 is complete for the planned design. Next per plan:
  write the Option C section of the dev qmd, then package implementation
  (Step 0 bug first).
- 2026-12-04: **Default B decided: 400** (Decisions, item 6). Dev qmd
  `dev/infit_mi.qmd` got the Option C section: Stage 4 design bullet,
  Figure 2 (familywise error of Option C and the reference by cell,
  statistic and mechanism, Okabe-Ito blue and bluish green with open circle
  and filled triangle, solid and dashed bars, checked in greyscale), five
  findings, the iteration count and run time, and two appendix tables
  (familywise error at B = 100/200/400, run time). The table chunks were
  renamed `tbl-*` so their captions render (the Stage 3 table caption had
  never rendered). New `stage4_slim.R` derives agreement, shift and
  attrition from the ignored per-replicate files into the tracked
  `stage4_slim.rds`. Help-page run-time text drafted in the implementation
  section, not added to the current roxygen, which still documents the old
  stacked null.
- 2026-12-04: **Step 0 done.** Deleted the renumbering line and its
  contradictory comment in `RMitemInfitCutoffMI()`; `$results$iteration`
  now keeps the per-imputation numbers from `RMitemInfitCutoff()`. `@return`
  says `imputation` + `iteration` identify one simulated dataset (Rd
  regenerated). New test in `test-infit_mi.R`: every (imputation,
  iteration) key has one row per item, the key count equals
  `actual_iterations`, and per-imputation counts match
  `actual_iterations_per_imputation`. It fails on the old code (3
  failures) and passes on the new; `test-infit_mi.R` passes in full with
  NOT_CRAN=true. One-line NEWS bug-fix bullet. Item cutoffs unchanged
  (they use the marginals).
- 2026-12-04: **Option C implemented** (user go-ahead, decisions 7 and 8).
  `RMitemInfitCutoffMI()` rewritten: `.run_mi_pipeline_replicate()` is
  Stage 4's `pipeline_null()` per iteration (random completed dataset ->
  `.wle_theta_pool()` -> resampled WLE -> category validation as
  `RMitemInfitCutoff()` -> `mids$where` -> `mice()` with `m`, `method`,
  `predictorMatrix`, `visitSequence`, `blocks`, `post`, `maxit =
  iteration` -> pooled infit/outfit over >= 2 fitted imputations), with
  sequential and mirai runners as in `RMitemInfitCutoff()`. One change from
  Stage 4: the category check uses the chosen generating model's category
  counts, not the first one's (identical when all completed datasets have
  the same categories). **Checked against Stage 4:** same mids, same seed,
  6 iterations, `pipeline_null()` and the package give identical pooled
  infit and outfit (max |diff| 0), and parallel equals sequential. New
  object: `$results` (iteration, Item, InfitMSQ, OutfitMSQ, pooled,
  unrounded), `failures` (validation, mice, fit), `n_imputations`,
  `maxit`, `imputation_method`, `null = "pipeline"`. Dropped:
  `imputation` column, `iterations_per_imputation`,
  `actual_iterations_per_imputation`. Guard on `iteration == 0`.
  `RMitemInfitMI()`: arguments `mids_object, cutoff, p_value, correction,
  alpha, output, sort, statistic` (positional `output` breaks), columns as
  `RMitemInfit()` plus the SE column (`Infit_SE`/`Outfit_SE`), errors on a
  complete-data cutoff, legacy stacked objects (no `null` field) flag on
  the interval with a once-per-session message. Also, separately (user):
  `RMitemInfitCutoff()` no longer rounds simulated values to 3 decimals.
  NEWS, vignette note (text only, no re-knit needed), tests rewritten in
  `test-infit_mi.R` (structure, items together, unrounded, seed,
  parallel = sequential, guard, p-value columns and flags, outfit, CD
  refusal, legacy fallback, p_value = TRUE needs full object, captions).
  Not done: null-uniformity smoke test (the calibration is Stage 4, too
  slow for testthat), re-timing the run-time section on the host, the
  rasch_book chapter link in both help pages, jamovi (ask first).
- 2026-12-04: **Dev qmd updated** (user): Purpose now describes the pre-1.5.0
  stacked null as past behaviour, new section "Implementation in the
  package" (reproduction check, design choices, no auxiliary variables and
  the jamovi `as.mids()` round trip), header comment lists the three MI
  references with DOIs (PDFs requested from the user). New
  `impl_check.R` -> `impl_check.rds` (tracked): Stage 4's
  `pipeline_null()` vs the package, phq9 and dich20 at n = 250, 8
  replicates, max |diff| 0 for infit and outfit, parallel = sequential.
  Rendered to Typst PDF. The TODO on a Stage 2 figure stays open.
- 2026-12-04: **Stage 2 figure added to the dev qmd** (user), closing its
  TODO. Familywise error by cell (8 rows: item set x n x method), option
  (reference, A, B median, B twice the median) and statistic (facets),
  95% Monte Carlo bars, Okabe-Ito four-colour set (reference blue as in the
  Option C figure, low-contrast #56B4E9 on B median) plus line type and
  shape, checked in colour and greyscale. New text below it reports the
  two results only the log had: outfit on dich20 is not inflated under A
  (familywise 0.8-2.2% vs reference 1.6-2.2%, though A's per-item rate is
  5.0-5.5% vs 3.0-3.2%), and the dich20 infit reference is at 1.0-3.2%.
  Both computed inline from stage2_summary.rds. Not investigated.
- 2026-12-04: **Host timing of the implemented function** (user):
  `RMitemInfitCutoffMI()` defaults (400 iterations, sequential) on phq9
  (n = 600, 9 items, 25% MCAR, mice pmm defaults m = 5, maxit = 5): 137 s
  elapsed, about 2.3 min. In line with the help page (study script: 1.5 min
  at n = 250, 2 min at n = 500), so the run-time section stands.
- 2026-12-04: **MI references read and cited in the dev qmd** (PDFs in
  articles/imputation/, Vovk & Wang as arXiv v5). Schomaker & Heumann (2018):
  Option C has the structure of their "Boot MI" (resample, impute m times,
  average within resample), valid for intervals; their "Boot MI (PS)"
  (pooling B x m single-imputation estimates) is too wide. Their "MI Boot
  (PS)" resembles Option A and was valid for intervals. The qmd gives a
  likely reason A fails for infit (the null hardly depends on the
  generating parameters, so stacking does not widen it), marked as not
  tested. Eekhout et al. (2017): Option B median is their median P rule.
  Its error control rests on the per-imputation tests (bound from an MVN
  assumption on probit-scale p-values, van de Wiel et al. 2009, not read).
  Vovk & Wang (2020), after Rüger: K/ceil(K/2) times the median, so at most
  twice the median, is a valid p-value under any dependence if each p is
  valid. Stage 2's single-dataset per-item rates (11.5-14.9% vs 3.3-5.1%)
  show they are not, which explains B's failure. Narrative citations
  rewritten as "Name [@key]" (the numeric style printed full author lists).
- 2026-12-04, code review (dev/code-review/infit-mi-option-c.md). IM1: the
  re-imputation now repeats all stored mice settings (formulas, blots,
  ignore, extra call arguments such as donors). IM2: Stage 4 passed the
  replicate seed to mice(), which reset the stream and reused the uniforms
  that drew the data. The package now draws a separate mice seed, so its
  values differ from Stage 4. impl_check.R compares with Stage 4 both as run
  (max infit diff 0.10) and with the one-line change (diff 0). IM4: cutoff
  stores n_missing, RMitemInfitMI() warns on a mismatched imputation. IM5:
  captions name the failure reasons. IM3 by design (jmv). IM6 doc only.
  Stage 4b (stage4b_recal.R): phq9 n = 250 MCAR, 300 reps, B = 400, through
  RMitemInfitCutoffMI() + RMitemInfitMI() themselves, paired with Stage 4.
  Smoke passed in the container. Host run pending (about 1 h, 10 workers).
  The qmd implementation section says what the check is for, the result
  goes in once stage4b_summary.rds exists.
- 2026-12-04, Stage 4b done on host (300 reps, 0 failed, 98.8 s median per
  rep). FWER infit: package 4.7%, Stage 4 as run 6.0%, complete-data ref
  5.0%. Outfit: 4.3%, 4.3%, 3.3%. Observed pooled stats identical to Stage 4
  (max diff 0), per-item p cor 0.997. Calibration holds for the package.
  Result added to qmd sec-impl, PDF re-rendered.
- 2026-12-04, book chapter DRAFT: rasch_book/chapters/infit-mi.qmd (in the
  "Item fit" part after sx2-infit), scripts in scripts/infit-mi/, summaries
  in results/infit-mi/, five refs added to references.bib. Audit before
  promotion fixed three dev-qmd text problems: Westfall-Young cited to
  Johansson 2025 (now johansson2026fwer, added to infit-mi-refs.bib), unsourced
  seed-agreement claim (now cited to johansson2026fwer), "three phq9 items"
  for the largest polr shifts (now computed inline). User chose to keep the
  Stage 4 calibration plus the one-cell Stage 4b package check (no full
  rerun with the package seeding). Chapter renders, example computed at
  render (easyRasch2 1.4.0.9012, n_cores = 4).
- 2026-12-04, help pages of RMitemInfitCutoffMI() and RMitemInfitMI() link to the book chapter (infit-mi.html, live once the book is published). Rd regenerated, checkRd clean.
