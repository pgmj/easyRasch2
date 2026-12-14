# Where does the local dependence live? Plan for an LD shape diagnostic

Started 2026-11-30. Status: **design brief only. No code in `R/`, no
simulations run for this plan yet.** Record design choices and changes here as
work proceeds, with dates.

## Purpose

`RMlocdepQ3()` and `RMlocdepGamma()` give one number per item pair. They say
*whether* a pair is locally dependent and how strongly, but not *where* the
dependence is. This feature is a follow-up for pairs already flagged by Q3 or
partial gamma. It answers two separate questions:

1. **Across the person range.** Is the association stronger for low scorers
   than for high scorers, or the reverse?
2. **Within the category table.** Which response categories carry the
   association? For example, is it concentrated in the 0 versus 1 step on both
   items, or along the diagonal (same category on both)?

Motivating case (MJ, 2026-11-30): LD that is strong at low responses or low
theta and weak or absent higher up. In easyRaschBayes this shows up when the
hurdle and PCM submodels of the HPCM give different Q3 patterns for the same
pair. This diagnostic asks the same question for a single-theta Rasch analysis,
without fitting the HPCM.

Practical use: decide whether a remedy that assumes a constant association
(polytomous super-item, testlet, one-parameter loglinear interaction) fits the
pair, and point at a substantive explanation (floor effect, shared response
process among low scorers, same-category anchoring).

## The two axes are separate, and this is measured

Low-theta respondents give mostly low responses, so the two questions look
alike in raw data. Conditioning on the rest score separates them, and earlier
work showed they vary independently:

| | Axis 2, person range | Axis 1, category table |
|---|---|---|
| What varies | the association across rest-score levels | the adjacent-category odds ratio across the 3x3 grid (4 categories) |
| Statistic | weighted slope of per-stratum gamma on stratum level | grid of 9 pooled local log odds ratios, plus a contrast |
| Clayton copula (lower-tail dependence) | flat profile | lower corner raised, weak |
| phq9 q1+q2 | constant (slope p = .57, 22 of 22 strata positive) | strong diagonal ridge (contrast 2.26, p < 1/400) |
| GLLRM IJ term in DIGRAM/gRm | assumes constant | saturated (9 df), assumes nothing |

The HPCM hurdle/PCM split is on **axis 1**: hurdle Q3 corresponds roughly to
the corner cell of the grid (0 vs 1 on both items), PCM Q3 to the other cells.
Not equivalent, since the HPCM has two person traits and conditions
differently.

Svend Kreiner's educational-test tables (2026-11-24, in
`paper_writing/rasch_q3fwer/Kreiner/Some responses SK.docx`) are real
examples: C4 & C5 and C4 & C6 have corner odds ratios of 7.4 and 6.2 and values
near 1 elsewhere. C2 & C3 is a ridge with a trough.

## Terminology

Do **not** call either finding "non-uniform LD". In DIGRAM/gRm a "uniform LD
term" means constant across the score range and saturated in the category
table, so the phrase already has a meaning that collides with axis 1. Svend
also wants better terms than "uniform" (rasch_q3fwer DECISIONS D10.2). Working
names until that is settled: **variation across the score range** (axis 2) and
**shape within the table** (axis 1).

## What already exists

Prototypes, all outside `R/`:

- Axis 2 profile: `R_packages/easyRasch2/dev/ld_profile_prototype.R`,
  `RMlocdepGammaProfile()`, 601 lines, built 2026-09-22. Simultaneous band by
  quantile widening, uniform-LD reference, theta on the x-axis.
- Axis 1 grid: `paper_writing/rasch_q3fwer/R/prototype_copula_views.R`,
  `phq9_grid_example.R`, `phq9_grid_allpairs.R`.
- Generators: `paper_writing/rasch_q3fwer/R/byscore_generator.R` (LD strength
  varies with theta, `d(theta) = d0 * exp(b * theta / sd_theta)`, b = 0 is
  response dependence) and `attraction_generator.R` (Andrich, Humphry & Marais
  2012 same-category attraction). Validation in `byscore_validation.R` and
  `attraction_validation.R`.
- Package internals: `.partgam_one(strata = TRUE)` in `R/ld_partgam.R` returns
  `gamma_k`, `weight_k`, `n_k`. `.partgam_strata_summary()` gives `w_opposing`.
- Elsewhere: `iarm::partgam()` returns per-stratum gammas with SEs.
  `gRm::global_homogeneity()` tests axis 2 against a fitted GLLRM (GitHub only,
  not on CRAN). Nothing implements axis 1.

Measured power, one pre-specified pair, alpha .05, no multiplicity correction
(details in memory notes `easyrasch2-uniform-vs-nonuniform-ld` and
`easyrasch2-ld-profile-plot`):

| | n = 200 | 400 | 600 | 1000 |
|---|---|---|---|---|
| Axis 2 slope, b = 0.3 / 0.6 / 1.0 | .12 / .28 / .49 | .23 / .55 / .85 | .27 / .65 / .94 | .41 / .87 / 1.00 |
| Axis 1 diagonal contrast vs attraction | .56 | .88 | .95 | .99 |
| Axis 1 diagonal contrast vs Clayton | .08 | .20 | .23 | .32 |

⚠️ Before any of these numbers go into documentation, re-run them. They come
from prototype scripts that were never reviewed. The byscore power-by-n script
was not found on 2026-11-30, it may have been run inline.

## Design

### Two views, one per axis

1. **Profile across the score range** (axis 2). Port the existing prototype.
   Per-stratum partial gamma, aggregated into quantile bins after computing at
   full rest-score resolution, against a simultaneous band simulated under
   constant LD at the observed strength.
2. **Local odds ratio grid** (axis 1). For items with m+1 categories, the
   m x m grid of adjacent-category log odds ratios, computed per rest-score
   stratum and pooled Mantel-Haenszel style. Shown as a table or a tile plot,
   never interpolated (the copula of discrete margins is defined only on the
   grid, Genest & Nešlehová 2007).

### Summary contrasts for axis 1

The grid has 9 cells for 4 categories, too many to read with confidence at
typical n. Report one or two pre-defined contrasts:

- **Diagonal contrast**: mean diagonal cell minus mean off-diagonal cell.
  Already validated against attraction.
- **Corner contrast** (new, for the motivating case): the (0-1, 0-1) cell
  minus the mean of the other cells. Matches Svend's C4 pairs and the hurdle
  part of the HPCM. A mirror upper corner contrast is the obvious companion.
  Unvalidated, see step 2.

### Reference distribution

- Simulate under **constant-odds-ratio LD at the observed strength**
  (response dependence calibrated to the pair's pooled gamma), **not under
  independence.** An independence reference only asks whether the pair has
  dependence, which Q3 and gamma already answered. On phq9 it flagged 21 of 36
  pairs.
- The calibrated strength comes from the pair that was flagged, so it is
  biased upward. Measured: the band stays valid and becomes conservative on
  selected pairs (false positive rate .000 among the top quarter by gamma).
  Consider a shrunken strength estimate.
- Real data can show a shape that is scale-wide rather than pair-specific (the
  phq9 ridge appears in q3+q4, q4+q5 and q2+q3 too). Also report how the pair
  compares with the other pairs of the same scale.

### Implementation rules learned the hard way

1. **Condition on R − X_j**, the total minus the item that the pair is crossed
   with. Excluding both items leaves theta varying inside a stratum and gives
   a positive association under the null (mean local log OR +0.46 vs +0.03).
2. **Adjacent-cell odds ratios**, not cumulative ones. Cumulative odds ratios
   vary across the grid even under constant association.
3. **Bin the results, not the data.** Compute every quantity per rest-score
   level and pool afterwards. A statistic computed on collapsed strata picks
   up part-whole association.
4. **Empty cells return NA**, no continuity correction (gRm does the same).
   An empty cell can itself be evidence, as for phq9 q1 = 3 with q2 = 0.
5. Simultaneous bands, not pointwise. Pointwise 95% over five bins covered the
   whole profile only 79% of the time.

### Output

- Estimates with intervals, **not p-values as the headline**. Users will treat
  a non-significant result as license for a testlet or super-item, and
  power at n < 500 does not support that. Say so in the help page.
- For a super-item, the better check is to build it and test its fit
  (`RMitemCatFit()`, item fit, Q3 after combining). Point to that.
- House conventions: results complete in columns, nothing only in `attr()`.
  List outputs end with `kable`. `theme_bw()`. Colour plus line type plus
  shape per series, greyscale check. Caption sample size as
  `n = X of Y respondents (policy)`.

## Open questions

1. One function with two views, or two functions? Name: `RMlocdepGammaPlot` is
   taken. Candidates to discuss: `RMlocdepProfile()`, `RMlocdepShape()`.
2. Which conditioning direction to show (two per pair), or both.
3. Dichotomous items: the grid is 1 x 1, so axis 1 does not exist. Axis 2
   only, and the top bin is often uninformative.
4. Whether the axis 2 view should overlay gRm's model-expected gamma profile.
5. Interval for the corner and diagonal contrasts: bootstrap percentile from
   the same constant-LD simulations, or a separate nonparametric bootstrap.
6. Terminology, shared with the rasch_q3fwer mechanism paper.

## Steps

Each simulation step needs MJ's yes first. Full runs as host scripts, at most
10 cores, output covered by `.gitignore` before it runs.

1. Review the two prototypes (`ld_profile_prototype.R`,
   `prototype_copula_views.R`) and fix whatever does not hold.
2. **Corner-LD generator**: response dependence acting only on the first
   threshold of item j, depending on whether item i is 0. Small change to the
   response-dependence code. Check that it produces a raised corner and a flat
   remainder.
3. Null calibration and power of the corner and diagonal contrasts against
   constant LD at matched strength, n = 200 to 1000. Re-run the axis 2 power.
4. Compare with the HPCM: fit HPCM to data from the corner generator and
   check whether hurdle-part Q3 and the corner contrast agree on the same
   pairs.
5. Decide the API, then write the function, tests and help page.
6. Dev qmd (Typst PDF) with the full development history, then a rasch_book
   chapter once audited and fixed.
7. Doc review: `_pkgdown.yml`, `NEWS.md`, `README.md`.

## Log

- 2026-11-30: brief written from the rasch_q3fwer pre-study discussion and
  Svend Kreiner's reply of 2026-11-24.

## Thin wrapper for 1.5.0: `RMlocdepGammaSlope()` (decided 2026-12-14)

MJ asked for a minimal, **experimental** function for the 1.5.0 submission,
not the full two-axis diagnostic. Only axis 2 (variation across the score
range). Everything else in this plan stays deferred.

Decisions (MJ, 2026-12-14):

- **Name** `RMlocdepGammaSlope()`, in the `RMlocdepGamma*` family. Leaves
  `RMlocdepProfile` free for a later plot.
- **Statistic**: weighted least-squares slope of per-stratum partial gamma on
  rest score, weights C_k + D_k, strata at full rest-score resolution (no
  binning), from `.partgam_one(strata = TRUE)`. **Units: per SD of the
  observed rest score**, so values compare across scale lengths. The observed
  SD is used as a fixed constant for the simulated slopes too.
- **Reference**: constant LD, calibrated to the pair's observed pooled gamma
  (ported from `dev/ld_profile_prototype.R`: shift-form response dependence,
  9-point grid, isotonic inversion). Not independence.
- **Output**: observed slope, expected slope under constant LD (simulated
  median, not zero, the profile arches), difference, and an interval
  `[s_obs - q_hi, s_obs - q_lo]` from the simulated quantiles. Assumes the
  spread does not change much under non-uniformity; unvalidated. No p-value.
- **Experimental** label in title and description. Sequential only (each
  simulated dataset needs no refit, so it is fast), no `parallel` arguments.
- **Minimal calibration**: null false positive rate and interval coverage
  with the byscore generator, small smoke run in the container, full run as
  a host script with `--cores`.

### Built 2026-12-14

- `R/ld_gamma_slope.R`: `RMlocdepGammaSlope()` plus internals `.lgs_*`
  (ported from the prototype, sequential). Exported; `_pkgdown.yml`,
  `NEWS.md`, `README.md` updated. Tests in
  `tests/testthat/test-ld_gamma_slope.R` (17 pass), including a check that
  the slope equals a weighted `lm()` slope times the rest-score SD.
- phq9, 400 iterations, seed 1 (difference, 95% interval):
  q1+q2 -0.027 [-0.144, 0.112]; q3+q4 0.157 [-0.017, 0.365];
  q3+q5 0.210 [0.000, 0.386]; q2+q9 -0.187 [-0.367, 0.027]. Same pattern as
  the September prototype (q3/q4/q5 stronger among high scorers, q2+q9 the
  reverse), none clearly excluding zero.
- Calibration script `dev/ld_shape/slope_calibration_sim.R` (`--cores`,
  `--reps`, `--iterations`, `--n`, `--b`, `--tag`). Byscore generator, d0 = 1,
  b = 0 / 0.5 / 1, n = 300 / 600 / 1000. Smoke run in the container (24 reps,
  200 iterations, n = 300/600, b = 0/1): mean difference 0.005 / -0.006 under
  b = 0, excluded zero 0/24 and 1/24; b = 1 excluded zero 12/24 and 18/24.
  Smoke only, not a result. **Full run pending on host** (500 reps per cell,
  about 30 min at 10 cores).
- **Full calibration run, host, 2026-12-14** (500 reps per cell, 400
  iterations, 10 cores, 19 min, 0 failures;
  `dev/ld_shape/results/slope_calibration.rds`). Proportion of 95% intervals
  excluding zero (MCSE about 1 percentage point):

  | n | b = 0 | b = 0.5 | b = 1 | mean width |
  |---|---|---|---|---|
  | 300 | 5.0% | 17.6% | 48.0% | 0.48 |
  | 600 | 4.4% | 37.4% | 86.8% | 0.32 |
  | 1000 | 5.0% | 64.6% | 98.6% | 0.24 |

  Under b = 0 the tails are 2.2-3.0% below and 1.8-2.2% above, mean
  difference -0.006 to -0.011. Pooled gamma about .47-.49 in all cells.
  Not tested: other constant-LD mechanisms than the reference's own shift
  form; selection on a flagged pair; interval coverage of the true difference
  under b > 0. Numbers added to the help page's Calibration paragraph.
- **Plot added 2026-12-14** (MJ: yes, band on by default). `output =
  c("kable", "dataframe", "ggplot", "list")`; list = `table`, `profile`,
  `ggplot`, `kable`. New args `class_intervals = 4` (quantile groups, as
  RMitemICCPlot) and `error_band = TRUE`. RMitemICCPlot style: sienna diamonds
  = observed gamma per rest-score group, pooled from single levels with the
  slope weights; black line = simulated median; grey ribbon = simultaneous
  band (prototype's `.lp_envelope`); top-left annotation = difference and
  interval. Same simulations as the slope, no extra run time; the table is
  unchanged for a given seed (tested). On phq9 the top rest-score group's band
  is very wide (ceiling, few comparable pairs), so the plot is most readable
  in the lower three groups. 28 tests pass.
- **`cal_iterations` check 2026-12-14** (`dev/ld_shape/cal_iterations_check.R`,
  results `results/cal_iterations_check.rds`; 4 phq9 pairs x 6 seeds x
  cal_iterations 40 vs 400, container, 4 cores). The default 40 came from
  the prototype unexamined. Findings:
  - Calibration miss (mean gamma achieved at the calibrated strength, 300
    fresh datasets, minus observed gamma): mean -0.000 to +0.015, SD about
    .011 at 40; mean -0.004 to +0.009, SD .003-.006 at 400. q3-q4 misses by
    about +.01 at both, so that part is interpolation, not grid noise.
  - Calibrated strength SD across seeds .014-.036 at 40, .005-.009 at 400.
  - What users see does not change: expected slope differs between 40 and
    400 by <= .004 on average, and its seed-to-seed SD is the same at both
    (.003-.009), so it is driven by the reference's own `iterations`.
    Interval-limit SD across seeds .009-.019 at both, against widths
    .28-.40 (about 3-5% of the width), no consistent gain from 400.
  - **Recommendation (awaiting MJ): keep 40.** The leftover run-to-run variation comes from
    `iterations`, which is the argument to raise for more stable limits.
  - **MJ decided 2026-12-14: defaults raised to `iterations = 500`,
    `cal_iterations = 50`.** The help page's calibration paragraph states
    that the host run used 400 / 40.
  - **Pending (MJ, host, later):** rerun the calibration at the new defaults,
    `Rscript dev/ld_shape/slope_calibration_sim.R --cores=10 --iterations=500 --tag=slope_calibration_500`.
    Then update the help page's Calibration paragraph to the new numbers and
    settings.
- **Why the constant-LD line is not flat, check 2026-12-14**
  (`dev/ld_shape/expected_profile_check.R`, `results/expected_profile_check.rds`;
  phq9 q1+q2 at calibrated d = 1.35, local OR 2.46, Yule's Q .42, 300
  datasets per stratum, as observed and with theta shifted -1.5).
  - Confirmed: mean stratum gamma tracks the number of categories of item i
    in use (weighted cor .71; .84 floor-shifted). About .60 where 3.8-3.9
    categories are used, .40-.47 at 2.3-2.6 categories, near Q.
  - NEW: in the sparsest strata (fewer than ~10 comparable pairs) the sample
    gamma is mostly exactly +/-1 (p up to .97), and its mean can even turn
    negative (rest 1: mean -.18, median -1) though the population association
    is positive: with one respondent in the rare category of item i, the sign
    is decided by where that one person's item-j answer falls.
  - Sparse END groups therefore have a median near +/-1 (floor-shifted top
    strata: median .71-1.00 while the mean falls to .06-.40). This explains
    MJ's real-data case of an observed 1.0 in the lowest class with the
    simulated line bending toward it: the same sparsity gives 1.0 in most
    simulated datasets. Not leakage of the observed profile.
  - Help-page wording "attenuated where comparable pairs run out" is wrong
    and needs replacing (fewer categories in use; sparse strata dominated by
    +/-1).
- **Changes 2026-12-14 (MJ: yes).** Help text: the "attenuated where
  comparable pairs run out" explanation replaced by fewer categories in use
  and sparse strata dominated by +/-1, plus a plot-section note that the
  line bends toward +/-1 in sparse end groups. `profile` gains `pairs`
  (comparable response pairs per group) and `percentile` (mid-rank, ties
  count half, pointwise). 33 tests pass. phq9 at the new defaults, seed 1:
  q3+q4 top group observed .86 with 116 pairs, percentile 100, above the
  simultaneous band (.82); q1+q2 top group .61, percentile 68.
- 2026-12-14 (MJ: yes): help text states the slope captures only a steady
  (monotone) change; U-shaped, arched or zigzag profiles leave it near the
  expected value, so look at the plot. An omnibus "profile outside the
  simultaneous band" flag was discussed and kept out of 1.5.0 (no null or
  power check yet).
