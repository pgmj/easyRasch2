# Changelog

## easyRasch2 (development version)

### New functions

- [`RMitemCatFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatFit.md)
  tests whether each item’s categories work as the partial credit model
  predicts given the total score, also with ordered thresholds, with
  p-values corrected across items.
  [`RMitemCatFitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatFitPlot.md)
  shows category functioning in four plots, and with `dif_var` by group,
  with bands from permutations of group labels within total scores.

- [`RMdifAnchor()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifAnchor.md):
  anchored Wald tests of DIF and DSF between two groups, with corrected
  p-values. The anchor is the forward method or the Gini anchor point
  (Strobl et al., 2021).

- [`RMdifImpact()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifImpact.md):
  the practical size of DIF in given items (bias in group differences
  and person scores, classification at a cut-off, projection to a target
  population), with delta-method intervals.

### Changes

- **The flag column is `Flagged` everywhere.**
  [`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md),
  [`RMlocdepGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md),
  [`RMdimMartinLofResiduals()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLofResiduals.md)
  and
  [`RMpersonFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonFit.md)
  called it `flagged`.
  [`RMdimCFA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFA.md)’s
  fit table gives it as logical (`NA` when not tested), and
  [`RMdimMartinLofResiduals()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLofResiduals.md)
  marks cells only when `flag_threshold` is set.

- **[`RMdifLR()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifLR.md)
  reports Andersen’s LR test only**, by CML with psychotools. The
  location table, Wald tests and plots are removed, and their arguments
  point to
  [`RMdifAnchor()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifAnchor.md).
  The LR test does not change.

- **[`RMdifTree()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifTree.md)
  defaults to `purification = "iterative"` and, for partial gamma,
  `p_adj = "fdr"`** (Henninger et al., 2025). Item classes change.
  `purification = "none", p_adj = "none"` gives the old results.

- **Bootstrap p-values studentize the observed and simulated values
  together**, which keeps the Westfall-Young family-wise error rate
  nominal
  ([`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md),
  [`RMitemRestscore()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemrestscore.md),
  [`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md),
  [`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md),
  [`RMlocdepGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md),
  [`RMdimCFA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFA.md)).
  Corrected p-values change slightly, mostly below 1000 iterations.

- **[`RMitemRestscore()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemrestscore.md)
  bootstrap p-values are equal-tailed**, giving fewer false underfit
  flags when other items overfit. `p_restscore`, `padj_restscore` and
  `Flagged` change. Without a `cutoff` it flags at `alpha`, not a fixed
  .05.

- The simulation cutoff functions and
  [`RMitemRestscoreBoot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscoreBoot.md)
  stop before simulating when a category is used only by respondents
  with a zero or perfect total score. **Before, they could return
  cutoffs from the few simulations that worked.**

- [`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md)
  refuses a cutoff from
  [`RMitemInfitCutoffMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoffMI.md),
  whose p-values would not be calibrated. Use it with
  [`RMitemInfitMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitMI.md).

- The simulation plots
  ([`RMitemInfitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitPlot.md),
  [`RMitemRestscorePlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscorePlot.md),
  [`RMdimCFAPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFAPlot.md),
  [`RMlocdepQ3Plot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3plot.md),
  [`RMlocdepGammaPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaPlot.md),
  [`RMdifGammaPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaPlot.md))
  draw the interval the table uses, where they drew fixed quantile
  intervals.
  [`RMitemInfitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitPlot.md)
  without `data` follows an explicit `statistic`. Tables do not change.

- [`RMdimCFACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFACutoff.md)
  uses only the scaled CFI and RMSEA, refuses `"DWLS"`, `"ULS"` and
  `"WLS"`, and needs at least 4 items. Results with `"WLSMV"` do not
  change in practice.

- [`RMreliabilityCurve()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliabilityCurve.md)
  reports the median SEM instead of the average.

- [`RMitemRestscoreBoot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscoreBoot.md)
  warns that its flags come from the miscalibrated asymptotic test.

- `output = "list"` ends with `kable`, the table from `output = "kable"`
  ([`RMdifAnchor()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifAnchor.md),
  [`RMdifImpact()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifImpact.md),
  [`RMdimResidualPCA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimResidualPCA.md),
  [`RMpersonChange()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonChange.md),
  [`RMpersonFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonFit.md),
  [`RMreliabilityCurve()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliabilityCurve.md)),
  and gives results that were only attributes
  ([`RMdimResidualPCA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimResidualPCA.md),
  [`RMreliabilityCurve()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliabilityCurve.md),
  [`RMpersonChange()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonChange.md),
  [`RMdifTree()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifTree.md)).
  The attributes are kept.

- Clearer input checks and messages. `iterations` is validated
  everywhere.
  [`RMdimResidualPCA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimResidualPCA.md),
  [`RMdimCFA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFA.md),
  [`RMdimMartinLof()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLof.md),
  [`RMitemICCPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemICCPlot.md),
  and
  [`RMreliability()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliability.md)
  and
  [`RMreliabilityCurve()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliabilityCurve.md)
  with `boot = TRUE`, report left-out simulations, dropped resamples or
  dropped rows.
  [`RMitemCatFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatFit.md)
  and
  [`RMpersonFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonFit.md)
  warn and run sequentially when `parallel = TRUE` has no core count.

- [`RMitemICCPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemICCPlot.md):
  the grouping argument is now `grouping` (`method` still works), and
  `class_intervals` must be a whole number.

- [`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md)
  no longer reports iarm’s asymptotic p-values and interval (`padj_bh`,
  `Significance`, `lower`, `upper`), which rejected too often without
  DIF for dichotomous items. Without a cutoff it gives the partial gamma
  and SE, and the caption recommends
  [`RMdifGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaCutoff.md).

- [`RMitemICCPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemICCPlot.md)
  with `dif_var` shows the partial gamma estimate only. The asymptotic
  interval and p-value are dropped, since the asymptotic test rejected
  too often without DIF. Test DIF with
  [`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md)
  and a
  [`RMdifGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaCutoff.md)
  result.

- [`RMitemICCPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemICCPlot.md)
  with `dif_var` gives each group its own point shape and an Okabe-Ito
  colour, as in
  [`RMitemCatFitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatFitPlot.md),
  so groups stay apart in greyscale.

- Plots and dependencies:
  [`RMitemCatProb()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatProb.md)
  gains `vary_linetype` and no longer needs `eRm`, flags in
  [`RMdimCFAPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFAPlot.md)
  and
  [`RMplotTile()`](https://pgmj.github.io/easyRasch2/dev/reference/RMplotTile.md)
  no longer rely on colour alone, and the
  [`RMtargeting()`](https://pgmj.github.io/easyRasch2/dev/reference/RMtargeting.md)
  caption says “threshold disorder”.

- Help pages reviewed throughout. References are cited or removed,
  artificial DIF is explained, pages link to the simulation studies in
  the book *Rasch Measurement Explorations*, and the internal `run_*`
  helpers no longer have help pages.

### Bug fixes

- Bootstrap p-values with missing simulated values were too small
  ([`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md),
  [`RMlocdepGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md),
  [`RMdimCFA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFA.md)).
  Results change only when simulated values are missing.

- Clear errors for a single item, duplicated item names, non-numeric or
  infinite values, and a single or empty lowest or interior category,
  which used to pair thresholds with the wrong items
  ([`RMdifTree()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifTree.md)
  is not covered).

- [`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md),
  [`RMitemInfitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitPlot.md),
  [`RMitemRestscore()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemrestscore.md)
  and
  [`RMitemRestscoreBoot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscoreBoot.md)
  stop when a category, or an item’s highest category, occurs only in
  incomplete responses. Infit returned 0, or the item was analysed with
  fewer categories. **Data that ran before can now give an error.**

- Supplied `item_params` are matched to `data` by name
  ([`RMpersonParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonParameters.md),
  [`RMreliabilityCurve()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliabilityCurve.md),
  [`RMretestSD()`](https://pgmj.github.io/easyRasch2/dev/reference/RMretestSD.md),
  [`RMpersonChange()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonChange.md)).
  Items could get another item’s thresholds.

- [`RMitemInfitMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitMI.md)
  and
  [`RMitemInfitCutoffMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoffMI.md)
  stop on imputed factor levels that are labels, and
  [`RMitemInfitMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitMI.md)
  skips, with a warning, an imputation in which an item lacks a
  category.

- [`RMitemInfitCutoffMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoffMI.md)
  keeps the per-imputation `iteration` numbers in `$results`, so
  `imputation` and `iteration` identify one simulated dataset. Cutoffs
  and flags do not change.

- [`RMdifLR()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifLR.md)
  names item, category and group when a category is unused in a group or
  used only by extreme scores.

- [`RMdimCFA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFA.md)
  shows an index lavaan cannot compute as “not tested”, and stops, as
  does
  [`RMdimCFAPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFAPlot.md),
  on a cutoff built with an unscaled estimator or from 3 items.

- [`RMitemRestscoreBoot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscoreBoot.md)
  leaves an untestable item out of a resample instead of dropping it,
  and reports `n_tested`. Percentages can change for very sparse items.

- `RMitemParameters(estimator = "MML")` SEs and intervals refer to the
  centred thresholds. **MML SEs and CIs usually get 2-19% smaller.**

- Smaller fixes:
  [`RMreliabilityCurve()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliabilityCurve.md)
  stops on an invalid `items`, iteration messages are corrected, EAP
  gives `NA` with no answered items, WLE beyond `theta_range` goes to
  the correct boundary, and prior weights are normalised (results move
  by at most about 1e-4).

## easyRasch2 1.4.0

CRAN release: 2026-10-06

### New features

- New
  [`RMitemRestscoreCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscoreCutoff.md)
  simulates a parametric bootstrap null for the item-restscore test, and
  [`RMitemRestscorePlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscorePlot.md)
  plots it. Passed to
  [`RMitemRestscore()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemrestscore.md)
  through the new `cutoff` argument, it flags items on Westfall-Young
  corrected bootstrap p-values, as in
  [`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md).
  The asymptotic p-value from `iarm` is miscalibrated under a fitting
  Rasch model and rarely flags underfit. Output without `cutoff` is
  unchanged apart from a caption note. **`cutoff` is now the second
  argument of
  [`RMitemRestscore()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemrestscore.md),
  so a call passing `output` by position must name it.**

- Functions that take a simulation-based `cutoff` now warn when it was
  simulated for a different sample size than the data.
  [`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md)
  also compares group sizes. Results do not change.

### Breaking changes

- [`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md)
  flags on Westfall-Young corrected bootstrap p-values when `cutoff` is
  the full
  [`RMdifGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaCutoff.md)
  object. Pass `p_value = FALSE` to flag against the interval.
  [`RMdifGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaCutoff.md)
  now defaults to `iterations = 400` and `hdci_width = 0.95`, like the
  other cutoff functions. **Results move for calls that relied on the
  old defaults.**

### Bug fixes

- [`RMdifGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaCutoff.md)
  no longer assigns simulated respondents to groups at random, which
  made the null too narrow when the groups differed in trait level. The
  new `dgp` argument keeps each respondent’s group and total score, by
  redrawing responses given the score (`"conditional"`, the default) or
  by permuting group labels within score strata (`"permutation"`,
  faster). **Cutoffs and p-values move.**

- [`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md)
  with `dgp = "resample"` now keeps each resampled respondent’s pattern
  of missing responses. **Cutoffs move (wider) for data with missing
  responses**, and the function is slower there.

- The “Adj. p-value (BH)” column of
  [`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md)
  and
  [`RMlocdepGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md)
  was a Bonferroni adjustment inherited from `iarm`. It is now
  Benjamini-Hochberg across all tests. **Adjusted p-values move
  (smaller)**, and so does the p-value in the partial gamma annotation
  of
  [`RMitemICCPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemICCPlot.md).

### Performance

Results do not change.

- [`RMreliability()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliability.md)
  and
  [`RMreliabilityCurve()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliabilityCurve.md)
  estimate the latent distribution about 2.5 times faster.

- [`RMdimCFACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFACutoff.md),
  [`RMdimCFA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFA.md)
  and
  [`RMdimCFAPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFAPlot.md)
  run 1.4 to 2 times faster.

- [`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md),
  [`RMdifGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaCutoff.md)
  and
  [`RMdifGammaPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaPlot.md)
  compute partial gamma with a much faster vectorised routine.
  [`RMdifGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaCutoff.md)
  and
  [`RMdifGammaPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaPlot.md)
  no longer need `iarm`.

### Documentation

- The help pages of
  [`RMitemRestscore()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemrestscore.md)
  and
  [`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md)
  explain that misfit in one direction can cause flags in the other.
  [`RMitemRestscoreBoot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscoreBoot.md)
  no longer presents itself as a fix for large samples and points to
  [`RMitemRestscoreCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscoreCutoff.md)
  for testing.

## easyRasch2 1.3.1

CRAN release: 2026-09-13

### Bug fix

- **[`RMreliability()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliability.md)
  and
  [`RMreliabilityCurve()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliabilityCurve.md)
  now estimate the latent distribution’s mean instead of holding it at
  0.** With the mean pinned, the latent SD absorbed any mistargeting, so
  marginal reliability rose as targeting worsened. It now falls, as PSI
  does.

  **Values move downward for off-target samples** and barely at all for
  well-targeted ones, where the
  [`eRm::pcmdat2`](https://rdrr.io/pkg/eRm/man/eRm.data.html) example
  changes in the fourth decimal. On simulated data 2 logits off target,
  marginal reliability fell from .902 to .726 and the latent SD from
  2.02 to 0.96 against a true 0.90.

  [`RMreliabilityCurve()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliabilityCurve.md)
  gains a `latent_mean` attribute, and its default `theta_range` is now
  centred on that mean rather than on zero. The EAP prior is unchanged,
  so person estimates are unaffected.

## easyRasch2 1.3.0

CRAN release: 2026-09-12

### New features

- New
  [`RMreliabilityCurve()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliabilityCurve.md)
  plots conditional SEM, test information or conditional reliability
  across the latent scale, with the respondent distribution behind it.
  `benchmark` shades the region reaching a given reliability and reports
  the percentage of respondents inside it.

- New
  [`RMpersonChange()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonChange.md)
  tests, per respondent, whether a person location moved between two
  occasions by more than measurement error allows. `null` selects the
  estimand, `"measurement"` (default) or `"retest"`. Critical values
  come from the exact null by default, needing no simulation, and are
  well below 1.96 on short scales. `retest_sd_tip` reports how much
  occasion noise each flagged result tolerates. Single-respondent use
  needs `item_params` from an external calibration.

- New
  [`RMretestSD()`](https://pgmj.github.io/easyRasch2/dev/reference/RMretestSD.md)
  estimates the per-occasion SD of occasion-to-occasion fluctuation from
  a test-retest study, for use as `RMpersonChange(retest_sd =)`.
  Negative variance estimates are reported, not floored.

- [`RMtargeting()`](https://pgmj.github.io/easyRasch2/dev/reference/RMtargeting.md)
  gains `category_labels`, `row_gap`, `viridis_option`, `viridis_begin`
  and `viridis_end`.

### Breaking changes

- **[`RMtargeting()`](https://pgmj.github.io/easyRasch2/dev/reference/RMtargeting.md)
  now draws response-category bands in its bottom panel**, with
  threshold estimates and confidence intervals as a coloured error-bar
  row beneath. Categories that are never most likely, and threshold
  reversals, are marked in red. Pass `panel = "thresholds"` for the
  previous dot-and-whisker panel. Estimates are unchanged.

- **[`RMreliability()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliability.md)’s
  marginal reliability changes formula, and the row is renamed “Marginal
  (curve mean)”.** It is now the latent-density-weighted mean of
  `sigma^2 / (sigma^2 + SEM(theta)^2)` rather than Green’s subtractive
  coefficient, which could fall below zero and was floored there.
  **Results move upward**, more so on short scales (phq9 .862 to .886,
  `eRm::raschdat1[, 1:20]` .695 to .769). The superseded value is the
  `marginal_green` attribute of
  `RMreliabilityCurve(output = "dataframe")`.

### Bug fixes

- [`RMdimCFACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFACutoff.md)
  and
  [`RMdimCFA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFA.md)
  failed when an item name was not a syntactic R name, such as `Item 1`.
  The CFA is now fitted under placeholder names and the loadings mapped
  back. Results for syntactic names are unchanged.

## easyRasch2 1.2.0

CRAN release: 2026-08-23

### Breaking changes

- **[`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md),
  [`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md)
  and
  [`RMlocdepGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md)
  now flag on the multiplicity-corrected p-value rather than on the
  simulated interval.** `p_value` defaults to `NULL`, meaning `TRUE`
  when `cutoff` is the full cutoff object and `FALSE` otherwise, so
  calls that pass no cutoff or a bare cutoff table are unchanged.
  Flagging against an interval tests every item or pair at once and sets
  a family-wise error rate of `1 - width^m`, which the corrected p-value
  targets directly instead. Tables gain the `p_` and `padj_` columns.
  **Flagged items and pairs change.** Pass `p_value = FALSE` for the old
  behaviour. Follows Johansson (2026),
  <https://doi.org/10.31234/osf.io/7pqz4_v2>.

- **All three cutoff functions default to `hdci_width = 0.95`**, was
  `0.999` in
  [`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md)
  and `0.99` in
  [`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md)
  and
  [`RMlocdepGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaCutoff.md),
  **and the two local dependence cutoff functions default to
  `iterations = 400`**, was 500 and 250. The interval is now a
  description of where a fitting statistic is expected to fall rather
  than a decision rule, and 400 is the count that width needs. **Cutoff
  values change.**
  [`RMitemInfitCutoffMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoffMI.md)
  keeps `hdci_width = 0.999`, since
  [`RMitemInfitMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitMI.md)
  has no corrected-p-value path and the interval is still its decision
  rule there.

- **[`RMlocdepGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md)
  now tests each item pair once, on the larger of its two conditioning
  directions.** The p-value and the flag previously came from the
  canonical direction alone and were repeated in both tables, so the
  direction-2 table showed a coefficient beside a p-value computed from
  a different one, sometimes of the opposite sign. A new `gamma_pair`
  column carries the tested statistic and `gamma` still carries each
  direction’s own coefficient.
  [`RMlocdepGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaCutoff.md)
  and
  [`RMlocdepGammaPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaPlot.md)
  describe that maximum. **Cutoff values, p-values and flags all
  change.**

### Bug fixes

- [`RMdimMartinLof()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLof.md)
  sampled dichotomous null patterns from the wrong distribution (since
  1.0.0), which inflated the null distribution, gave a Type-I error near
  zero against a nominal 0.05 and badly reduced power. Polytomous data
  was unaffected. **Dichotomous Martin-Löf p-values from 1.0.0 and 1.1.x
  should be recomputed.**

- `parallel = TRUE` and `parallel = FALSE` now give identical results
  for the same `seed`, the per-iteration runners now pinning the
  generator that `mirai` workers otherwise change. Parallel results
  change, to agree with the sequential ones. Affects
  [`RMdifGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaCutoff.md),
  [`RMdimCFACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFACutoff.md),
  [`RMdimMartinLof()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLof.md),
  [`RMdimResidualPCACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimResidualPCACutoff.md),
  [`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md),
  [`RMitemInfitCutoffMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoffMI.md),
  [`RMitemRestscoreBoot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscoreBoot.md),
  [`RMlocdepGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaCutoff.md),
  [`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md)
  and
  [`RMreliability()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliability.md).

- `RMpersonFit(parallel = TRUE)` was not reproducible from `seed` at
  all, its workers having had no per-task seed. Respondents are now
  seeded individually. Results change in both paths.

- [`RMreliability()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliability.md)
  with the default `seed = NULL` now reproduces from a session-level
  [`set.seed()`](https://rdrr.io/r/base/Random.html), as the other
  simulation functions already did. The RMU row and the bootstrap
  intervals previously differed between two otherwise identical calls.
  Results for an explicit `seed` are unchanged.

- [`RMdimMartinLof()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLof.md)
  and
  [`RMdimMartinLofResiduals()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLofResiduals.md)
  no longer drop respondents for missingness on items outside
  `partition`. The 30-case minimum is likewise counted over the
  partitioned items only.

### Other changes

- The reminder about iteration counts is now two-tier, reworded from
  calibration to reproducibility, and applies to item fit and both local
  dependence functions. Below 400 iterations a once-per-session message
  reports that the Westfall-Young correction is mildly liberal, and
  between 400 and 1000 the table caption notes that error rates are
  calibrated but decisions remain somewhat seed-dependent. A separate
  once-per-session message reports the family-wise error rate implied by
  the interval whenever flagging is interval-based.

- [`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md)
  and
  [`RMlocdepGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md)
  warn when `correction` is `"fdr_bh"` or `"fdr_by"` and the bootstrap
  is too small for the procedure to reject anything. Over 36 item pairs
  Benjamini-Hochberg needs 720 iterations against 19 for the default
  Westfall-Young.

- [`RMlocdepGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaCutoff.md)
  is roughly 14 times faster, partial gamma now being computed by a
  vectorised internal rather than by
  [`iarm::partgam_LD()`](https://rdrr.io/pkg/iarm/man/partgam_LD.html),
  which also derives an asymptotic standard error and confidence
  interval that a simulated null does not use.

- The two conditional samplers are now one recursion over the nested
  gamma functions, computed once per call rather than per simulated
  person, and about four times faster on a six-item scale. A given
  `seed` no longer reproduces the p-values of earlier versions.

- Captions now report simulated datasets that had to be discarded, so
  the iteration count a result rests on can be read against the count
  requested.

- The three cutoff objects gain `requested_iterations`, and
  [`RMdimMartinLof()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLof.md)
  gains `sample_n_total` and `sample_has_na`.

- [`RMitemICCPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemICCPlot.md)’s
  caption now names the class-interval grouping that was actually used:
  the method, the number of groups formed, how many of those contain
  respondents when that is fewer, and whether the requested grouping had
  to fall back to score level.

- [`RMitemInfitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitPlot.md)
  draws its outer interval at `simfit$hdci_width` instead of a fixed
  percentile range, so the plot and the table describe the same
  interval.

- `RMpersonFit(parallel = TRUE, n_cores = NULL)` now reads
  `getOption("mc.cores")` before falling back to two workers, matching
  the cutoff functions. Results are unaffected by the worker count.

- New help topic `?easyRasch2-reproducibility` covers what `seed`
  guarantees, what the default `seed = NULL` inherits from a
  session-level [`set.seed()`](https://rdrr.io/r/base/Random.html), and
  the pinned generator’s side effects.

- Both Martin-Löf functions have been validated against the `pml` SAS
  macro (Christensen, 2004), kindly shared by Karl Bang Christensen. The
  statistic, the conditional log-likelihoods, the expected counts and
  the residuals reproduce the macro to numerical precision.

## easyRasch2 1.1.1

CRAN release: 2026-08-04

### Bug fixes

- [`RMtargeting()`](https://pgmj.github.io/easyRasch2/dev/reference/RMtargeting.md)
  no longer fails when the maximum possible raw score is odd. The
  default `bins` was the maximum observed raw score divided by two,
  which is fractional for an odd maximum (e.g. 13.5 for a nine-item 0-3
  instrument); ggplot2 4.0 rejects a non-whole `bins` in
  [`geom_histogram()`](https://ggplot2.tidyverse.org/reference/geom_histogram.html),
  which produced an
  `Error in seq.default(): 'to' must be a finite number` when the empty
  panel was scaled. The default is now rounded up.

### New features

- [`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md)
  gains a `statistic` argument (`"infit"`, the default, or `"outfit"`)
  that selects which conditional fit statistic the table reports.
  [`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md)
  already simulated both, but only infit could be displayed and tested.
  With `statistic = "outfit"` the cutoff bounds come from
  `outfit_low`/`outfit_high`, the bootstrap p-values from the simulated
  outfit distribution, and the columns are named `Outfit_MSQ`,
  `Outfit_low`, `Outfit_high`, `p_outfit`, `padj_outfit`. The
  multiplicity correction runs across items within the selected
  statistic, so testing both and reporting whichever flags is a larger
  family than either call corrects for. The default is unchanged.

### Other changes

- [`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md)
  changes its default iterations setting from 250 to 400. This is based
  on a simulation study, available at
  <https://github.com/pgmj/rasch_fwer>, and is intended for use with the
  FWER corrected p-values in
  [`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md),
  which will be the new default method in a future release. While 400
  iterations is the new recommended lowest level for all sample sizes, a
  final analysis should use 1000-2000 iterations.

## easyRasch2 1.1.0

CRAN release: 2026-07-14

### Bug fixes

- Respondents with **no responses at all** (all-`NA` rows) no longer
  crash the functions that fit a CML model on data retaining missing
  values.
  [`psychotools::pcmodel()`](https://rdrr.io/pkg/psychotools/man/pcmodel.html)
  errors on all-NA rows with an opaque “invalid argument type” (and
  [`psychotools::raschmodel()`](https://rdrr.io/pkg/psychotools/man/raschmodel.html)
  segfaults), so such rows are now dropped up front — with the standard
  “`N respondent(s) with no responses dropped.`” message — in
  [`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md),
  [`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md),
  [`RMitemRestscore()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemrestscore.md),
  [`RMitemRestscoreBoot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscoreBoot.md),
  [`RMreliability()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliability.md),
  and the observed-data overlays of
  [`RMlocdepQ3Plot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3plot.md)
  and
  [`RMitemInfitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitPlot.md).
  [`RMdifLR()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifLR.md)
  now drops such rows too (jointly with `dif_var`) instead of failing
  with [`eRm::LRtest()`](https://rdrr.io/pkg/eRm/man/LRtest.html)’s
  error. Functions that already used complete cases or called
  `.drop_empty_respondents()` are unaffected.

- [`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md)’s
  `sample_n` now counts the respondents actually used (all-NA rows
  excluded, incomplete responses still retained) and `sample_n_total`
  the raw input rows, matching
  [`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md)
  and the other `*Cutoff()` objects; previously the two were documented
  as always equal. Captions in the affected functions keep reporting the
  raw total in the `n = X of Y respondents` form.

- **[`RMdimMartinLof()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLof.md)
  /
  [`RMdimMartinLofResiduals()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLofResiduals.md):
  corrected the category weights in the Monte Carlo null sampler and the
  expected-count computation** (present in 1.0.0). The item parameters
  were passed to
  [`psychotools::elementary_symmetric_functions()`](https://rdrr.io/pkg/psychotools/man/elementary_symmetric_functions.html)
  with the wrong sign convention (it weights categories by `exp(-par)`),
  so the gamma functions used sign-inverted weights while the sampler’s
  numerator used the correct ones. Consequences of the bug: simulated
  null datasets did not follow the fitted model, the Monte Carlo null
  distribution (and hence the p-value) depended systematically on the
  *column order* of the data, and the residual table’s expected counts
  were wrong. The fixed sampler reproduces the exact conditional pattern
  distribution (verified against brute-force enumeration), and expected
  counts match enumeration exactly. **Martin-Löf p-values and residuals
  change relative to 1.0.0** — typically the corrected null distribution
  sits lower, so rejections become somewhat clearer. In addition, items
  are now processed in a fixed (alphabetical) internal order, so the
  same seed reproduces the same p-value regardless of how the data’s
  columns are arranged.

- [`RMreliability()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliability.md)
  is now fully reproducible with the same `seed`: the RMU estimate
  previously varied slightly between identical calls because `mirt`’s
  Metropolis-Hastings plausible-value sampler leaves the R random-number
  stream in a nondeterministic state (the draws themselves are
  reproducible), which perturbed the RMU split-half column assignments
  downstream. The function now re-seeds before the RMU iterations.

### Changes

- [`RMdimMartinLof()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLof.md)
  now returns `p_value_floor` (`1 / (actual_iterations + 1)`), the
  smallest attainable Monte Carlo p-value; the documentation explains
  that a p-value equal to the floor means no simulated statistic reached
  the observed one and should be read as “p \< floor” (increase
  `iterations` for finer resolution). The vignette’s Martin-Löf example
  now sets a seed and discusses this.

- [`RMdifTree()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifTree.md)
  gains `output = "list"`, returning both the tidy effect-size table
  (`$table`) and the augmented tree object (`$tree`) from a single fit
  (used by the jamovi module).

- [`RMpersonFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonFit.md)
  gains `output = "list"`, returning both the per-person data.frame
  (`$fit`) and the named list of person-fit maps (`$plots`) from a
  single computation — avoiding a second resampling run when both views
  are needed (used by the jamovi module).

- **`output = "dataframe"` now returns unrounded values** across the
  package; rounding is a presentation concern and now happens only when
  rendering the kable (whose displayed precision is unchanged). Affected
  functions:
  [`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md),
  [`RMitemInfitMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitMI.md),
  [`RMitemRestscore()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemrestscore.md),
  [`RMitemRestscoreBoot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscoreBoot.md),
  [`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md)
  (the `$pairs` table),
  [`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md),
  [`RMlocdepGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md),
  [`RMdimResidualPCA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimResidualPCA.md),
  [`RMdimCFA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFA.md)
  (both `$fit` and `$loadings`),
  [`RMreliability()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliability.md),
  [`RMdifLR()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifLR.md),
  [`RMdifTree()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifTree.md)
  (including the stability summary attribute),
  [`RMdimMartinLof()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLof.md)
  (the `wle_correlation` element),
  [`RMdimMartinLofResiduals()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLofResiduals.md),
  [`RMpersonParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonParameters.md)
  (dataframe and file/CSV output),
  [`RMpersonFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonFit.md),
  and
  [`RMitemParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemParameters.md)
  (dataframe and file/CSV output; previously rounded to 4 decimals,
  which also made the wide format’s mean `location` differ from the mean
  of its rounded threshold columns in the 5th decimal).
  [`RMscoreSE()`](https://pgmj.github.io/easyRasch2/dev/reference/RMscoreSE.md)
  already followed this convention.

- Consequently, `Flagged` labels and sorting are now always computed on
  the exact (unrounded) values. Items or pairs sitting exactly on a
  rounded boundary could in principle change flag relative to earlier
  releases; displayed tables are otherwise identical.

- Deliberately unchanged: the infit *simulation workers* still round the
  per-iteration statistics to 3 decimals before the cutoff computation,
  so simulation-based expected ranges reproduce earlier releases
  exactly.

- Minor layout changes for
  [`RMtargeting()`](https://pgmj.github.io/easyRasch2/dev/reference/RMtargeting.md)
  regarding number of bins if not set by user. Earlier it was sum
  score + 1, now it is sum score divided by 2.
  [`RMitemICCPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemICCPlot.md)
  gets slightly larger points and thicker error bars.

### Improvements

- [`RMitemICCPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemICCPlot.md)
  gains two grouping methods for the observed means, alongside the
  existing quantile grouping (`method = "cut"` is now a legacy alias for
  `method = "quantile"`): `method = "width"` for equal-width intervals
  on the total-score scale, and `method = "manual"` with the new
  `score_breaks` argument – the total scores at which a new group starts
  (the concept of RASCHplot’s `lower.groups`, without the leading zero).
  The documentation of the grouping rules and of the `error_band` (the
  model-implied interval for the observed mean per total score) was
  substantially expanded.
- [`RMplotTile()`](https://pgmj.github.io/easyRasch2/dev/reference/RMplotTile.md)
  gains a `text_size` argument for the cell labels (default 4, matching
  [`RMitemCatProb()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatProb.md)),
  and cells with **zero responses are now visually distinct**: they are
  taken off the colour scale and shown unfilled with a light grey
  outline (`zero_fill = "white"`, set to `NULL` for the previous
  behaviour), so the absence of data reads as absence rather than as the
  darkest end of the fill scale, where `n = 0` was nearly
  indistinguishable from `n = 1`. The caption notes the convention when
  empty cells are present.
- [`RMlocdepGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md)’s
  `output = "dataframe"` tables now include the `se`, `lower`, and
  `upper` (95% Wald CI) columns for each pair, matching
  [`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md);
  the formatted kable output is unchanged.

## easyRasch2 1.0.0

CRAN release: 2026-07-05

A large consolidation release. The headline change is that the whole
package now runs on a **single estimation engine** — conditional maximum
likelihood (CML) item parameters via `psychotools` and Warm’s
weighted-likelihood (WLE) person locations — replacing the previous mix
of `eRm` (MLE) and `mirt` (MML/EAP). On top of that: new CFA loading
diagnostics, three new functions for person+item parameters and person
fit, bootstrap p-values with multiplicity correction, and a round of
naming/output consistency fixes. After this release `eRm` is used only
by
[`RMdifLR()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifLR.md)
(Andersen’s LR test) and `mirt` only for the RMU plausible values
([`RMitemInfitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitPlot.md)’s
observed-fit overlay moved from an `eRm` fit to
[`psychotools::pcmodel()`](https://rdrr.io/pkg/psychotools/man/pcmodel.html),
matching
[`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md);
values agree to ~1e-6). Accordingly, **`eRm` has moved from Imports to
Suggests**:
[`RMdifLR()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifLR.md)
errors with an install hint when it is absent.

Many items below shift reported numbers slightly: the underlying
statistics are unchanged, only the estimation engine (WLE locations are
finite at extreme scores, so extreme-score cases are now retained rather
than dropped).

### Unified CML/WLE estimation engine

- **Observed item statistics** —
  [`RMitemRestscore()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemrestscore.md),
  [`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md),
  [`RMitemCatProb()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatProb.md),
  [`RMitemHierarchy()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemHierarchy.md),
  [`RMtargeting()`](https://pgmj.github.io/easyRasch2/dev/reference/RMtargeting.md)
  — moved to CML (`psychotools`) + WLE. The conditional `iarm`
  statistics are engine-invariant; only minor things move on the common
  grand-mean-zero scale (`Relative_location` via the WLE person mean;
  threshold SEs ~few %; polytomous ICC curve position; the targeting
  person distribution).
  [`RMdifLR()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifLR.md)
  deliberately stays on
  [`eRm::LRtest()`](https://rdrr.io/pkg/eRm/man/LRtest.html).
- **Parameter / score functions** — the shared `.rasch_fit_cml()` behind
  [`RMitemParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemParameters.md),
  [`RMpersonParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonParameters.md),
  [`RMscoreSE()`](https://pgmj.github.io/easyRasch2/dev/reference/RMscoreSE.md)
  now fits by CML via `psychotools`. Locations, person estimates and
  score SEs are unchanged (match `eRm` to ~5e-5); only
  [`RMitemParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemParameters.md)’s
  threshold SEs shift slightly (psychotools `vcov` vs the eRm delta
  method, ~few %).
- **[`RMscoreSE()`](https://pgmj.github.io/easyRasch2/dev/reference/RMscoreSE.md)**
  — the WLE method now reports the information-based SE
  `1/sqrt(I(theta))` (matching
  [`RMpersonParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonParameters.md),
  `catR`, `TAM`); point estimates unchanged, SEs differ (larger) at the
  score extremes, and the WLE solver/centring is now shared with
  [`RMpersonParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonParameters.md).
- **[`RMreliability()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliability.md)**
  — empirical reliability is replaced by a native **marginal
  reliability** (Green 1984; the “Empirical” row is now “Marginal”),
  While
  [`mirt::marginal_rxx()`](https://philchalmers.github.io/mirt/reference/marginal_rxx.html)
  uses `N(0,1)`, this integrates over the estimated latent variance, so
  it is correct on the Rasch logit scale; and the **PSI** is now the
  WLE-based separation reliability (`1 - mean(SEM^2)/Var(theta)`,
  excluding extreme scorers), replacing
  [`eRm::SepRel()`](https://rdrr.io/pkg/eRm/man/SepRel.html) + `mirt`.
  The bootstrap is now fully native (no `mirt` per resample). PSI can
  differ noticeably for scales with many extreme scorers; alpha and RMU
  are unchanged.
- **Simulation-based tools** now both generate and refit on the CML/WLE
  engine:
  [`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md)/[`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md),
  [`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md),
  [`RMitemInfitMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitMI.md)/[`RMitemInfitCutoffMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoffMI.md),
  [`RMitemRestscoreBoot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscoreBoot.md),
  [`RMdimResidualPCA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimResidualPCA.md)/[`RMdimResidualPCACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimResidualPCACutoff.md),
  [`RMdimCFACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFACutoff.md),
  [`RMdimMartinLof()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLof.md),
  [`RMdifGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaCutoff.md),
  [`RMlocdepGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaCutoff.md).
  The eRm-based internal `extract_item_thresholds()` helper is removed.
  Conditional / scale-invariant statistics (infit/outfit, item-restscore
  classification, the Martin-Löf Monte-Carlo p-value, pooled MI infit
  MSQ/SE) are unchanged; residual-based and simulated quantities shift
  slightly — Q3 values/cut-offs/flags (the statistic is unchanged;
  observed-vs-old-MML correlation is typically \>0.95), PCA eigenvalues
  / variance partition / cut-off, and the gamma cut-offs.
- [`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md)/[`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md)
  keep the previous engine available via `estimator = "MML"` (default
  `"CML"`); the estimator is stored in the cutoff object and reused by
  [`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md)/[`RMlocdepQ3Plot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3plot.md)
  (a mismatch is overridden with a warning).
  [`RMitemInfitMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitMI.md)’s
  pooled-SE caveat (Müller 2020) is now documented.

### New functions

- **[`RMpersonFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonFit.md)**
  — per-respondent conditional infit/outfit MSQ and the standardized
  log-likelihood `lz`, computed per response pattern (handles partial
  missingness, no biased person estimate in the residual). Significance
  is by Monte-Carlo resampling under the fitted model, not the
  unreliable asymptotic null (Sinharay 2016; Müller 2020). Output as
  table, data.frame, or a named list of person-fit maps; `zstd = TRUE`
  adds the Wilson-Hilferty transform (comparability only, not for
  inference); `flag = "underfit"` restricts flagging to the
  validity-relevant direction.
- **[`RMitemParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemParameters.md)**
  — item difficulty (dichotomous) or Andrich-threshold (polytomous)
  parameters in long/wide format, with optional SEs and Wald CIs.
- **[`RMpersonParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonParameters.md)**
  — per-respondent theta and SEM computed on each response pattern
  (handles partial missingness), via Warm’s WLE (default) or EAP under a
  normal prior (SD estimated by marginal ML unless fixed).
- Both
  [`RMitemParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemParameters.md)
  and
  [`RMpersonParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonParameters.md)
  support `output = "file"` to write the result table to a CSV at
  `filename` (the data.frame is also returned invisibly).

### CFA dimensionality: loadings + three-function split

CFA now also reports **per-item standardized factor loadings** (observed
vs a simulated expected range), restructured to match the other
simulation tools:

- [`RMdimCFACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFACutoff.md)
  is now **simulate-only** — returns the simulation object (null
  distributions + cutoffs for fit indices *and* loadings); it no longer
  computes the observed fit, and `output = "kable"` errors with a
  pointer to
  [`RMdimCFA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFA.md).
  **(Breaking.)**
- [`RMdimCFA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFA.md)
  *(new)* takes `data` + a required cutoff object and returns a list of
  two tables, `$fit` (CFI/RMSEA/SRMR) and `$loadings` (observed loading
  vs the two-sided expected range), as kables (default) or data.frames.
- `RMdimCFAPlot(cutoff_res, data)` now returns a **list of two ggplots**
  (`$loadings`, in the
  [`RMitemInfitCutoffPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitPlot.md)
  style; and `$fit`, the faceted fit-index distributions) and requires
  `data`. **(Breaking: previously a single ggplot.)**

### Bootstrap p-values and multiplicity correction

Six simulation-based diagnostics gain optional bootstrap p-values
computed against their simulated null distributions (`p_value = TRUE`;
the default `FALSE` leaves existing output unchanged). Shared mechanics:
each statistic is studentised by its bootstrap mean/SD; marginal
Monte-Carlo p-values have floor `1/(B+1)`; `correction` offers
Westfall-Young studentised-max step-down FWER (default),
Benjamini-Hochberg or Benjamini-Yekutieli FDR, or `"none"`; `Flagged`
then reflects `padj < alpha` while the simulated effect-size bands stay
in the tables. The full `*Cutoff()` object is required, and \>= 1000
cutoff iterations are recommended (warning below that). (Ferreira 2024;
Westfall & Young 1993.) Per function:

- [`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md):
  two-sided per item. The asymptotic BH-adjusted p-value and star
  columns from `iarm` are dropped in this mode (one p-value family per
  table); `p_gamma` / `padj_gamma` replace them.
- [`RMdimCFA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFA.md):
  one-sided in the unfavourable direction for CFI / RMSEA / SRMR,
  two-sided for the per-item loadings, corrected as two separate
  families.
- [`RMdimResidualPCA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimResidualPCA.md):
  a single one-sided test of the first-contrast eigenvalue, so no
  multiplicity correction is involved.
- [`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md):
  two-sided per item.
- [`RMlocdepGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md):
  one-sided per pair for excess positive LD (matching
  [`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md)),
  computed once per pair in the canonical direction (rest score = total
  − Item2, the simulated direction) and repeated in the direction-2
  table; correction runs over the full pair family before any `n_pairs`
  display filter; the `iarm` BH columns are dropped as in
  [`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md).
- [`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md):
  one-sided per pair, folded into the new per-pair `$pairs` table
  returned alongside `$matrix` (observed Q3 vs simulated band,
  directional flag, sorted by departure from the per-pair median,
  optional `n_pairs` cap).

[`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md),
[`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md),
and the newly extended functions share a “Multiple comparisons” help
section.

### Output and argument consistency

- All table and plot captions now report the estimation sample size in a
  common form: `n = X of Y respondents (<policy>)`, where `of Y` appears
  only when respondents were excluded and the policy note
  (`complete cases` / `incomplete responses retained` /
  `missing values imputed`) only when the input contained missing values
  — complete data reads simply `n = X respondents`. Terminology is
  “respondents” throughout (previously a mix of “persons” / “complete
  cases”). Sample size is newly reported by
  [`RMitemParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemParameters.md),
  [`RMpersonParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonParameters.md),
  [`RMitemHierarchy()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemHierarchy.md),
  [`RMitemCatProb()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatProb.md),
  [`RMscoreSE()`](https://pgmj.github.io/easyRasch2/dev/reference/RMscoreSE.md),
  [`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md),
  [`RMdimResidualPCA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimResidualPCA.md),
  [`RMpersonFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonFit.md)’s
  kable, and the descriptive plots
  ([`RMplotBar()`](https://pgmj.github.io/easyRasch2/dev/reference/RMplotBar.md),
  [`RMplotStackedbar()`](https://pgmj.github.io/easyRasch2/dev/reference/RMplotStackedbar.md),
  [`RMplotTile()`](https://pgmj.github.io/easyRasch2/dev/reference/RMplotTile.md));
  all other captions are reworded to the common form. The bootstrap-null
  plots
  ([`RMitemInfitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitPlot.md),
  [`RMdifGammaPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaPlot.md),
  [`RMlocdepGammaPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaPlot.md),
  [`RMlocdepQ3Plot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3plot.md),
  [`RMdimCFAPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFAPlot.md))
  report the simulation sample the same way, suffixed `per dataset`;
  their `*Cutoff()` objects store `sample_n_total` / `sample_has_na`,
  with a graceful fallback for cutoff objects from older versions.
  Respondents with no responses (all-NA rows) are dropped with a
  one-time message rather than triggering a CML fitting error, and
  [`RMplotTile()`](https://pgmj.github.io/easyRasch2/dev/reference/RMplotTile.md)
  likewise messages when rows with `NA` in `group` are dropped
  (previously silent; item-level `NA`s are retained in the descriptive
  plots).
- [`RMdifGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaCutoff.md)
  no longer prints an
  [`iarm::partgam_DIF()`](https://rdrr.io/pkg/iarm/man/partgam_DIF.html)
  result table on every iteration in sequential (`parallel = FALSE`)
  runs; the silencing sink is now also restored safely on iteration
  failure (hardened in
  [`RMlocdepGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaCutoff.md)
  too).
- [`RMdifLR()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifLR.md)
  captions now report the Andersen LR p-value as a plain number (exact
  to three decimals, `p < 0.001` below that) instead of the
  [`format.pval()`](https://rdrr.io/r/base/format.pval.html) scientific
  notation (`<1e-04`), and the test statistic is shown as χ² instead of
  `chi^2`.
- Naming aligned across functions (no deprecation aliases):
  [`RMdimResidualPCA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimResidualPCA.md)
  plot output is now `output = "ggplot"` (`"loadings"` kept as a
  backward-compatible alias);
  [`RMtargeting()`](https://pgmj.github.io/easyRasch2/dev/reference/RMtargeting.md)
  `output = "figure"` → `"patchwork"` (matching
  [`RMitemICCPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemICCPlot.md));
  [`RMitemRestscore()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemrestscore.md)
  `p.adj` → `p_adj`;
  [`RMitemInfitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitPlot.md)
  `output` → `statistic`.
- [`RMitemInfitCutoffPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitPlot.md)
  renamed to
  [`RMitemInfitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitPlot.md),
  matching the `<base>Plot` form of the other bootstrap-cutoff plot
  functions
  ([`RMdifGammaPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaPlot.md),
  [`RMlocdepGammaPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaPlot.md),
  [`RMlocdepQ3Plot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3plot.md),
  [`RMdimCFAPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFAPlot.md)).
  Because the old name shipped in the 0.8.0 CRAN release, it is kept as
  a **deprecated alias** that warns and forwards (unlike the 0.8.0
  renames, which dropped old names outright). Separately,
  [`RMdimCFAPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFAPlot.md)’s
  first argument `cutoff_res` was renamed to `simfit` to match the other
  plot functions (no alias).
- [`RMdifLR()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifLR.md)
  now defaults to `output = "kable"` (was `"ggplot"`), matching every
  other function that offers both a `kable` and a `ggplot` output
  ([`RMscoreSE()`](https://pgmj.github.io/easyRasch2/dev/reference/RMscoreSE.md),
  [`RMdimMartinLof()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLof.md),
  [`RMpersonFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonFit.md),
  [`RMpersonParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonParameters.md),
  [`RMdimResidualPCA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimResidualPCA.md)).
  Pass `output = "ggplot"` for the previous default.
- The `Flagged` column now labels misfit **direction** (`"overfit"` /
  `"underfit"` / `""`) instead of logical TRUE/FALSE in
  [`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md)
  /
  [`RMitemInfitMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitMI.md)
  (column type changes from logical to character).
  [`RMitemRestscore()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemrestscore.md)
  gains a `Flagged` column and drops the redundant significance-star and
  `Location` columns (trimmed headers + explanatory caption). Note the
  value direction differs: a *high* infit is underfit, a *high*
  restscore correlation is overfit.

### Other changes and fixes

- [`RMitemInfitMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitMI.md)
  and
  [`RMitemInfitCutoffMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoffMI.md)
  now accept `mids` objects whose items were imputed as ordered factors
  (as required by mice’s `polr` method): the completed data are coerced
  back to numeric responses internally, rather than erroring on the
  factor columns.
- [`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md)
  and
  [`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md)
  gain an experimental `dgp` argument — `"resample"` (default; resample
  WLE locations and simulate, a marginal null) vs `"conditional"`
  (simulate each pattern from the exact Rasch conditional given the
  observed total score, a matched conditional null) — stored in the
  result. See `dev/q3_dgp_comparison.R` / `dev/infit_dgp_comparison.R`.
- Q3 plot and table outputs now share a `$matrix` / `$pairs` structure.
  [`RMlocdepQ3Plot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3plot.md)
  returns a list of two plots: `$pairs` (the per-pair
  simulated-vs-observed dot-interval, previously the single return
  value) and `$matrix` (a lower-triangle diverging-RdYlBu Q3 tile
  heatmap with above-cutoff pairs outlined, adapted from
  `RASCHplot::ggQ3star()`; needs `data`, else `NULL`).
- [`RMitemICCPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemICCPlot.md)
  is reimplemented on the CML engine, replacing the
  [`iarm::ICCplot()`](https://rdrr.io/pkg/iarm/man/ICCplot.html)
  wrapper. The conditional item curve and its variance now come from
  `psychotools` CML thresholds + the exact conditional distribution
  given the total score. It draws **confidence intervals** on the
  observed class-interval means (`ci`, default on) and an optional model
  band (`error_band`); in DIF mode it shows per-group CIs and annotates
  each panel with the **partial-gamma DIF magnitude**
  ([`iarm::partgam_DIF`](https://rdrr.io/pkg/iarm/man/partgam_DIF.html),
  as in
  [`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md)),
  with the full table attached as `attr(., "dif_gamma")`. New arguments
  `ci`, `error_band`, `conf_level`, `min_n` (per-cell floor, 8),
  `items`; `method` / `class_intervals` / `dif_var` / `output` are
  unchanged. The conditional-ICC approach follows Buchardt, Christensen
  & Jensen (2023) and their `RASCHplot` package.
- [`RMlocdepGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md):
  corrected the `$direction2` caption / `@return` wording to “total -
  Item2” (with a note that direction 2 lists pairs in reverse order);
  computations unchanged (labelling fix).
- [`RMdifTree()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifTree.md):
  fixed a “variable lengths differ” error when a single covariate was
  passed by index or expression (e.g. `covariates = phq9[, 10]`). The
  derived non-syntactic column name is now matched as a literal column
  rather than re-evaluated as an R expression against the original
  (pre-NA-drop) data.
- `RMdifTree(stability = TRUE)` no longer silences the console in
  front-ends (e.g. RStudio) that redirect the message stream. The
  internal stderr capture used to muffle resample-fit noise reset the
  message sink to the default, clobbering the front-end’s sink; it now
  only redirects when no foreign message sink is active.
- `RMitemRestscore(p_adj = "none")` now returns the unadjusted p-values
  instead of `NA` with a “NAs introduced by coercion” warning. With no
  adjustment
  [`iarm::item_restscore()`](https://rdrr.io/pkg/iarm/man/item_restscore.html)
  omits the adjusted-p column, so the p-value is now selected by name
  rather than by a fixed column position (which had picked up the
  significance-stars column). The table header reads “p-value” in this
  case.

## easyRasch2 0.8.0

CRAN release: 2026-06-08

### Initial CRAN release!

### Visual consistency across all plot output

- Every `RM*` function that returns a `ggplot` now applies three shared
  internal theme helpers:
  - `er2_axis_margins()` — extra breathing room around the x and y axis
    titles.
  - `er2_plot_caption()` — left-aligned 9 pt plot caption. When the
    optional `ggtext` package is installed (new in Suggests), the
    caption renders via
    [`ggtext::element_markdown()`](https://wilkelab.org/ggtext/reference/element_markdown.html)
    so the APA-conventional italic “*Note.*” prefix can sit alongside
    roman body text. Without `ggtext`, it falls back to a plain
    `element_text(face = "italic")` and a plain “Note.” prefix — no
    markdown asterisks ever leak through to the rendered text.
  - `er2_caption()` — builds the caption string with the “Note.” prefix
    and wraps long captions at 90 characters via
    [`strwrap()`](https://rdrr.io/r/base/strwrap.html) so they no longer
    run off the right edge of the plot. The body text is wrapped first
    then prefixed, so the prefix is never broken by a line break.
- All three helpers are internal (`@noRd`) and not exported.

### New function

- **[`RMitemCatProb()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatProb.md)**
  plots model-implied category-response probability curves per item,
  similar to
  [`eRm::plotICC()`](https://rdrr.io/pkg/eRm/man/plotICC.html) or `mirt`
  trace plots but with a `ggplot2` / viridis output. Each item gets its
  own facet panel; one curve per response category is coloured from low
  to high using a continuous viridis palette. Polytomous items are fit
  with [`eRm::PCM()`](https://rdrr.io/pkg/eRm/man/PCM.html); dichotomous
  items fall back to [`eRm::RM()`](https://rdrr.io/pkg/eRm/man/RM.html)
  (recovering the standard two-category logistic ICC). Optional
  descriptive `item_labels` and `category_labels` make the output
  report-ready.
  - Optional **`label_curves = "path"`** mode (requires the optional
    `geomtextpath` package, in Suggests) writes each category’s label
    *along* its own curve in the classic IRT trace-plot style.
    Single-item only — pass the full multi-item dataset and use the
    `item` argument to choose which item’s curves to plot. The model is
    still fit on all items (CML threshold estimation needs the full
    dataset); only the rendering is filtered. Each category’s label is
    positioned at that curve’s modal theta (the peak of its bell for
    middle categories; the relevant edge for the monotone extreme
    categories), clamped a small margin in from the plot edges to
    prevent clipping.

### Function renaming for consistency

This release renames **22 exported functions** under a consistent
*domain-prefix → method → variant-suffix* scheme so that autocompletion
on a prefix (`RMdif`, `RMlocdep`, `RMitem`, `RMdim`, `RMplot`) surfaces
every related function. No semantic changes; only names.

A complete mapping is on the new `?easyRasch2-renaming` help page. The
short version:

| Domain | Prefix | Examples |
|----|----|----|
| DIF | `RMdif` | [`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md), [`RMdifGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaCutoff.md), [`RMdifGammaPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaPlot.md), [`RMdifLR()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifLR.md), [`RMdifTree()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifTree.md) |
| Local dependence | `RMlocdep` | [`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md), [`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md), [`RMlocdepQ3Plot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3plot.md), [`RMlocdepGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md), [`RMlocdepGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaCutoff.md), [`RMlocdepGammaPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaPlot.md) |
| Item statistics | `RMitem` | [`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md), [`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md), [`RMitemInfitCutoffPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitPlot.md), [`RMitemInfitMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitMI.md), [`RMitemInfitCutoffMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoffMI.md), [`RMitemRestscore()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemrestscore.md), [`RMitemRestscoreBoot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscoreBoot.md), [`RMitemICCPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemICCPlot.md), [`RMitemHierarchy()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemHierarchy.md) |
| Dimensionality | `RMdim` | [`RMdimResidualPCA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimResidualPCA.md), [`RMdimResidualPCACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimResidualPCACutoff.md), [`RMdimCFACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFACutoff.md), [`RMdimCFAPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFAPlot.md), [`RMdimMartinLof()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLof.md), [`RMdimMartinLofResiduals()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLofResiduals.md) |
| Descriptive plot | `RMplot` | [`RMplotTile()`](https://pgmj.github.io/easyRasch2/dev/reference/RMplotTile.md), [`RMplotBar()`](https://pgmj.github.io/easyRasch2/dev/reference/RMplotBar.md), [`RMplotStackedbar()`](https://pgmj.github.io/easyRasch2/dev/reference/RMplotStackedbar.md) |

Unchanged:
[`RMreliability()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliability.md),
[`RMUreliability()`](https://pgmj.github.io/easyRasch2/dev/reference/RMUreliability.md),
[`RMtargeting()`](https://pgmj.github.io/easyRasch2/dev/reference/RMtargeting.md),
[`RMscoreSE()`](https://pgmj.github.io/easyRasch2/dev/reference/RMscoreSE.md).

**Breaking change.** No deprecation aliases are shipped — existing
scripts will need a search-and-replace. See `?easyRasch2-renaming` for
the full table.

## easyRasch2 0.7.1

- New **`RMlocdepQ3plot()`** for visualising per-pair simulated Q3
  distributions against observed Q3 values, mirroring the design of
  `RMpgLDplot()` and `RMpgDIFplot()`. Supports `items` and `n_pairs`
  filters; with `data` supplied, ranks `n_pairs` by
  `|observed Q3 - median(simulated Q3 per pair)|`.
- `RMlocdepQ3cutoff()` now retains per-pair iteration-level data: the
  returned list gains `pair_results`, `pair_cutoffs`, `item_names`,
  `cutoff_method`, and `hdci_width`. Existing scalar outputs
  (`suggested_cutoff` etc.) are unchanged. New arguments `cutoff_method`
  (`"hdci"` / `"quantile"`) and `hdci_width` (default `0.99`) control
  how per-pair credible intervals are computed.
- [`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md)
  can now be called with the full list returned by `RMlocdepQ3cutoff()`
  (it auto-extracts `$suggested_cutoff`), matching the partial-gamma
  family convention. Numeric scalar still works.
- `RMpartgamLD()` and `RMpgLDplot()` gain an `n_pairs` argument to keep
  only the top-N pairs by `|gamma|` (LD) or by
  `|observed - median(sim)|` deviation (plot).
- `RMpartgamLD()`, `RMpartgamDIF()`, and `RMitemrestscore()` now use
  consistent column headers: `Adj. p-value (BH)` and a new
  `p-value sign.` star-string column. `RMitemrestscore()`’s former
  `Absolute_difference` column is now a *signed* `Difference` (observed
  − expected), so over- and underfit are visually distinguishable at a
  glance.

## easyRasch2 0.7.0

- New **`RMbarplot()`** and **`RMstackedbarplot()`** join `RMtileplot()`
  for easy visualization of item response data distributions.
- New **`RMciccPlot()`** for conditional item characteristic curves
  plot, also includes DIF analysis for categorical DIF variables.
- New
  **[`RMitemHierarchy()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemHierarchy.md)**,
  which outputs a plot illustrating the item hierarchy with item
  thresholds and confidence intervals.
- Modified `RMcfaCutoff()` to only use .scaled metrics for RMSEA and
  CFI, for stability. See documentation for more details.
- Bug fix for `RMmartinLof()` with dichotomous items.
- Bug fix for
  [`RMitemHierarchy()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemHierarchy.md)
  making option `item_labels` work as intended.
- Tests written for all functions, preparing for CRAN submission in the
  nearish future.
- Drafted a package intro/vignette

## easyRasch2 0.6.0

- New **`RMcfaCutoff()`** for testing unidimensionality against
  simulation-based cutoff values for model fit metrics.
  - **`RMcfaPlot()`** shows figure with distribution of simulation
    results and observed model fit values.

## easyRasch2 0.5.8

- New
  **[`RMdifTree()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifTree.md)**
  for testing DIF with continuous variables, such as age in years, as
  well as combinations of DIF variables (DIF interactions).
  - Also implements use of `stablelearner`, as recommended by Henninger
    et al.
    2025. to assess stability of tree-based results.
  - Borrows from
    - raschtreeMH (<https://github.com/mirka-henninger/raschtreeMH>)
    - effecttree (<https://github.com/mirka-henninger/effecttree>)
  - See these two papers (and
    [`?RMdifTree`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifTree.md))
    for more details:
    - Henninger, M., Debelak, R., & Strobl, C. (2023). A new stopping
      criterion for Rasch trees based on the Mantel-Haenszel effect size
      measure for DIF. Educational Psychological Measurement, 83,
      181-212. <doi:10.1177/00131644221077135>
    - Henninger, M., Radek, J., Debelak, R., & Strobl, C. (2025).
      Partial credit trees meet the partial gamma coefficient for
      quantifying DIF and DSF in polytomous items. Behaviormetrika, 52,
      221-257.

## easyRasch2 0.5.7

- New
  **[`RMdifLR()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifLR.md)**
  for testing DIF of categorical variables using Andersens’s Likelihood
  Ratio test as implemented in package `eRm`
- Visualization of response data using a tile plot with
  **`RMtileplot()`**.
  - Optional `group` faceting, which is useful for DIF-analyses.
- Added Martin-Löf test of dimensionality **`RMmartinLof()`** based on
  Christensen & Kreiner (2007, doi: 10.1177/0146621605286204), for both
  dichotomous and polytomous (PCM) items.
  - Also added post-processing function **`RMmartinLofresiduals()`**.

## easyRasch2 0.5.6

- Added **`RMresidualPCA()`** for evaluating patterns in the
  standardized residuals from the RM/PCM. Outputs either a table with
  eigenvalues and explained variance or a figure with standardized
  loadings on the first residual contrast and item locations.
- Added **`RMpcaCutoff()`** to determine a simulation-based critical
  value for the largest eigenvalue.

## easyRasch2 0.5.5

- Added **`RMbootRestscore()`** for use with large sample sizes. See
  <https://pgmj.github.io/rasch_itemfit/> for more details.
- Added
  **[`RMscoreSE()`](https://pgmj.github.io/easyRasch2/dev/reference/RMscoreSE.md)**
  that produces a transformation table (or figure) from ordinal sum
  scores to WLE (Weighted Likelihood Estimation) interval scores.
- Modified `RMlocdepQ3cutoff()` to improve speed.

## easyRasch2 0.5.4

- **[`RMtargeting()`](https://pgmj.github.io/easyRasch2/dev/reference/RMtargeting.md)**
  for Wright map style plots.
- New functions for handling missing data with conditional item infit
  MSQ by multiple imputation using package `mice`.
  - **`RMinfitcutoff_mi()`** uses the `mids` object containing multiple
    imputated datasets (output by
    [`mice::mice()`](https://amices.org/mice/reference/mice.html)) to
    run simulations on each datasets and combines the results. Splits
    iterations across imputations (e.g. 250 total / 5 imputations = 50
    each).
  - **`RMiteminfit_mi()`** calculates and pools conditional infit from
    the imputated datasets and optionally uses the `RMinfitcutoff_mi()`
    output for cutoff values.
  - Works with existing **`RMinfitcutoffPlot()`**

## easyRasch2 0.5.3

- New functions **`RMpartgamLD()`** and **`RMpgLDcutoff()`** for
  evaluating local dependency of item pairs in both directions.
  - Plot function **`RMpgLDplot()`**, similar to **`RMpgDIFplot()`**
  - NOTE: The simulation-based cutoffs have not yet been evaluated in a
    systematic way. Default choices may not be sensible, please try
    different numbers of iterations and hdci_width.

## easyRasch2 0.5.2

- New functions **`RMpartgamDIF()`** and **`RMpgDIFcutoff()`** for
  evaluating DIF of categorical external variables.
  - Also with plot function **`RMpgDIFplot()`**, similar to
    `RMinfitcutoffPlot()`
  - NOTE: The simulation-based cutoffs have not yet been evaluated in a
    systematic way. Default choices may not be sensible, please try
    different numbers of iterations and hdci_width.

## easyRasch2 0.5.1

- New function **`RMinfitcutoffPlot()`** to illustrate distribution of
  simulated conditional item infit MSQ values together with the observed
  value.

## easyRasch2 0.5.0

- **`RMinfitcutoff()` gains `cutoff_method` and `hdci_width`
  parameters**: By default (`cutoff_method = "hdci"`,
  `hdci_width = 0.999`), per-item cutoff intervals are now computed
  using the Highest Density Interval via
  [`ggdist::hdci()`](https://mjskay.github.io/ggdist/reference/point_interval.html)
  (99.9% HDCI). Set `cutoff_method = "quantile"` to restore the previous
  behaviour (2.5th/97.5th percentiles). The `ggdist` package is only
  required when `cutoff_method = "hdci"` (added to Suggests). The
  returned list now also includes `cutoff_method` and `hdci_width`
  fields.

- **`RMiteminfit()` caption updated**: When `cutoff` is the return value
  of `RMinfitcutoff()`, the kable caption now states the cutoff method,
  e.g.
  `"Cutoff values based on 250 simulation iterations (99.9% HDCI)."` or
  `"Cutoff values based on 250 simulation iterations (2.5th/97.5th percentile)."`.

## easyRasch2 0.4.0

- **`RMiteminfit()` gains optional `cutoff` parameter**: Accepts the
  return value of `RMinfitcutoff()` (or its `$item_cutoffs` data.frame
  directly). When provided, per-item cutoff boundaries (`Infit_low`,
  `Infit_high`) and a logical `Flagged` column are added to both
  `"dataframe"` and `"kable"` output. The kable caption includes the
  number of simulation iterations when available.

- **New `RMinfitcutoff()`**: Simulation-based (parametric bootstrap)
  cutoff determination for \[RMiteminfit()\]. Supports both dichotomous
  and polytomous data. Optional parallel processing via `mirai` (falls
  back to sequential if not installed). Returns per-item 2.5th and
  97.5th percentiles of simulated infit and outfit MSQ distributions
  (`$item_cutoffs`), together with the full iteration-level results
  (`$results`). Requires the `iarm` package (Suggests).

## easyRasch2 0.3.0

- **New `RMiteminfit()`**: Computes conditional infit MSQ statistics for
  each item via
  [`iarm::out_infit()`](https://rdrr.io/pkg/iarm/man/out_infit.html),
  enriched with item locations relative to the sample mean person
  location. Supports both dichotomous (Rasch model via
  [`eRm::RM()`](https://rdrr.io/pkg/eRm/man/RM.html)) and polytomous
  (Partial Credit Model via
  [`eRm::PCM()`](https://rdrr.io/pkg/eRm/man/PCM.html)) data. Requires
  the `iarm` package (Suggests). Output options: `"kable"` (default,
  plain-text
  [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html)) or
  `"dataframe"`. Optional `sort = "infit"` sorts by infit MSQ
  descending. Only complete cases are used for conditional fit
  calculation.

- **New `RMitemrestscore()`**: Computes observed and model-expected
  item-restscore correlations via
  [`iarm::item_restscore()`](https://rdrr.io/pkg/iarm/man/item_restscore.html),
  enriched with absolute differences between observed and expected
  values, item average locations, and item locations relative to the
  sample mean person location. Supports both dichotomous (Rasch model
  via [`eRm::RM()`](https://rdrr.io/pkg/eRm/man/RM.html)) and polytomous
  (Partial Credit Model via
  [`eRm::PCM()`](https://rdrr.io/pkg/eRm/man/PCM.html)) data. Requires
  the `iarm` package (Suggests). Output options: `"kable"` (default,
  plain-text
  [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html)) or
  `"dataframe"`. Optional `sort = "diff"` sorts by absolute difference
  descending.

## easyRasch2 0.2.0

- **[`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md)**:
  `cutoff` is now optional (default `NULL`). When omitted, the raw Q3
  residual correlation matrix is returned without any dynamic cut-off
  applied. When provided, the dynamic cut-off (mean Q3 + cutoff) is
  shown in the kable caption as before. Supersedes the requirement to
  always supply a cutoff value (PRs
  [\#2](https://github.com/pgmj/easyRasch2/issues/2) and
  [\#3](https://github.com/pgmj/easyRasch2/issues/3)).
- **New `RMlocdepQ3cutoff()`**: Simulation-based (parametric bootstrap)
  cutoff determination for
  [`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md).
  Supports both dichotomous and polytomous data. Optional parallel
  processing via `mirai` (falls back to sequential if not installed).
  The `$suggested_cutoff` is the 99th percentile of the simulated Q3
  max–mean distribution.
- **New internal helpers** in `R/utils-simulation.R`: `sim_poly_item()`,
  `sim_partial_score()`, and `extract_item_thresholds()`.
- **Dependencies**: `eRm`, `psychotools (>= 0.7-3)`, `parallel`, and
  `utils` moved/added to Imports. `mirai` added to Suggests.

## easyRasch2 0.1.0

- Initial package structure.
- Added
  [`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md)
  for Yen’s Q3 residual correlation analysis of local dependence.
