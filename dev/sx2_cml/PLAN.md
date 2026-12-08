# RMitemSX2: CML S-X2 with a conditional bootstrap, dev plan

Started 2026-12-06. Status: plan only, no code, no simulations run.

Builds on `dev/sx2_null_diagnostic.qmd` and `dev/sx2_comparison_v2.qmd`
(book chapter `rasch_book/chapters/sx2-infit.qmd`). Those studies used mirt's
MML S-X2. Their conclusion: S-X2 is a second opinion at large n. It detects
less than conditional infit with Westfall-Young, but resists the false-flag
cascade when several items misfit, and the resistance belongs to the statistic.

Order of documentation, as agreed 2026-12-06: every calibration step below is
written up first in a dev qmd (`dev/sx2_cml.qmd`), and then promoted to a new
section of the existing book chapter `sx2-infit.qmd`, after an audit (see memory:
fix errors before promotion).

## Decisions agreed 2026-12-06

1. **Separate exported function, `RMitemSX2()`.** It shares internals with
   `RMitemCatFit()` (`.catfit_prepare()`, `.cond_cat_probs()`,
   `.sim_given_totals()`, `.fit_cml_thresholds()`) but is not merged into it.
   (Name open again, see "Open questions": the dichotomous statistic is van den
   Wollenberg's q_i.)
2. **Collapsing of sparse cells should adapt to sample size.** Candidate rules
   below. The rule is chosen in calibration step 2.
3. **Bootstrap p only.** No asymptotic chi-square p. The multiplicity correction
   (Westfall-Young or Holm) is decided by the validation results (step 5).
4. **No RMSEA.** One-sentence note in the help page pointing to the book
   chapter, which shows that with a simulated reference RMSEA behaves like S-X2,
   and that a fixed .05 cutoff fails in both directions.
5. **Prior art cited in the help page** (see below).
6. **No RMitemCatFit arm** in the validation (user, 2026-12-06: CatFit had low
   power against item misfit in the earlier study).
7. **Book: a new section in `sx2-infit.qmd`**, with a revision-history entry.

## The statistic under CML

For an item i with categories 0..m_i and total score r, the Rasch/PCM
probability given the total score is

    P(X_i = x | r) = eps_ix * gamma^(i)_{r-x} / gamma_r

with gamma the elementary symmetric functions. In Orlando and Thissen's
expected proportion (2000, eq. 12; Kang and Chen, 2008, eq. 6), numerator and
denominator share the factor int exp(r theta) / D(theta) phi(theta) dtheta for a
Rasch or partial credit model, and it cancels. So for these models mirt's S-X2
is the expression above evaluated at MML item estimates, and phi only enters
through those estimates. Orlando and Thissen (2000, p. 51) say as much: for
Rasch models the model's predictions can be compared directly with the observed
data in each score group. Two consequences:

- With CML estimates there is no latent parameter, so the df problem found in
  the null diagnostic (mirt charges the latent variance to every item) does not
  arise. Since only a bootstrap p is reported, df is not needed for the p at all.
- The parametric bootstrap becomes conditional: simulate response patterns given
  each respondent's observed total score at the CML estimates, refit by CML,
  recompute. No latent distribution is assumed anywhere. This is what
  `RMitemCatFit()` already does.

Observed and expected counts per item, score group g and category x:

    O_igx = number in group g responding x to item i
    E_igx = sum over respondents v in g of P(X_i = x | r_v)
    S-X2_i = sum_g sum_x (O_igx - E_igx)^2 / E_igx

For a dichotomous item and no collapsing this is van den Wollenberg's (1982)
q_i (eq. 14-15), see Prior art.

Respondents with extreme total scores are left out (their responses are fixed by
the score), as in `.catfit_prepare()`. Complete cases only, since the total
score must cover the same items for everyone.

**Grouping fixed across draws.** The conditional bootstrap keeps every total
score, so the score-group sizes N_r are the same in every draw. The collapsing
is decided once, from the observed N_r and the observed-data CML fit, and the
same groups and cells are used in every simulated dataset. Raw S-X2 is then on
the same footing in every draw, and the `qnorm(1 - p_df1)` transform the v2
study needed (mirt re-collapsed in each draw) is not needed.

**p-values.** `.bootstrap_pvalues(tail = "upper", moments = "joint")`, as the
other bootstrap functions. Items with different numbers of cells are put on a
common scale for the step-down by the joint studentisation.

## Collapsing rule (decision 2)

Every rule that works on expected counts already depends on n, because expected
counts scale with n: at small n more groups are merged. The question is whether
the threshold itself should also change with n. With a bootstrap reference the
rule does not affect calibration, only power and resistance to the cascade. The
v2 results suggest these pull in opposite directions. S-X2 resisted the cascade
because it is an omnibus test with about 17 df, weak against the small slope
changes the cascade creates. Fewer, larger groups give more power against slope
misfit in the misfitting item, and probably also in the fitting items that the
cascade pushes. So the rule has to be chosen on both.

The published rules differ more than the plan first assumed:

- Orlando and Thissen (2000, p. 56): start at each end of the score range and
  merge toward the middle until all expected counts are at least the minimum.
  They compared minimum 4 with minimum 1 and chose 1, partly because 4 left too
  few score groups for a positive df. Orlando and Thissen (2003, p. 297) give
  the minimum as 0.1, without comment. Treat 1 as the documented rule.
- Kang and Chen (2008, p. 396): for polytomous items, merge adjacent
  categories within a score group to an expected count of 1, instead of merging
  score groups. Structurally empty cells (P = 0 at that score) are handled by
  merging the extreme score groups into the nearest feasible one.
- mirt 1.48 `collapseCells()`: neither of these. It merges the structurally
  empty score groups, drops score groups with no respondents, merges groups with
  a single respondent, merges categories within a row (Kang and Chen style),
  drops rare categories, and then merges any row that still has a small cell
  into the neighbour with fewer respondents. Every rule that looks at observed
  counts only uses N_r here, which the conditional bootstrap keeps fixed.

Candidates, all applied per item to the observed-data expected counts:

- **OT1, both ends toward the middle, minimum 1** (Orlando and Thissen 2000).
  For polytomous items with category merging within score groups first (Kang
  and Chen).
- **OT5, the same with minimum 5.** The null diagnostic found it removes the
  far-tail excess of the asymptotic test but cuts the df a lot at n = 150. That
  matters less with a bootstrap reference.
- **OTn, minimum rising with n.** For example minimum = clamp(n / 100, 1, 10),
  or a target number of score groups G(n). Exact form decided after step 2a.
- **mirt's rule**, only as the reference in step 0a, not as a candidate.

## Prior art (checked 2026-12-06, all full texts in `articles/itemfit/`)

- **van den Wollenberg (1982a, Psychometrika 47:123-140).** For each item, the
  table of positive and negative responses by score group r = 1..k-1, expected
  counts n_r eps_i gamma^(i)_{r-1} / gamma_r from the overall CML estimates
  (eq. 14), and the per-item statistic q_i = sum_r of the Pearson terms for both
  cells (eq. 15). **This is S-X2 with CML expected counts, for dichotomous items,
  18 years before Orlando and Thissen.** He gives q_i k - 2 df (k - 1 score
  groups, one df lost to the item's sufficient statistic), so the latent
  distribution is not charged to the item. The global Q1 sums the q_i with the
  correction (k - 1)/k for their dependence (eq. 18), exact only when all item
  parameters are equal. Q1 agrees closely with Andersen's likelihood ratio test
  and Martin-Löf's T (Tables 3-5), and stays close to chi-square except with
  extreme item parameters, where small expected counts make it unstable (p. 134).
- **van den Wollenberg (1982b, APM 6:83-91)** and the theorem in 1982a
  (p. 126): when two Rasch-homogeneous subtests have equal item parameters and
  equally distributed traits, the combined test behaves as Rasch-homogeneous in
  every score-group partition, so Q1, Andersen's LR test and the other
  first-order tests cannot detect the multidimensionality (Table 6: rho 0 to .9,
  no detection). The second-order Q2 (item pairs within score groups) does
  detect it. **This is a blind spot of S-X2 by construction, and probably of
  conditional infit too**, since infit's expectation given the total score also
  depends only on the first-order probabilities. Q1 does detect differing
  discrimination (1982a, Table 7). See step 4.
- **Glas (1988, Psychometrika 53:525-546), section 3.** The same expected counts
  (eq. 9). R1c combines all items' deviances in each score group with their full
  covariance into one global test with (k-1)(k-2) df (Theorem 3), and shows
  per-item "scaled deviances" (Table 3). He describes Q1 as having no derived
  asymptotic distribution (p. 529-530).
- **Orlando and Thissen (2000, APM 24:50-64).** S-X2 and S-G2 under MML, 1PL to
  3PL. df = score groups left after collapsing minus "the number of parameters
  used to calibrate the item" (p. 56). They note that the dependence among the
  items' tables leaves the df unclear (p. 52). Type I error close to .05 at
  n = 1000 for 10, 40 and 80 items (Table 1). Their 1PLM has a common slope
  estimated with the latent variance fixed. The text does not say whether the
  common slope was counted in each item's df, so **it does not settle whether
  mirt's deduction of the latent variance matches their definition**. van den
  Wollenberg's k - 2 is the clearer source for the df of the Rasch case.
- **Orlando and Thissen (2003, APM 27:289-298).** One nonlogistic item among
  3PL items, n = 500 to 2000, 10 to 80 items. ROC curves, not calibrated tests.
  Performance improves with n and test length, and is poor for 10-item tests at
  n = 500. They note that one misfitting item affects the calibration and so the
  fit of the others (p. 296), which is the cascade in other words, but they do
  not measure it.
- **Kang and Chen (2008, JEM 45:391-406).** Generalized S-X2 for polytomous
  items under MML (PARSCALE), category merging within score groups,
  df = K_i Z_i - m - C_i. Type I error close to nominal for RSM, PCM and GPCM
  from n = 500 to 5000.
- Martin-Löf (1973, unpublished lecture notes, cited by van den Wollenberg and
  Glas): the same counts with the full covariance, a global test. Wright and
  Panchapakesan (1969): standardised deviates on the same table, with logical
  errors that bias it heavily (van den Wollenberg 1982a, p. 125). Not to be
  cited directly (not peer-reviewed or not read).
- Glas (1991, Cito report) and Glas and Verhelst (1989) extend score-group
  tests to the PCM. A report and an MML paper respectively, not cited in the
  help page unless needed.
- R packages installed here: `CDM::itemfit.sx2()` (MML models from CDM, sirt,
  TAM) and `pairwise::pairwise.S()` (Fischer-Scheiblechner S, a different
  test). Neither computes the CML statistic or a conditional bootstrap. CRAN as
  a whole not searched (no web access here).

**What is new here, narrowed:** not the statistic, which for dichotomous items
is van den Wollenberg's q_i. New are (a) the polytomous version with CML
expected counts as an item-level test, (b) a conditional bootstrap reference
that refits the model in every draw, so the estimated item parameters and the
dependence between items are accounted for without a df, and (c) a family-wise
correction across items. The help page should cite van den Wollenberg (1982a)
for the statistic, Orlando and Thissen (2000) and Kang and Chen (2008) for the
name and the polytomous form, and Glas (1988) for the expected counts.

## Calibration and validation steps

All in this container as smoke tests only (CLAUDE.md, at most 4 workers). Full
runs are scripts for the host, max 10 cores. Every script's output folder goes
into `.gitignore` before it runs. Cell results cached with dated and undated
`saveRDS`, so the dev qmd never recomputes.

**Step 0: algebra and equivalence (no simulation).**
- 0a. On a few datasets, take mirt's uncollapsed expected tables
  (`itemfit(fit_stats = "S_X2", return.tables = TRUE)$E.org`) and compare with
  the CML formula evaluated at mirt's MML item estimates. They should agree to
  numerical tolerance (quadrature error only), dichotomous and PCM. This checks
  the algebra without having to copy mirt's collapsing. Also a unit test
  (skip on CRAN).
- 0b. The same data with CML estimates: how far CML S-X2 is from mirt's, on
  the same grouping.
- 0c. Timing of one call at 20 dichotomous and 9 polytomous items, n = 500 and
  2000, to set the default `iterations` and the cost of the later steps.

**Step 1: null calibration.** Fresh data per replication.
- Item sets as in the null diagnostic: (a) 20 dichotomous items evenly spaced
  on [-2, 2], (c) 9 polytomous items with four categories. Plus (d) 5 and 10
  polytomous items with five categories, for short scales. Orlando and Thissen
  (2003) found S-X2 weak at 10 items, and van den Wollenberg (1982a, Table 5)
  found Q1 unstable with extreme item parameters, so also (e) 20 dichotomous
  items spread on [-4, 4].
- n = 150, 500, 1000, 2000. theta ~ N(0, 1.5^2).
- Every collapsing rule from the same simulated draws (the rule only changes
  how the counts are grouped, so one refit per draw serves all rules).
- Per-item rate and family-wise rate at .05, both corrections (WY and Holm on
  the bootstrap marginal p), with Monte Carlo SEs. Count of draws dropped
  (empty category).
- One skewed theta distribution, since the conditional bootstrap should not
  depend on it. A check of the claim, not a new arm.

**Step 2: collapsing rule.**
- 2a. The v2 misfit cells (dichotomous, k = 1 and 3, rho .15/.50/.75), every
  rule from the same draws. Detection of misfitting items and the share of
  datasets with any fitting item flagged. Choose the rule, including the form
  of OTn.
- 2b. The same for the polytomous sets in step 4.

**Step 3: comparison on the v2 datasets (dichotomous).**
- The v2 script generates each replication from `set.seed(1e6 * cell index +
  rep)` with `rnorm`/`runif` only, so the same datasets can be regenerated and
  CML S-X2 paired with the cached infit WY and mirt S-X2 bootstrap results. First
  verify that the regeneration reproduces the cached mirt `sx2` values for a
  few replications per cell (the cache was made with mirt 1.46.1, this
  container has 1.48, so compare at a tolerance and note the version). If it
  does not reproduce, rerun infit as well.
- Per cell: detection, cascade, perfect recovery, paired discordance against
  infit WY and against the mirt S-X2 bootstrap.

**Step 4: polytomous misfit (new, v2 had none).**
- 9 polytomous items with four categories (set c), k = 1 and 3, n = 150 to 2000.
- Two mechanisms: a second dimension (rho .50, .75) as in v2, and a
  discrimination different from 1 (slope 0.55 and 1.6, as in the RMitemCatFit
  study). van den Wollenberg (1982a, Table 7) found Q1 sensitive to the second.
- **Blind-spot cell (from van den Wollenberg's theorem).** Two equal halves of
  the items, same item parameters, each half on its own trait with the same
  distribution, rho .5. Expected: S-X2 and infit both near the null rate, a
  local dependence test (RMlocdepQ3) detects it. Dichotomous and polytomous,
  n = 500 and 2000 only. Shows what a clean S-X2 result does not rule out.
- Arms: RMitemSX2, infit WY. RMlocdepQ3 in the blind-spot cell only.

**Step 5: Westfall-Young or Holm (decision 3).**
- No new simulation: both corrections are computed from the stored marginal
  p-values and the stored simulated statistics of steps 1 to 4. WY is the
  package default for every bootstrap function and uses the dependence between
  items, so it should be at least as powerful as Holm at the same family-wise
  rate. Choose Holm only if the results show WY failing to hold the null or
  losing the cascade resistance. Note: the v2 Holm reanalysis compared Holm
  with BH on asymptotic p-values. It does not bear on WY against Holm.

**Step 6: write-up.** Dev qmd `dev/sx2_cml.qmd`, Typst PDF, figure-led with
tables in an appendix. Then, after an audit, a new section in the book chapter
`sx2-infit.qmd` with a revision-history entry.

## Function sketch (after step 2, before code: confirm with the user)

    RMitemSX2(data, iterations = <from 0c>, correction = "fwer",
              collapse = <from step 2>, item_labels = NULL,
              parallel = FALSE, n_cores = NULL, seed = NULL,
              output = c("kable", "dataframe", "list"))

- Output columns: `item`, `sx2`, `cells` (after collapsing), `p`, `padj`.
  List output ends with `kable`. Caption with `n = X of Y respondents
  (complete cases, extreme scores excluded)`.
- Help page: statistic (and its identity with van den Wollenberg's q_i),
  conditional bootstrap, collapsing rule, what a flag means (second opinion at
  large n, read with RMitemInfit()), what no flag does not rule out (the
  two-equal-subscales case, check local dependence), the RMSEA note, prior art,
  link to the book chapter.
- Tests: step 0a equivalence, reproducibility with seed (parallel and
  sequential agree), error on empty categories, NA handling.
- NEWS, `_pkgdown.yml`, README review (doc checklist).

## RMitemSX2 design, confirmed 2026-12-08

Follows `RMitemCatFit()`: one call does the bootstrap, since the reference
distribution is conditional on this dataset's total scores.

    RMitemSX2(data, iterations = 1000L,
              correction = c("fwer", "fdr_bh", "fdr_by", "none"),
              item_labels = NULL, parallel = TRUE, n_cores = NULL,
              seed = NULL, output = c("kable", "dataframe", "list"))

Confirmed by the user 2026-12-08: name, iterations 1000, full correction set
with WY default, `sx2_sim` kept, no collapsing argument. `parallel = TRUE`
(user question): no function uses `parallel = NULL`. The bootstrap functions
(RMitemInfitCutoff, RMitemRestscoreCutoff, RMlocdepQ3Cutoff, RMdifPartGam,
RMpersonChange, RMreliabilityCurve) default to `TRUE`, with workers from
`n_cores`, else `getOption("mc.cores")`, else a warning and sequential.
RMitemCatFit and RMitemCatFitPlot were the exceptions with `FALSE`. The
user chose `TRUE` for all three (option 1 of three offered, the others being
FALSE as in RMitemCatFit or a new `NULL` = parallel when mc.cores > 1).

- **No collapsing argument.** OT1, categories first (decision 2), built once
  from the observed-data expected counts and held fixed in every draw.
- **Data** (via `.catfit_prepare()`, unchanged): complete cases, extreme total
  scores left out, error naming the item when a category is empty or used only
  by extreme scorers. Dichotomous and polytomous items.
- **Bootstrap**: `.sim_given_totals()` at the CML thresholds, refit with
  `.fit_cml_thresholds()`, a draw with an empty category is dropped
  (`iterations_used`). One seed per draw, generator pinned, so parallel and
  sequential runs agree (as `.catfit_simulate()`), via
  `.maybe_parallel_lapply()`.
- **p-values**: `.bootstrap_pvalues(obs, sim, correction, tail = "upper")`.
  Default Westfall-Young (decision 3).
- **Untestable item** (one score group left after collapsing): `sx2`, `p` and
  `padj` NA, left out of the step-down, named in a message. Step 1: about none
  for OT1 except very wide item ranges at n = 150 (0.5%).
- **dataframe**: `item`, `sx2`, `sx2_sim` (mean of the simulated S-X2, the value
  expected when the item fits, about its df), `groups` (score groups after
  collapsing), `cells`, `p`, `padj`.
- **kable**: Item, S-X2, Expected, Cells, p, Adjusted p. Caption: what is
  tested, the reference (iterations_used datasets given each respondent's total
  score, re-estimated), correction label, `.n_caption()`, attrition and
  iteration notes, as in RMitemCatFit().
- **list** (class `RMitemSX2`): `table`, `correction`, `iterations`,
  `iterations_used`, `n_used`, `n_total`, `qualifiers`, `item_labels`,
  `tables` (observed and expected counts per collapsed cell, for a possible
  later plot), `kable` last.
- **Code**: new `R/item_sx2.R` with internal `.sx2_obs_tables()`,
  `.sx2_exp_tables()`, `.sx2_merge_categories()`, `.sx2_collapse_map()`,
  `.sx2_stat()`, ported from `sx2_cml_functions.R` (groups-first branch
  dropped). Existing internals reused unchanged.
- **Help page**: statistic (identity with van den Wollenberg's q_i for
  dichotomous items, Kang and Chen's generalisation for polytomous),
  collapsing, reference distribution, p-values, calibration and power from
  steps 1-5, what a flag means (second opinion at large n, read with
  RMitemInfit(), resists the cascade), what no flag does not rule out (the
  two-equal-halves blind spot, check local dependence with RMlocdepQ3()), the
  RMSEA note, prior art, link to the book chapter.
- **Tests** (`test-item_sx2.R`): OT1 statistic, p and padj equal the prototype
  (`sx2_cml_analysis()`) on seeded dichotomous and polytomous data; a hand
  computed S-X2 on a tiny table; untestable item; seed reproducibility, and
  parallel = sequential when mirai is installed; errors (empty category,
  labels); output types.
- **Docs**: NEWS bullet, `_pkgdown.yml` next to RMitemCatFit/RMitemInfit,
  README check.
- Not now: a plot function, jamovi.

## Open questions for the user

- Function name: keep `RMitemSX2()` (the name users know from mirt), with the
  help page saying the dichotomous statistic is van den Wollenberg's q_i?
- The book chapter's df paragraph (sec-sx2-df) says @orlando2000's definition
  does not remove the latent variance. Orlando and Thissen's text does not
  settle that for their 1PLM. van den Wollenberg (1982a) gives k - 2 for the
  Rasch case and is the better source. Correct the chapter (needs permission,
  existing manuscript).

## Log

- 2026-12-06: plan written. Decisions 1-5 agreed with the user.
- 2026-12-06: read Orlando and Thissen (2000, 2003) and van den Wollenberg
  (1982a, b), supplied by the user. Changes: prior art rewritten (the
  dichotomous statistic is van den Wollenberg's q_i), collapsing candidates
  re-based on the published rules (mirt's differs from both), step 0a compares
  uncollapsed tables, blind-spot cell added to step 4, item set (e) with
  extreme locations added to step 1. Decisions 6 and 7 agreed (no CatFit arm,
  new section in sx2-infit.qmd).
- 2026-12-06: user: keep the name `RMitemSX2()`. Book chapter df paragraph
  (sec-sx2-df) corrected to cite van den Wollenberg (1982a), with a
  revision-history entry and van den Wollenberg added to the book's bib.
- 2026-12-06: **step 0 done** (`sx2_cml/step0_equivalence.R`, results in
  `sx2_cml/results/step0.rds`, written up in `dev/sx2_cml.qmd` / .pdf). Six
  designs x 3 datasets, mirt 1.48, psychotools 0.7.7.
  - 0a: the CML formula at mirt's MML estimates reproduces mirt's uncollapsed
    expected tables to 1e-13 (same structurally empty cells, identical observed
    tables), and with mirt's collapseCells() mirt's S_X2 to 6e-14. Confirms the
    derivation, and serves as the unit test.
  - 0b: CML vs MML S-X2 on the same collapsing: r >= .996, largest absolute
    difference 1.8 (mean S-X2 38) at 9 polytomous items n = 500, largest
    threshold difference 0.26 logits at 5 polytomous items n = 250.
  - 0c: one bootstrap draw 7-51 ms on one container core (refit is most of it),
    so 1000 draws 7-51 s. About 5-8x faster per draw than the mirt bootstrap.
    `table()` in the prototype tabulation is slow at n = 2000, replace it.
  - Cost estimate for step 1 at B = 400: 5-20 s per replication. 5 item sets x
    4 n x 500 reps is about 30-35 core-hours, roughly 3-4 h on 10 host cores,
    plus the skewed-theta cells.
- 2026-12-06: **step 1 script written and smoke-tested** (not run in full).
  `sx2_cml/sx2_cml_functions.R` (prototype: tables, collapse maps, conditional
  bootstrap, p-values), `sx2_cml/step1_null.R` (run), `sx2_cml/step1_summarise.R`
  (slim summary, tracked). Collapsing implemented as OT(cmin) with a grid
  cmin = 1, 2, 5, 10, 20, all from the same draws. A rule that rises with n can
  then be read off this grid (OTn = a choice of cmin per n), so step 2 needs no
  new collapsing code. Order in OT(cmin): within a group of score groups,
  categories merged first (Kang and Chen, smallest cell into its smaller
  neighbour), and groups that still have fewer than two cells or a cell below
  cmin are merged from both ends toward the middle (Orlando and Thissen).
  Checks: every collapsed cell is at least cmin and no expected count is lost.
  OT1 S-X2 vs mirt's: r = .99 for 20 dichotomous items n = 500 and 9
  polytomous items n = 150, but r = .61 for 5 items with five categories at
  n = 150, where mirt merges categories and drops rare columns differently.
  Smoke test (2 cells x 4 reps, B = 20): no failures, no regenerated datasets,
  no dropped draws. Timing at B = 400, one container core: 3-11 s per
  replication for the dichotomous sets, 5-17 s for set c, 3-10 s for d5, 10-34 s
  for d10. Full run (24 cells x 500 reps) about 34 core-hours, about 3.5 h on
  10 host cores. Outputs: cells in `results/step1_cells/` (ignored), summary
  `results/step1_summary.rds` and the log tracked (checked with
  git check-ignore).
- 2026-12-06: **step 1 run 1 (host, 3 h, no failed replications) superseded
  by two prototype bugs; rerun needed.** Calibration looked right: per-item
  rate .038 to .059 in every cell and rule, WY family-wise rate outside the
  Monte Carlo band (.031 to .069 at 500 reps) in 5 of 119 cell-rules, about
  what chance gives. Two problems found while checking:
  1. *Single-group items.* When collapsing leaves one group of score groups,
     the CML estimating equations make each category's expected total equal
     its observed total, so S-X2 is 0 up to convergence error (at most 2e-6)
     and its p-value is noise. Mostly OT10/OT20 and set e (e n = 150 OT20:
     60% of items). Fix: such an item is untestable (NA), and the output gets a
     `groups` column. The WY step-down already leaves out NA comparisons.
  2. *Ties broke differently on different machines.* Rerunning replication 1
     of two cells in the container gave different collapse maps from the host
     for a few items (one S-X2 2.94 on the host, 0.05 here). The neighbour of a
     middle group was chosen by row sums of E, which equal the integer group
     sizes only up to rounding, so equal-sized groups tied in the last bits.
     Category totals of symmetric items tie the same way. Fix: group sizes
     from the integer N_r, and a relative tolerance of 1e-9 in the category
     comparisons. Check: 1e-12 noise on E changes no map over 24 cells x 3
     replications x 5 rules (4710 item maps), and before the fix it changed
     several. No collapsed cell below cmin, no expected count lost.
  Also in the summary: a replication with no testable item now counts as one
  without a false flag (it fell out of the denominator before: e n = 150 OT20
  showed 26 reps). Holm at B = 400 with 20 items can only flag an item whose
  statistic exceeds all 400 draws, which a discrete statistic (few cells)
  rarely does: Holm family-wise .012 at e n = 150 OT1 against WY .06. This
  favours WY (step 5). Run 1 cells and summary kept in
  `results/step1_cells_v1/` (ignored). Full rerun handed to the host.
- 2026-12-07: **step 1 done (run 2, host, no failed replications).** Written
  up in `dev/sx2_cml.qmd` (fig-step1, tbl-step1). Per-item rate .038 to .059
  over all testable cell-rules. WY family-wise rate outside the Monte Carlo
  interval in 7 of 118 (6 expected), three of them OT20. d5 n = 2000 per-item
  rate .038-.044 under every rule (one low cell, the rules share the data).
  Skewed theta: no difference. Untestable items (single group): 0 for OT1/OT2
  except e n = 150 (0.5%, 2.7%). e n = 150: 21% under OT5, 49% OT10, ~100%
  OT20. a n = 150 OT20: 99.9%. Polytomous sets at most 1.2%. Holm at
  B = 400 with 20 items is resolution-limited (e n = 150 OT1: .012 vs WY .060).
  Cross-machine check: replication 1 of four cells in the container gave the
  host's p and WY padj to the last digit (S-X2 within 1e-7). Next: step 2a
  (v2 dichotomous misfit cells, every rule), script needs a yes.
- 2026-12-07: **step 2a script written and smoke-tested** (not run in full).
  `step2a_misfit.R` regenerates the 20 v2 misfit cells (k = 1 at rho .50/.75,
  k = 3 at rho .15/.50/.75, n = 150-2000, 200 reps) from the v2 seeds, so the
  rows pair with the cached v2 infit and mirt S-X2 results by cell id and rep
  (step 3 needs no new data). The v2 null cells are left out (step 1 set a is
  the same design). A dataset CML cannot fit is skipped and counted, not
  regenerated, to keep the pairing. `step2a_summarise.R`: per cell, rule and
  correction, detection of misfitting items, share of datasets with a fitting
  item flagged, perfect recovery, untestable misfitting and fitting items, and
  WY detection per misfitting item. Smoke test (2 cells x 3 reps, B = 20):
  regenerated data reproduce the cached v2 infit MSQ to 2e-9, no failures.
  Expected cost about 8 core-hours, under 1 h on 10 host cores.
- 2026-12-07: **step 2a done** (host, 20 cells x 200 reps, no failures, no
  skipped datasets, no dropped draws), written up in `dev/sx2_cml.qmd`
  (fig-step2a, tbl-step2a). A larger minimum adds false flags on fitting
  items and little detection: k = 3, rho = .15, any fitting item flagged (WY)
  .07 (OT1) vs .51 (OT20) at n = 1000, .48 vs .92 at n = 2000. OT1 never more
  than 2 points above the lowest false-flag rate in any cell, detection at
  most 9 points below the best rule (OT20 at k = 3, rho = .50, n = 500, which
  flagged fitting items .09 vs .02). A minimum rising with n would add false
  flags where detection gains are smallest, so decision 2 (adaptive collapsing)
  is answered no on this evidence. **Provisional rule: OT1 at every n**, to be
  checked on polytomous misfit (2b, run within step 4). OT1 + WY matches the
  v2 mirt S-X2 bootstrap on the same datasets (k = 3, rho = .15, n = 2000:
  fitting flagged .48 in both), so step 3 is expected to show CML = mirt with
  infit WY more powerful. Needs the user's agreement on dropping the adaptive
  rule.
- 2026-12-07: **step 3 done** (no simulation, `step3_compare.R`): the v2
  datasets reproduce the cached mirt S-X2 with mirt 1.48 to 2e-8. CML OT1 vs
  mirt bootstrap S-X2: Spearman r of marginal p .978-.996, same flag on
  98.9-100% of item-results, discordance small and symmetric. Infit WY detects
  more and cascades (k = 3, rho .15: fitting flagged .51/.97 at n 500/1000 vs
  S-X2 .01/.07). Written up (fig-step3, tbl-step3).
- 2026-12-07: **step 4 script** `step4_poly.R` (`--cores`, `--part=misfit|
  blind|all`) and `step4_summarise.R`, smoke-tested. Seeds 4e8 + 1e6*cell + rep.
  Arms: CML S-X2 all rules, infit WY, Q3 WY in the blind cells (user: keep Q3,
  2026-12-08). Cost per full rep at n = 2000 (container core): S-X2 12-22 s,
  infit 34-78 s, Q3 52-72 s.
- 2026-12-08: **step 4a (misfit part) done** on the host, 32 cells x 200, no
  failures, written up (fig-step4a, tbl-step4a). OT1 within .05 of the best
  rule's perfect recovery in 25 of 32 cells. Exceptions: n = 150 (larger
  minimum detects more, e.g. rho .50 k = 1: OT1 .56, OT20 .83, fitting flagged
  .01/.08), the opposite of a minimum rising with n, and slope 1.6 (S-X2 weak
  under every rule, larger minimums somewhat better, OT1 more false flags at
  k = 3, n = 2000). Middle rules (OT5/OT10) often detect less than both OT1 and
  OT20: categories are merged before score groups. A groups-first merge order
  is untested (possible step). Infit detects at least as much everywhere and
  cascades; S-X2 under OT1 better perfect recovery at n >= 1000 for second
  trait or low slope. Blind part running on the host.
- 2026-12-08: **optional step 2c (groups-first merge order) written and
  smoke-tested** at the user's request. `collapse_map(groups_first = TRUE)`
  first pools adjacent score groups until each has >= cmin respondents per
  possible category, then applies OT(c) (rules OTc-g). Default unchanged.
  `step2c_groups_first.R` (`--cores`, `--part=null|misfit|all`) regenerates
  the step 1 polytomous null cells (c, d5, d10, 500 reps) and the 32 step 4a
  misfit cells (200 reps) from their seeds and computes both orders from the
  same draws. Smoke test at B = 400: category-first rules reproduce the stored
  step 1 and step 4 p and WY padj exactly. OT1g/OT2g equal OT1/OT2 where every
  score group already has enough persons, so the comparison is mainly at
  c >= 5 and small n. `step2c_summarise.R` writes the slim summary. Cost
  about 34 core-hours (null ~16, misfit ~18).

### 2026-12-08: step 4b (blind-spot cells) done

Host run of `step4_poly.R --part=blind` (12 cores, resumed after a stop), 4
cells x 200 reps, no failures. `step4_summarise.R` now also writes
`blind_items` (per-item raw p < .05 and WY rates with half and location).
Results, written up in `dev/sx2_cml.qmd` (Step 4b, fig-step4b, tbl-step4b):

- 20 dichotomous items: S-X2 blind as van den Wollenberg predicts. Any-flag
  share .030-.090 over rules (MC band .020-.080, OT2 n500 and OT20 n2000 at
  .090), infit .025/.050.
- 10 polytomous items (4 cat.): n = 500 .035-.075, but n = 2000 .115-.155 under
  every rule (infit .070). Raw per-item rate concentrated at the end items
  (locations -1.5 and 1.5 in both halves: .10-.15, middle .05-.085). Step 1
  null at n = 2000 showed no excess, so the signal comes from the two traits.
  The blind spot is not complete for polytomous items, signal weak. Mechanism
  not examined.
- Q3 positive control: a within-half pair flagged in .955 (dich20 n500) and
  1.000 (other cells), a between-half pair never.

User decided 2026-12-08: no LD-mechanism step for now. Step 2c (groups first)
running on the host.

### 2026-12-08: optional step 2c (groups first) done

Host run, 44 cells (12 null x 500, 32 misfit x 200), B = 400, no failures.
Category-first rules reproduced stored steps 1 and 4a exactly (max diff 0).
Written up in `dev/sx2_cml.qmd` (Step 2c, fig-step2c, tbl-step2c).

- Null: OTc-g holds its level (per-item .036-.056, any-flag .022-.070, 3 of
  57 testable outside the MC band vs 4 of 60 for OTc). OT20g untestable at n = 150.
- c = 1: identical to OT1 within .01 everywhere. c = 2: 9 of 44 cells differ
  by > .01, all but one at n = 150.
- c = 5-20: groups first narrows the middle-rule dip (det up to +.17, e.g.
  dim0.75 k1 n500 OT5 .43 -> .55) but stays below OT1 (.89).
- Best perfect recovery from a groups-first rule in 5 of 32 cells, at most
  +.03 over the best category-first rule, all low-recovery cells.
- OT1 within .05 of the best of all ten rules in 25 of 32 cells, same
  exceptions as 4a (n = 150, slope 1.6).

Conclusion: groups first does not change the choice. Collapsing-rule decision
goes back to the user (fixed OT1 recommended).

### 2026-12-08: decision 2 settled, step 5 done

- **Decision 2 (user, 2026-12-08): fixed OT1**, categories first. No
  n-dependent minimum, no groups-first option.
- **Step 5 (`step5_wy_holm.R`, no simulation; `results/step5_summary.rds`):**
  OT1, B = 400. Null (step 1, 24 cells): any-flag WY .032-.070, Holm
  .012-.070 (e n150 Holm .012 vs WY .060). Holm's first step needs
  p < .05/m, and with m = 20, B = 400 only p at the floor 1/401 qualifies:
  in step 2a Holm detection equals the share of misfitting items at the floor
  in every cell (max diff 1e-16). Misfit (52 cells): WY detects more in 35,
  less in 3 (at most .010), largest gain .080 (slope1.6 k3 n2000); perfect
  higher in 29, lower in 12; fitting-item flags slightly higher under WY in
  cascade cells (k3 rho .15 n2000 .480 vs .405). Written up in
  `dev/sx2_cml.qmd` (Step 5, fig-step5, tbl-step5).
- **Decision 3: Westfall-Young.**

Next: step 6 (audit of the dev qmd, then the book section in sx2-infit.qmd),
and the RMitemSX2 design confirmation before any package code.

### 2026-12-08: audit of dev/sx2_cml.qmd (step 6, first part)

Independent read (fresh agent) against the summaries: 7 errors, 4 stale, 6
minor, all fixed in the qmd and re-rendered. Errors: step 0b largest S-X2
difference attributed to the wrong design (now pcm9 n500 1.84, relative 8.4%
dich20 n500); OT20 band exceedances all below, not two; OT1->OT20 gains not
confined to k = 3 (at most 9 points); 26 not 27 score groups; ten not twelve
S-X2 values (4b); step 2c c = 2 count 5 of 44 all at n = 150 (9 came from
float differences of .01); the CML-vs-mirt speed ratio removed (the v2 timer
included infit). Stale: decisions 1-4 now listed in the Purpose section,
"provisional" and "decision 2 = rising minimum" wording replaced, step 2c
records the OT1 decision. Style grep clean.
Next: RMitemSX2 design confirmation, then code, then the book section using
the function for the worked example.

- 2026-12-08: design confirmed (see the design section). `parallel = TRUE`
  default for RMitemSX2, and RMitemCatFit / RMitemCatFitPlot changed from
  `FALSE` to `TRUE` (user). Their examples, the vignette source
  (`easyRasch2.Rmd.orig`, needs re-knitting) and the simulating calls in
  `test-item_cat_fit.R` now pass `parallel = FALSE`, as elsewhere in the
  package. Results unchanged (per-draw seeds). test-item_cat_fit: all pass,
  no warnings. No NEWS entry: both functions are new in the development
  version. Book chapter category-fit.qmd L400 calls RMitemCatFit() without
  `parallel`, so it warns on render unless mc.cores is set (not edited).

### 2026-12-08: RMitemSX2 implemented (uncommitted)

- `R/item_sx2.R`: `RMitemSX2()` plus `.sx2_obs_tables`, `.sx2_exp_tables`,
  `.sx2_merge_categories`, `.sx2_collapse_map` (OT1 only, groups-first
  branch dropped), `.sx2_stat`, `.sx2_cell_table`, `.sx2_simulate`.
  `.catfit_prepare()` and the other internals reused unchanged. List output
  also holds `cells` (merged cells per item with score range, categories,
  observed, expected) and `sim` (simulated S-X2, refitted draws x items).
- Check against the prototype `sx2_cml_analysis()` OT1 (dich20 n500, pcm9
  n300, 20 items on [-4, 4] n150): S-X2, NA pattern, groups and cells
  identical (max diff 0). p and padj reproduce from the stored `sim`.
  Parallel (2 daemons) identical to sequential. pcmdat2, 200 draws: 0.55 s.
- `tests/testthat/test-item_sx2.R`: hand computation from enumerated
  patterns at psychotools CML estimates (4 dich items, n = 2000, no merging),
  merge rules, collapse maps (cells >= 1, no count lost), argument and
  empty-category errors, output columns, seed reproducibility, list
  consistency (cells reproduce S-X2), caption, complete cases, low-iteration
  notice, untestable item, detection of a slope-0.3 item, parallel. All pass.
  The parallel test skips under load_all() until the package is installed
  (the mirai workers load the installed easyRasch2).
- Help page: numbers from the step 1, 2a, 3, 4 and 5 summaries (OT1, WY).
  DOIs for Orlando and Thissen (2000), Kang and Chen (2008) and van den
  Wollenberg (1982a, Psychometrika) supplied by the user 2026-12-08 and added.
- NEWS (new functions), `_pkgdown.yml` (Item Fit, after RMitemInfitCutoffMI),
  README (item fit list).
- Next: book section in sx2-infit.qmd using RMitemSX2() (confirm first), and
  the df paragraph citation (user 2026-12-08: use the correct citation, change
  it in the chapter later).

### 2026-12-08: book section written (step 6, second part)

- New section `sec-sx2-cml` in `rasch_book/chapters/sx2-infit.qmd`: the
  statistic, the procedure, a worked example run through `RMitemSX2()`
  (20 dich. items, k = 3, rho = .50, n = 2000, seed 2026 fixed before
  the run: infit flags i01, i05, i06, i11, S-X2 flags i01, i06, i11), null
  calibration (OT1), the minimum expected count, agreement with the mirt
  bootstrap, polytomous misfit, two equal subscales, WY vs Holm. Five figures
  and seven appendix tables, all numbers inline from the summaries.
- Summary, purpose, interpretation (new point 6 and cost paragraph), scope,
  status box, date-modified and revision history revised in place.
  "liberal"/"conservative" wording in the older text replaced (house rule).
- Scripts copied to `rasch_book/scripts/sx2/cml/` (paths edited for the book
  root), summaries to `rasch_book/results/sx2/cml/` (undated only, no cells).
- references.bib: DOIs for orlando2000, kang2008, vandenwollenberg1982, and
  the van den Wollenberg author field braced so APA prints the particle (it
  printed "Wollenberg (1982)" before, also in the df paragraph).
- Rendered in a scratch copy of the book (container), not in the book
  itself: the freeze must come from a host render.

Help link in `RMitemSX2()` now points to the section anchor `sx2-infit.html#sec-sx2-cml` (roxygen + Rd edited identically, user approved 2026-12-08).
