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
