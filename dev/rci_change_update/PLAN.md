# RMpersonChange(): per-respondent default, conditional test, tie fix

Started 2026-12-06. Findings from writing up the exact null in full, carried
into the package. Evidence: `dev/rci_exact_null.qmd`, section "Update
2026-12-06: whom the pooled critical value protects", and the scripts in this
folder (see README list at the end).

## Decisions (user, 2026-12-06)

1. **Default becomes the per-respondent null** (option 1a). The pooled
   critical value controls the Type I error rate only on average over the
   sample: on six items it flags 5.4% of unchanged respondents at the centre
   of the items and 0.2% three logits away, on twelve items 6.7% at the
   centre. The per-respondent null stays at or below 5.2% at every location
   on 4-20 items. Pooled stays available for group summaries (the proportion
   of respondents flagged).
2. **Add the test conditional on the two-occasion total** (Fischer, 2003;
   Klauer, 1991), with the mid-P p-value. Needs no plug-in location and no
   latent distribution. Largest rate 5.3% (centre of six items). On six
   items it has more power than the per-respondent null (20.3% vs 18.7%
   against a 1-logit change, averaged), level on twelve and twenty.
3. **Docs first, then code.**
4. The paper draft cannot be cited in docs. Every number in the help page,
   dev note and book comes from a script in this folder.

## Steps

- [x] Self-contained scripts and saved results in this folder
  (`helpers.R`, `numbers.R`, `plugin_itemest.R`, `validation.R`, `results/`).
- [x] `RMpersonChange()` help (2026-12-06):
  - critical values by length and categories recomputed with the
    quadrature design (1.64/1.73/1.81/1.87/1.92 (1.82 corrected to 1.81 on 2026-12-07); 1.60/1.72/1.78; reliability
    .65 to .91);
  - 1.96 is below `alpha` only on average, with its cost in power;
  - new "Pooled or per-respondent critical values" section (written so it
    stays true after the default flips: only the word "default" changes);
  - targeting paragraph with the quadrature numbers;
  - new "Estimated item parameters" paragraph from `plugin_itemest.R`;
  - exact vs simulate validation sentence from `validation.R`;
  - ordering example updated (7.46/3.59, 3.21/3.66, SE 0.49 to 1.47);
  - carry-over paragraph: polytomous form of Marais's shift, exact values at
    d = 0.5 and 1, power falls too; Q3 screen claim scoped to its 25-run
    check;
  - `method`: one sentence on why WLE, Warm (1989) and Kreiner (2025) added.
- [x] `RMdimResidualPCA()` help: paragraph on the PCA/t-test protocol (1.96
  rule 0.6-3.9% for fixed splits, from `numbers.R` `$ttest`), pointing
  prespecified partitions to `RMdimMartinLof()`.
- [x] Dev note `dev/rci_exact_null.qmd`: dated update section, dated note on
  the earlier "not worth using" verdict, appendix table, Reproduction list.
- [x] jamovi plan: section G9 in
  `easyRasch2jmv/dev/PLAN-easyRasch2-next-release.md`.
- [x] **Code: tie fix** (2026-12-06). `.pc_classify()` and the band use a
  1e-12 tolerance; regression test added and shown to fail without it.
  Original note: Classification compares `rci > crit_upper` without
  tolerance while `.pc_disc_pvalue()` uses 1e-12. Mirror-image score pairs
  tied at the critical value are split arbitrarily (six items, true items:
  3 -> 8 "increase" with p = .053, 10 -> 15 "none detected", same p). Fix:
  `rci > crit_upper + tol`, `rci < crit_lower - tol` in the classifier (and
  the band builder if it compares too). Results move for tied respondents
  only. Regression test with the 3 -> 8 / 10 -> 15 pairs.
- [x] **Code: default `conditional_crit = TRUE`** (2026-12-06). Signature,
  help, examples, NEWS done. Seven tests that silently assumed pooled now
  say `conditional_crit = FALSE`. The band is exact under per-respondent
  exact critical values (per-cell critical values in `.pc_band()`), tested
  under both scopes. Original note: Update signature, help
  word "Default", caption text, examples, tests that assume pooled, NEWS.
  Check the ggplot band (uses median critical values under
  `conditional_crit = TRUE`, documented as indicative).
- [x] **Code: conditional test** (2026-12-07). User decisions: only
  `critical = "conditional"` (mid-P), no strict variant; rename
  `conditional_crit` to `crit_scope = c("respondent", "pooled")`, old name
  kept with a deprecation warning (error if both given).
  - `.pc_cond_test()` in `R/person_change_exact.R`: restricts the joint
    score distribution (at the plug-in location, only to avoid underflow) to
    the observed total and renormalises. Ordered by |RCI| (two-sided) or
    signed RCI (one-sided). Flag iff mid-P p <= alpha. `crit_lower` /
    `crit_upper` are the most extreme RCI not flagged at that total,
    `-Inf`/`Inf` when nothing can be flagged (the caption counts them).
  - Branch inside `.pc_exact_null()`, so incomplete data works through the
    same answered-set lookups (joint gamma over both sets).
  - Errors under `null = "retest"`. `crit_scope = "pooled"` is ignored with
    a message. Band in the figure tested cell by cell at its own total.
  - Validated: p-values equal `cond_total_p(midp = TRUE)` from `helpers.R`
    to 1e-16 on all 361 score pairs of six 4-category items. Tests compare
    with an independent gamma-based enumeration, check theta-freeness,
    one-sided mirror symmetry, missing data, retest error, band agreement.
- [x] Help: conditional-test paragraph ("The test conditional on the total")
  with Fischer, Klauer, Gittler & Fischer; numbers from `numbers.R`
  (`$max_rate`, `$power_avg`). Notes that `plugin_itemest.R` did not
  include the conditional test.
- [x] Host run of `plugin_itemest.R` with the conditional arm (2026-12-07,
  6.1 min, 9,000/9,000 ok). Columns shared with the 2026-12-06 run are
  identical. Conditional test: true items 3.8/4.1/4.4% (6/12/20 items),
  estimated items averages 3.9-4.5%, 95th percentile at most 4.9%. Help
  paragraph and dev note (text + appendix table columns) updated.
- [x] rasch_book `rci-exact-null` chapter REVISED IN PLACE 2026-12-07,
  awaiting user review. Scripts copied to `rasch_book/scripts/rci/`
  (helpers, numbers, plugin_itemest, validation; book paths, run from book
  root), results to `rasch_book/results/rci/`. Book `numbers.R` reproduces
  the dev `numbers.rds` bit for bit. `numbers.R` gained `$mechanisms`
  (null SD, rescaled and constant-SE crit, SE vs SD, crit at theta = 0),
  other elements unchanged. All tables moved to an appendix. Removed dev
  history (old smooth-band story, simulate-path bug, "planned simulation
  study", old "not worth using" verdict). Open: ttest chapter line ~595 says
  "Complete data only, as in the RCI chapter (@sec-rci-scope)", now stale;
  slides `rasch-exact-null` not checked.
  Original note: rasch_book `rci-exact-null` chapter: after the code step, so it shows
  the finished method (book-promotion rule). Same numbers, same scripts.
  Notes from the user (2026-12-07):
  - **Revise in place.** No appended update section, no references to
    changes, reruns or additional work. Merge the new results (per-respondent
    default, pooled vs per-respondent rates by location, conditional test,
    targeting, estimated items, carry-over values, causal note) into the
    sections where they fit, so the chapter reads as one study. The dev
    qmd's "Update 2026-12-06" section is the source, not a template.
  - **Causal-inference note early in the chapter**, similar to the paper's
    Discussion paragraph (`paper_writing/rasch_rci_exact/index.qmd`, the
    paragraph starting "A flag under either null says"). Content: a flag
    shows change beyond the null, not why; an individual treatment effect
    needs the outcome without treatment, which is never observed (Holland,
    1986); comparing a participant's two occasions assumes nothing else
    would have changed the score (natural course, regression to the mean);
    then this paragraph, agreed with the user 2026-12-07 after reading
    Senn & Julious (2009) (the paper's Discussion now says the same):
    "A parallel-group trial identifies the average effect of treatment
    (Holland, 1986). Applied to the flag, it identifies the effect of
    treatment on the probability of being flagged, provided the flag is
    computed by the same rule in both arms. That is not the proportion of
    participants who benefited, which the trial does not identify (Senn,
    2004; Senn & Julious, 2009). The difference also depends on the
    instrument. The probability of a flag depends on where a participant
    starts and on how precisely the scale measures there, so a longer or
    better targeted scale changes the difference between arms although
    nothing has changed in how the treatment acts (Senn & Julious, 2009).
    Dichotomising change also discards information compared with analysing
    the follow-up locations with baseline as a covariate (Senn & Julious,
    2009)." The same-rule condition (one item calibration, one pooled
    critical value over both arms) is our own reasoning, not the papers'.
    Then: how effects vary is not identified without further assumptions
    (Senn, 2016); calling flagged
    treated participants "responders" claims more than the design supports
    (Senn, 2004); repeated crossover designs can study individual response,
    only for treatments whose effects do not persist. Cite the
    peer-reviewed papers, not the draft. holland1986, senn2004, senn2016 and
    senn2009 are in `rasch_book/references.bib` (added 2026-12-07). Tian &
    Pearl: the PDF supplied (AAAI-02, general identification condition) is
    not the probabilities-of-causation paper, so the bounds point is dropped.
  - **No unjustified "treatment effect" language.** Checked 2026-12-07: the
    chapter's carry-over section says "A flat treatment effect reads as a
    0.41 logit gradient ... a real interaction between treatment and
    baseline" about a simulated uniform change with no treatment or control
    arm. Use the dev-note wording (fixed there 2026-12-07): "A uniform
    change reads as a 0.41 logit gradient in baseline severity, and a reader
    with no access to $d$ has no way to tell that apart from change that
    really depends on where the respondent started." Also avoid
    "responder", "improvement due to", "benefited". Package help, NEWS,
    dev scripts and the jamovi files had no such wording (grep 2026-12-07).
    The help's `anchor = "t1"` sentence ("keeps post-treatment data out of
    it") is about calibration data, not an effect claim, and stays.
- [ ] jamovi module (G9) after the package change.

## Log

- 2026-12-07: help now says to analyse compared groups (trial arms) in one
  call, so one calibration and one pooled critical value apply to all
  (user approved).
- 2026-12-07: user questioned "a difference between arms in the proportion
  flagged is a valid group comparison" (paper draft wording, carried into
  the chapter note). Holds only as the effect on P(flagged) with the flag
  defined identically in both arms; qualified in the chapter note above.
  Package help ("Use the pooled ones for summaries over a group, such as the
  proportion of respondents with a flagged change") does not say to compute
  one pooled value over both arms: candidate addition, ask the user. The
  paper's Discussion sentence has the same gap (user to decide).

- 2026-12-07: open, not done: `plugin_itemest.R` covers pooled and
  per-respondent only. Estimated item parameters under the conditional test
  are unstudied (help says so). Add an arm on the host if the book chapter
  should report it.

- 2026-12-06: the paper draft had the same tie fault (all flag comparisons
  now use 1e-12). Values that moved there: pooled power .225 -> .218,
  smallest flagged increase 1.37 -> 1.44, 6-item carry-over power
  .088 -> .084, two appendix cells.
- 2026-12-06: with `critical = "simulate"` and per-respondent critical
  values (now the default scope), one test run at 100 iterations showed a
  respondent classified as an increase with p = .109: the critical value is
  an interpolated quantile (type 7) of 100 draws, the p-value a count.
  Documented (use exact or raise `sim_iter`); not changed. Pre-existing for
  `conditional_crit = TRUE`, now more visible.

- 2026-12-06: tie problem found when the figure of rates by location came out
  lopsided. Helpers and `numbers.R` now flag with a 1e-12 tolerance; pooled
  power on six items changed from 22.5% to 21.8% (help corrected), other
  quoted values unchanged. `plugin_itemest.R` results unaffected (smoke run
  identical with and without the tolerance).
- 2026-12-06: the help's earlier critical values (1.62/1.70/...) came from a
  sample of 400 draws; the new ones use quadrature over N(0, 1.4^2).
- 2026-12-06: the earlier dev-note conclusion that the conditional test is
  "not worth using" rested on items spread over +-2.5 logits and an N(0, 1)
  sample (from `dev/carryover_dependence.R`), and did not consider that the
  pooled default controls the rate only on average.

## Files

- `helpers.R`: exact-null functions (plug-in null, per-respondent flags,
  conditional test, two-dimensional recursion for carry-over, t-test null).
- `numbers.R`: all exact quantities, `results/numbers.rds`, seconds.
- `plugin_itemest.R`: estimated items, 9,000 samples, ~6 min on 10 cores
  (host), `results/plugin_itemest.rds`.
- `validation.R`: enumeration vs simulated response vectors + exact vs
  simulate paths, ~13 min on 10 cores (host), `results/validation.rds`.
