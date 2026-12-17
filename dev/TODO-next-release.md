# Next release (after 1.5.0)

Open items found after 1.5.0 reached CRAN (2026-12-15). Nothing is changed
yet. Decide each item before working on it.

## multcomp is needed by the default `RMdifAnchor()` anchor

Found 2026-12-15 by the jamovi update session (easyRasch2jmv
`dev/PLAN-easyRasch2-next-release.md`). Checked in easyRasch2 the same day.

**Cause.** `anchor = "forward"` (the default) calls
`psychotools::anchor(select = "MTT")`, which reaches psychotools's internal
`diftests()`. That function runs `stopifnot(requireNamespace("multcomp"))`.
`anchor = "gini"` does not need multcomp. No other easyRasch2 function calls
the anchor search.

**multcomp is not installed with easyRasch2.** It is only in Suggests, in
easyRasch2 and in psychotools (0.7-9 on CRAN imports only graphics,
grDevices, stats and utils). `install.packages()` does not install Suggests.
`tools::package_dependencies(recursive = TRUE)` over Depends, Imports and
LinkingTo shows multcomp nowhere in the easyRasch2 tree, so installing
psychotools first does not help.

**Consequences.**

1. An R user without multcomp who runs `RMdifAnchor()` with the defaults gets
   the psychotools error `requireNamespace("multcomp") is not TRUE`, with no
   install hint. It stops, so results are never wrong.
2. Suggests must be used conditionally (Writing R Extensions). The default
   anchor runs unguarded in the `\donttest` examples, in
   `tests/testthat/test-dif_anchor.R` (only one test has
   `skip_if_not_installed("multcomp")`) and in
   `tests/testthat/test-rounding.R` (three calls). No test file uses
   `skip_on_cran()`. The regular CRAN checks install all Suggests and pass,
   but CRAN's check without Suggests would fail and could bring a request to
   fix. The vignettes are precompiled and are not affected.
3. jamovi is not affected once the module bundles multcomp, which its plan
   does.

**Options.**

- (a) Move multcomp to Imports. This is the honest declaration, since the
  default needs it. No test or example changes. New downloads for users:
  multcomp, mvtnorm, TH.data, sandwich and zoo (survival and codetools ship
  with R). Needs one `multcomp::` reference, or R CMD check gives the
  "Namespace in Imports field not imported from" NOTE.
- (b) Keep it in Suggests and guard it: a check in `RMdifAnchor()` for
  `anchor = "forward"` that says to install multcomp or use
  `anchor = "gini"`, `skip_if_not_installed("multcomp")` on the
  forward-anchor tests in both files, and `@examplesIf
  requireNamespace("multcomp")` on the examples.

Recommendation: (a). Not worth a 1.5.1 on its own given the update count
(7 in 6 months at the 1.5.0 submission), unless CRAN asks.

**Why the code reviews missed it.** The redesign log (`dev/code-review/dif_lr.md:310`)
recorded "multcomp not needed" when the single-step correction moved into
easyRasch2. That was true of the correction but not of
`psychotools::anchor()`, which still calls `diftests()`. The reviews read
the easyRasch2 diff, where a call into an Imports package looks fine.
Every check environment had multcomp installed (Mac, container, GitHub
Actions via `setup-r-dependencies`, win-devel, CRAN), so nothing failed
until the jamovi module bundled only its Imports.

## Pre-submission routine: two additions

Prompted by the multcomp item above. Apply from the next release on.

1. **Check without Suggests before each CRAN submission.** Run
   `R CMD check` with `_R_CHECK_DEPENDS_ONLY_=true` (only Depends, Imports
   and LinkingTo available), or the rhub `nosuggests` platform through the
   existing `.github/workflows/rhub.yaml`. This mirrors CRAN's own
   no-Suggests check and catches any unguarded use of a Suggests package in
   tests, examples or code, not only this one.
2. **Code-review question for new calls into other packages.** For each new
   `pkg::fun()` call, ask whether `fun()` needs any of that package's
   Suggests at run time. Search the called function and the internal
   functions it calls for `requireNamespace` and `library`/`require`, for
   example with `deparse(body(...))` on its namespace. Add the question to
   the `/code-review` instructions or the review checklist. A design note
   that says a package is "not needed" should be backed by a run without
   that package installed.

## `RMdifTree()` classification uses the asymptotic partial gamma test

Found 2026-12-15 while answering how RMdifTree evaluates splits. Nothing
changed yet. **Corrected the same day** after reading Henninger et al.
(2023, 2025), which this note first missed: see "Published null
simulations" below. The case for a warning is much weaker than first
written.

**Two separate decision rules.**

- *Splits:* `psychotree::pctree()` / `raschtree()`, a score-based test of
  item-parameter stability per covariate, `alpha = 0.05` with Bonferroni
  across covariates (partykit `mob_control()` defaults), stopping at
  `minsize`. Not partial gamma or item-restscore. It is asymptotic. Not
  checked in this package (`dev/dif_tree_notes.md` has nothing on it), but
  checked by Henninger et al. (2023, 2025), see below: it holds 5% for
  n >= 500.
- *A/B/C classes and `Flagged`:* `pgamma_classify()` (`R/dif_tree.R`, about
  line 1661) uses gamma and SE from `iarm::partgam_DIF()`. A if
  |gamma| < .21 or the Wald test of gamma = 0 is not significant after
  `p_adj`, C if |gamma| > .31 and the test of |gamma| <= .21 is
  significant, B otherwise. This is the asymptotic SE found miscalibrated
  (liberal for dichotomous items), the reason RMdifGamma stopped reporting
  asymptotic p-values in 1.5.0. But the tree uses partial gamma only for
  polytomous items, where no miscalibration has been shown. Dichotomous
  data use the ETS MH rules with the asymptotic MH test.

**Published null simulations** (PDFs in `articles/DIF/`, read
2026-12-15):

- Henninger, Debelak & Strobl (2023, *EPM* 83(1), 181-212), Rasch trees
  with the MH (ETS A/B/C) stopping rule. No DIF, n 500/1000/2000/5000,
  20 or 40 items, binary covariate (plus a continuous one in a second
  setting), R = 50,000. The tree split in about 5% of replications at
  every n and test length. Given a split, n = 500 and 20 items: about 2.6
  items B and 0.1 C of 20, fewer at larger n; purification (none,
  two-step, iterative) had minor effects.
- Henninger, Radek, Sengewald & Strobl (2025, *Behaviormetrika* 52,
  221-257), PC trees with partial gamma. No DIF, n 500/1000/5000, 8 or 20
  items with 5 categories, binary covariate, equal groups (80/20 in the
  OSF supplement), R = 20,000, purification none/iterative crossed with
  adjustment none/FDR/Bonferroni. Splits in about 5%; given a split, items
  got B only at n = 500 with 20 items and no adjustment, and adjustment
  removed this. The 80/20 setting was slightly more liberal at n = 500
  without adjustment.

So without DIF the tree's false-positive rate is set by the split test
(about 5%), and the classification acts only after a split, where it
removes flags. Not covered by either paper: n < 500; impact (unequal
group means; the 2025 paper relies on Komboz et al., 2018); model
misspecification combined with impact, which inflates the split tests
(Bolt, 2002; Komboz et al., 2018, cited in the 2025 limitations); the
per-item calibration of the classification test; and non-DIF items when
other items have DIF, where purification relies on the classification.

**Where the classification feeds back.** `purification = "iterative"` (the
default since 1.5.0) drops items classified as DIF from the matching score,
so the test changes the other items' effect sizes. `prune_negligible = TRUE`
(default `FALSE`) removes splits where all items are A, so the test can
change the tree.

**Inconsistent with 1.5.0?** Only partly. RMdifGamma dropped the
asymptotic test, and RMdifTree classifies with the same test, but only for
polytomous items, only after a split, and the published simulations show
the tree as a whole behaving well under no DIF for n >= 500.

**Options, smallest first.**

0. Do nothing. The jamovi module decided this for itself on 2026-12-15:
   no footnote on the tree's tests.
1. Help page: cite Henninger et al. (2023, 2025) for the null behaviour
   (splits about 5%, n >= 500) and say smaller samples were not studied.
   Not a warning that the tests are miscalibrated. The old pointer to
   `RMdifGamma()` with `RMdifGammaCutoff()` needs rethinking, since the
   jamovi module dropped Partial Gamma DIF for its unanchored total score.
2. Classify against a simulated null per split, as `RMdifGammaCutoff()`
   does. Larger change, slower, and it interacts with purification.
3. Null simulation of the tree (needs MJ's yes before running), only for
   what the papers did not cover: n < 500 (e.g. 150, 250), impact between
   groups, and non-DIF items' classes when other items have DIF, with
   easyRasch2's own defaults (iterative purification, FDR). Repeating the
   papers' n >= 500 no-DIF conditions is not needed.

## Review the Meade (2010) citation in `RMdifImpact()` and the DIF vignette

Found 2026-12-15 by the jamovi update session. To review, not a known error.

On 2026-12-14 the rasch_book chapter "The practical impact of DIF" replaced
Meade (2010) with Steinberg and Thissen (2006) and Kleinman and Teresi (2016)
for the claim that significance and practical importance are separate
questions. easyRasch2 still cites Meade (2010) in `R/dif_impact.R` (lines 201
and 309, so the `RMdifImpact()` help page) and in `vignettes/dif.Rmd`.

**Decide.** Whether the package should follow the book, keep Meade, or drop
the citation (the claim is close to common sense). The jamovi module dropped
it to keep its reference list short.

## `RMitemCatFitPlot()` group legends may overflow the plot width

Found 2026-12-16 in easyRasch2jmv (Category Fit group plots). Not checked
in easyRasch2 yet.

With `dif_var`, the calibration and adjacent plots put the group legend
and the respondent-size legend side by side under the plot
(`legend.position = "bottom"`, `item_cat_fit_dif.R`). At the module's text
size, phq9 `edu` (3 groups) gives an 805 px legend on a 650 px canvas, cut
off at both edges. The module now stacks the two legends
(`legend.box = "vertical"`), groups first, and wraps the group legend onto
two rows when it alone is wider than the canvas (easyRasch2jmv
`R/catfit.b.R`, `.runGroups()`; `CHANGELOG-4.0.0.md`).

**To check:** whether the same overflow happens at R's default text size
and common device widths, with three or four groups and long labels. If
it does, the package fix is the same: `legend.box = "vertical"` plus a
fixed legend order (`guide_legend(order = )`, groups first). The residual
plot keys groups by fill only; a colour guide there would bring back the
grey outline legend that its scale hides.

## `RMtargeting()` centre/spread labels: placement

Found 2026-12-16 in easyRasch2jmv (Targeting Plot). Not changed in
easyRasch2 yet.

**Threshold label.** The "Mean = ..., SD = ..." (or median/MAD) label of the
inverted threshold histogram (`targeting_plot.R`, middle panel) is placed at
`y = -Inf` with `vjust = 1.5`. Under `scale_y_reverse()` that is the top
edge of the panel, pushed downward, so the label lands inside the panel, on
the bars and the dashed centre line. This happens at the package's own text
size, not only in the module. Fix: place it outside the panel, in a margin
as the person label is, or below the panel, with room made for it.

**Person label.** The top histogram's label sits above the panel (`y = Inf`,
`vjust = -0.5`, `clip = "off"`), but the panel's top margin is 5 pt
(`plot.margin = margin(5, 5, 0, 5)`), so the label is partly cut off at the
image edge. The module now enlarges the in-panel text 1.35x and sets that
margin to 24 pt (easyRasch2jmv `R/targeting.b.R`). In the package, a top
margin that fits the label at the default text size is enough.

**To check:** both labels at the default text size and typical device
sizes, mean/SD and `robust = TRUE` (median/MAD), and both `panel` options.
If the package fix changes the layout, check the module's 24 pt margin
override against it.
