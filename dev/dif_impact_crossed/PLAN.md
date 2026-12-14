# DIF variable crossed with the comparison variable

Started 2026-12-09. Follow-up to the DIF impact chapter (rasch_book
`chapters/dif-impact.qmd`, draft) and `RMdifImpact()`.

## Question

The chapter and `RMdifImpact()` compare the two groups of the DIF variable
itself. There, split and remove have the same precision because the split item
cannot inform Δ. What if the DIF is by one variable (gender) and the comparison
is between groups of another (A vs B), with women shares p_A and p_B?

Reasoning before the check (from the 2026-12-09 discussion):

1. Keep: bias in Δ ≈ −d (p_B w̄_B − p_A w̄_A), w̄ the item's information share.
   Nearly cancels at p_A = p_B, grows with p_B − p_A; the chapter's case is the
   extreme p_A = 0, p_B = 1.
2. Split by gender: within gender the item is common to A and B, so it informs
   Δ. Split should be more precise than remove, most at p_A = p_B. The error in
   the estimated shift enters Δ about in proportion to p_B − p_A.
3. Local bias and classification at a cut are between men and women and do not
   depend on the A/B composition.

## Step 1: population values (cheap check)

Script `crossed_theory.R`: Study 1 machinery (`dev/dif_impact_theory.R`),
expected statistics, no simulation. Grid: dich/poly (4 cat.), k = 5, 20,
central/off-target DIF item, d = 0.5, 1.2, gender mean difference
gamma = 0, −0.5, mu_B = 0.5, n = 500/500, (p_A, p_B) = (.5, .5), (.2, .2),
(.3, .7), (.1, .9), (0, 1). Latent mean (one normal per A/B group) and WLE mean.
160 settings.

Smoke test 2026-12-09 (container, dich, k = 5, central, d = 1.2, gamma = 0):

| p_A, p_B | keep impact (latent) | SE keep | SE remove | SE split |
|---|---|---|---|---|
| .5, .5 | −.009 | .095 | .105 | .096 |
| .2, .2 | −.006 | .095 | .105 | .096 |
| .3, .7 | −.129 | .095 | .105 | .098 |
| .1, .9 | −.249 | .094 | .105 | .102 |
| 0, 1 | −.309 | .094 | .105 | .105 |

At (0, 1) split and remove have the same SE, as in the chapter (check passes).
Points 1 and 2 hold in this setting.

### Full run (host, 2026-12-09, 10 cores, 4.9 min)

160 settings, 960 rows, all CML fits converged, no failed settings.

- **Keep, latent mean.** The impact scales with p_B − p_A: relative to the
  (0, 1) impact it is .40-.46 at (.3, .7) and .80-.82 at (.1, .9). At equal
  shares a residual remains, up to −.024 logits (poly, 5 items, central,
  d = 1.2, .5/.5), which is .33 SE at 500/500, i.e. 2-9% of the (0, 1) impact.
  At (0, 1) the impact ranges from −.015 to −.309.
- **Split.** Latent-mean impact within ±.0034 everywhere. WLE-mean impact up
  to .026 (dich., 5 items, off-target, d = 1.2, (0, 1)): the WLE bias differs
  between the men's and women's scorings, as in the chapter.
- **SE, latent mean, split/remove.** 5 items: .913-.975 at equal shares,
  .928-.979 at (.3, .7), .970-.991 at (.1, .9), .995-1.003 at (0, 1). 20
  items: .993-1.001 everywhere. The gain is largest for a central
  dichotomous item (.913-.919 at .5/.5) and smallest for an off-target
  polytomous one (.963-.975).
- **SE, split/keep, latent.** .991-1.043 at equal shares (5 items), up to
  1.118 at (0, 1), which equals remove/keep there.
- **WLE mean, split/remove.** In logits: at 5 items with a dichotomous
  off-target item, split is less precise than remove even at equal shares
  (1.03-1.06), and up to 1.147 at (0, 1). In SMD units (the chapter's scale,
  since the WLE SD differs between k and k - 1 items): .996-1.001 at equal
  shares, up to 1.094 at (0, 1). So split gains nothing for the WLE mean.
- **dshift** (change in the latent-mean Δ per unit error in the estimated
  shift) .001-.029 at equal shares, up to .262 at (0, 1).
- **Null bias.** With gamma = −0.5 each A/B group is a two-normal mixture; the
  one-normal latent mean is then off the target by at most 7e-4 logits.

Conclusions: reasoning points 1 and 2 hold (point 3 was not computed: local bias
is between men and women by definition). Keep "nearly cancels" at equal shares
is true but not zero (up to a third of an SE at 500/500, more at larger n).
Split beats remove for the latent mean by up to 9% in SE at 5 items, about 1%
at 20 items.

## Step 2: book chapter (2026-12-09)

Script copied to `rasch_book/scripts/dif-impact/crossed_theory.R` (book
paths), results to `rasch_book/results/dif-impact/crossed_results.rds`
(undated). `chapters/dif-impact.qmd`: paragraph "DIF by another variable" at
the end of the Study 1 results, numbers inline (code at the end of chunk
`s1-numbers`), appendix table `tbl-dimp-s1-crossed`, a Not covered sentence
and a Reproduction bullet. Rendered in the scratch copy; host render needed.

## Step 3: design sketch for `RMdifImpact()` (no code yet)

### What changes when the compared groups are not the DIF groups

| Output | Between | Change |
|---|---|---|
| `dif` (shifts) | DIF groups | none: the split model is fitted by `dif_var` as now |
| `impact` | compared groups | new target: Δ between `compare_var` groups, keep vs split |
| `items` | compared groups | per-item impact on that Δ |
| `local`, `curve` | DIF groups | none: same θ, different DIF group |
| `rates` | DIF groups now | could add rates per compared group (mixtures of the DIF-group rates) |
| `projection` | compared groups | target needs group sizes and the DIF-group shares in each |

### Arguments

- `compare_var = NULL`: vector of length `nrow(data)` with two groups. `NULL`
  keeps the current behaviour (compare the DIF groups). Rows with `NA` dropped
  with a message, as for `dif_var`.
- `compare_reference = NULL`: the reference level of `compare_var` (first
  level by default). Differences are focal minus reference of
  `compare_var`, and the labels in the output say which variable.
- `target`: with `compare_var`, `n` gives the compared groups' sizes and a new
  element `share` gives the share of the DIF focal group in each. Means and
  SDs per compared group as now.

### Estimators with `compare_var`

Each person is scored with the parameters of their DIF group (keep: pooled
for everyone).
- Latent mean: one normal per compared group, fitted by MML with the item
  parameters fixed, each person's likelihood from their DIF group's
  parameters (as `mml_fit_g()` in `crossed_theory.R`). One normal per
  compared group misses Δ by at most 7e-4 logits when the DIF groups differ
  in mean by 0.5 (step 1), so a four-cell latent model is not needed.
- WLE mean: WLE by DIF group, mean by compared group.
- Sum score: under split, the DIF focal persons' raw scores are equated to
  the reference items as now, then averaged by compared group.
- Impact = Δ_keep − Δ_split, as now. SE by the delta method on the split
  model's parameters (the shift enters with weight `dshift`, which is
  about proportional to the difference in shares), plus the latent moments.
  To be checked: how the current SE treats the sampling part when the keep
  and split estimates use the same persons.

### Checks before release

1. `compare_var` identical to `dif_var` reproduces the current output exactly
   (test).
2. Population check: the function on large expected-count-like datasets
   against `crossed_theory.R` values.
3. Simulation like Study 2 for coverage of the impact interval with
   `compare_var` (ask before running). Cells: shares .5/.5, .3/.7, 0/1.

### Open questions for the user

1. Names: `compare_var` / `compare_reference`, or something else?
2. Rates per compared group: worth adding, or keep rates between DIF groups
   only?
3. ~~More than two compared groups?~~ Decided 2026-12-09 (user): two groups
   are sufficient.
4. Message when the shares are nearly equal: keep's bias then cancels at the
   group level, but not for persons. Should the output say so, or only the
   docs?

### Decisions 2026-12-09 (user)

- Two compared groups only.
- Estimators: option 2. New argument, e.g. `estimators = c("sum", "wle")` by
  default, `"latent"` optional; sum score first. The latent distribution is
  still estimated (local-bias range, rates, projection, settings). The
  chapter keeps all three estimators.
- No NEWS bullets: `RMdifImpact()` is in no release yet.
- jamovi has no RMdifImpact analysis. Its plan
  (`easyRasch2jmv/dev/PLAN-easyRasch2-next-release.md`, section B3, and the
  2026-11-19 update) quotes the signature and "latent mean, WLE mean, sum
  score": update it once the function changes are made (ask first, package
  boundary).

## Step 4: coverage of the compare_var intervals (user yes 2026-12-09)

Script `crossed_sim.R`. Each replication runs `.dimp_estimate()` (the code
`RMdifImpact()` runs) on simulated data with `cmp` = the A/B groups, a
sum-score cut (round E(raw | θ = 0.5)) and a target population (n = 1000
per compared group, shares of women .2/.8, or 0/1 in the 0/1 design, since
the package cannot project to an empty cell).

Targets at the true parameters: impact and projection from
`.dimp_project_mix()` with the true cell moments (sample sizes and shares,
or the target's), so they use the package's own definitions of keep and the
three estimators. Rates: the fitted rule (rebuilt from the reported lowest
raw scores) under the true item parameters and cells, share-weighted per
compared group, as in step 3c.

Grid (48 cells): dich/poly (4 cat.), k = 5, 20, one central item, d = 1,
gamma = 0, −0.5, mu_B = 0.5, n = 200, 500 per compared group,
(p_A, p_B) = (.5, .5), (.3, .7), (0, 1). 500 replications.

Smoke 2026-12-09 (container, 4 cells, 8 replications): runs without errors
or warnings, mean errors near zero. One replication takes about 1 s at
k = 5, 4 s (k = 20 dich) and 14 s (k = 20 poly), so the full run is about
2 to 3.5 h on 10 cores. Coverage cannot be judged from 8 replications.

Host command:

    LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript \
      dev/dif_impact_crossed/crossed_sim.R --cores=10 \
      > dev/dif_impact_crossed/crossed_sim.log 2>&1 &

Output: `crossed_sim.rds` (summary per cell, tracked) + dated copy,
`crossed_sim_cells/` (per replication, ignored).

### Results (host run 2026-12-10, 8 cores, 3.4 h, 500 replications per cell)

Ran on the code after the /code-review fixes (DC1-DC5). 7 of 24000
replications stopped with the DC1 cell error ("latent distribution of
`dif_var` = ... with `compare_var` = ... could not be estimated"), all in
dich, k = 5, n = 200 cells (60 or 100 persons per cell), at most 3 of 500 per
cell. No warnings. All population targets converged. Mean errors are small
against the SD of the errors everywhere.

Ranges over cells of SE ratio (mean SE / SD of errors) and 95% coverage:

| Quantity | Shares | SE ratio | Coverage |
|---|---|---|---|
| impact, all three | 0/1 | 0.89 to 1.06 | .92 to .97 |
| impact, sum | .3/.7 | 0.90 to 1.06 | .92 to .96 |
| impact, WLE, latent | .3/.7 | 0.85 to 1.05 | .90 to .96 |
| impact, sum | .5/.5 | 0.21 to 0.65 | .31 to .78 |
| impact, WLE | .5/.5 | 0.32 to 1.05 | .47 to .95 |
| impact, latent | .5/.5 | 0.36 to 1.35 | .51 to .98 |
| projection (target .2/.8), all | all | 0.85 to 1.11 | .90 to .97 |
| rates (sample and target, all) | all | 0.90 to 1.11 | .918 to .974 |

The 0/1 design (compared groups = DIF groups) matches Study 2. The rates
hold in every design. The impact interval fails at equal shares: the
delta method uses the shifts only (Vd), and with equal shares the impact
hardly depends on the shift, so its SE goes towards zero while the
estimate still varies. The impact there is small (SD of errors below 0.016
raw points and 0.007 logits), but the interval claims a precision it does
not have. The lower ratios for the WLE and latent mean at .3/.7 with
4 categories (0.85 to 0.90) point to the same omission.

Candidate missing parts (not yet measured):
1. Person sampling given the parameters: for the sum and WLE mean, the
   impact is a difference of compared-group means of
   D_i = score_keep(r_i) - score_split(r_i, g_i), with variance
   sum over cells of w_c^2 var_c(D) / n_c (shares fixed by the design).
   In the DIF-group design this term is small next to the shift term.
2. The other item parameters: Gi over all split-model parameters with the
   full V, instead of the shifts with Vd.
The projection has no person sampling, but at equal target shares the same
cancellation would leave only the item parameters and the cell moments,
which its SE also leaves out. Not tested (target shares here .2/.8).

### Step 4b: diagnostic of the impact SE (2026-12-10, user yes)

Script `crossed_diag.R` (container, 4 cores, 14 min): k = 5, dich and poly,
gamma = 0, n = 500 per compared group, shares .5/.5, .3/.7, 0/1,
200 replications per cell. Per replication the package SE (shifts only),
se_person (closed form, sum and WLE), se_full (all split parameters, keep
held fixed) and the impact at the true parameters on the same sample
(oracle, its SD = the person-sampling part).

Findings (SE ratio = mean SE / SD of errors, coverage of 95% intervals):
- se_person matches the oracle SD in every cell (sum: .00327 vs .00321 up
  to .00867 vs .00834), so the formula is right.
- Sum score: shifts + person gives ratios 0.94 to 1.04 and coverage .945 to
  .975 in all six cells (equal shares: 0.97 and 1.04, coverage .95 and .96,
  from 0.21 and 0.22 now). Person sampling is the whole missing part.
- WLE mean: shifts + person fixes dichotomous items (0.95 to 0.99), but
  4 categories stay low at .3/.7 (0.81, coverage .875) and .5/.5 (0.83,
  .885). The rest is the other item parameters.
- se_full is wrong as built: 2.5 to 3.6 times too large at equal shares,
  because the keep parameters come from the same data and their errors
  cancel against the split side's. The item-parameter part needs keep
  written as a function of the split parameters.
- Latent mean: shifts only gives 0.39 (poly, .5/.5) and 0.78 (poly, .3/.7),
  no person formula.
- 0/1 control: all variants 0.93 to 1.05, the person part is small there
  (about 1/10 of the SD), so adding it changes little.

Candidate fix (user yes 2026-12-10: 1 now, 2 as the next step):
1. Add the person part for the sum score and WLE mean (closed form, cheap).
   Also applies without compare_var, where it is small.
2. For the item parameters, write the impact as a function of the split
   parameters with keep as the pooled CML the split model implies at the
   sample design (as `.dimp_project_mix()` does at the sample sizes and
   shares), and use the full V and the cell-moment V. This could also be
   the route for the latent mean (projection-style impact plus its
   person part) and for the projection's SE.

### Step 4c: fix 1 implemented (2026-12-10)

`.dimp_person_se()` (utils-dif-impact.R) computes the person part from the
raw-score distributions per cell: sum over cells of
w^2 var_cell(D) / (n_cell - 1), D = score_keep - score_split by raw score
and DIF group. `.dimp_estimate()` adds it in quadrature to the shift SE of
the WLE mean and sum score, with and without compare_var (without it the
cells are the two DIF groups with weight 1). The latent mean, per-item
impacts and projection are unchanged.
- Smoke check (3 reps per diag cell): the package SE now equals
  sqrt(shift^2 + se_person^2) of the diagnostic.
- Test "the impact SE includes person sampling" pins the helper against
  per-person cell variances (stats::var) at equal shares.
- Help page, Intervals: person part described, compare_var coverage
  results summarised (sim + diag), remaining gaps named (poly WLE about
  .89, latent about .57 at equal shares).
- The coverage sim was not rerun. The book chapter still says the
  compare_var intervals are unchecked (user's .qmd, not edited).

### Step 4d: diagnostic of fix 2, influence-function SE (2026-12-10)

Script `crossed_diag2.R` (container, 4 cores, 24 min), same cells and
samples as step 4b, 200 replications per cell. The impact is
F(theta_k, theta_s, p) with keep (pooled CML) and split (shift CML)
parameters and the four cells' raw-score distributions. Per person:
L_i = J_k IF_k,i + J_s IF_s,i + dF/dp_c[r_i] / n_c, IF = -V x the person's
CML score (category indicators minus their expectation given the raw
score, from the ESF derivatives), J numerical with p fixed, dF/dp closed
form (WLE, sum) or by the implicit function theorem on the mixture MML
(latent). Var = sum over cells of n_c/(n_c - 1) x within-cell sum of
squared deviations. The keep/split cancellation is in it, since both IFs
come from the same persons.

Results, SE ratio (mean SE / SD of errors) and coverage, package (after
fix 1) vs influence function:

| Cell | Estimator | Package | IF | Coverage pkg | Coverage IF |
|---|---|---|---|---|---|
| poly .5/.5 | latent | 0.39 | 1.08 | .565 | .945 |
| poly .3/.7 | latent | 0.78 | 0.93 | .875 | .930 |
| poly .5/.5 | WLE | 0.83 | 1.07 | .885 | .950 |
| poly .3/.7 | WLE | 0.81 | 0.93 | .875 | .930 |
| all 18 cells | all | 0.39 to 1.04 | 0.93 to 1.08 | .565 to .975 | .915 to .970 |

- The package sum-score SE (shifts + person) gives 0.97 to 1.04, which
  confirms fix 1 in the package code (these runs used it).
- The IF SE reproduces the person part when the parameter parts are
  dropped (se_p_only), and the per-person CML scores sum to the gradient.
- 0/1 control: IF 0.95 to 1.03, as good as the shift delta method.

Implemented after the user's yes (step 4e). Was open: replace the shift delta method of
the impact by the IF SE for all three estimators, with and without
compare_var. Cost per call: about 2 x np compare fits (as the rates loop).
The projected impact and per-item impacts would need the same treatment
(not yet derived for the projection, whose target is a population).

### Step 4e: fix 2 implemented (user yes 2026-12-10)

- `.dimp_estimate()`: the impact SE is now the influence-function SE for
  all three estimators, with and without compare_var (without it the
  cells are the two DIF groups). It replaces the shift delta method and
  fix 1's `.dimp_person_se()` (removed; the IF contains the person part).
  Keep parameters: `coef(pooled)` in the shift parametrisation (refit with
  `.dimp_fit()` if the length differs), V_k from `optimHess`.
- New helpers in utils-dif-impact.R: `.dimp_cml_scores()` (per-person CML
  scores), `.dimp_mml_negll_r()`, `.dimp_ddelta_dp()`,
  `.dimp_delta_lin_setup()` / `.dimp_delta_lin()`, `.dimp_impact_se_if()`.
- Speed: J_k and J_s first solved every perturbed Delta afresh (WLE
  bisection, equating, MML refits): 29 s per call at 20 four-category
  items, 1000 persons. `.dimp_delta_lin()` takes one Newton step from the
  fitted solutions instead (exact to first order): 4 s (6 s with
  compare_var, 8 s with a cut). SEs agree with the diagnostic's exact
  version to 1e-6 (sum, WLE) and 0.5% (latent).
- Tests: the person-sampling test now checks the package SE against the
  person part computed per person, the CML scores against the gradient
  and the keep parametrisation against `thr_keep`. All tests pass.
- Help page, Intervals: describes the IF SE and the diag result (.92 to
  .97 for all estimators, 5 items, 500 per compared group). The earlier
  coverage figures for the default design (Studies 1 and 2) were for the
  shift delta method of the impact. The 0/1 cells of the rerun cover that
  design.
- Not changed: per-item impact SEs, local bias, projection SE (shifts
  only). The projection at equal target shares is the next question.

Rerun: `crossed_sim2.R` (host), as `crossed_sim.R` but the .5/.5 designs
project to target shares .5/.5 (the .3/.7 designs keep .2/.8), output
stem crossed_sim2. Test lengths changed by the user (20 four-category
items unrealistic): 5 and 10 four-category items (as Studies 1 and 2),
10 and 20 dichotomous items; 5 dichotomous items dropped too (the
coarsest case, and the only one with failed fits in step 4). Still 48
cells. In both runs, so comparable with step 4: poly 5 and dich 20 (different
seeds, since seeds follow the cell index). Smoke (4 cells, 8 reps) ran without errors. The
projected sum-score impact at equal target shares already looks too
narrow there (SE ratio 0.30 and 0.52 at 8 reps, not interpretable yet).

### Step 4f: per-item and projection SEs after the batch 2 review (2026-12-10)

Code review (dev/code-review/uncommitted-2026-12/batch2-dif-impact.md):
DS1 the per-item impact SE was still the shift-only form; DS2 the
projection SE varied the shifts only. Both fixed (user yes 2026-12-10):
per-item SE from influence values (keep-q refit in place of the pooled
fit), projection SE by the delta method on all split parameters plus the
data-based moments (DIF groups' moments at their defaults, or the cells'
moments with compare_var), with the moments following the item
parameters.

`crossed_sim3.R` (host) replaces `crossed_sim2.R`, which tested the
projection SE that DS2 replaced. It is the same as sim2 (grid, targets,
equal-share designs projecting to equal shares), but with two DIF items:
the central item d = 1, and the item nearest to location 1 with d2 = 0.6.
It adds per-item rows (`item_central`, `item_second`). Their targets come
from the keep-q shift CML fitted to the population statistics at the
sample design, minus split. Seeds 20261210 + cell.

Smoke (container, 4 cells, 8 reps, 1.2 min): no errors, no warnings,
truths converge, biases small against the SD of the errors. One
replication takes about 6 to 12 s in the small cells, 24 s for
poly 10 at n = 500 (projection 62%) and 19 s for dich 20 at n = 500.
Estimated full run: roughly 6 to 9 h on 10 host cores.

Host command:

    LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript \
      dev/dif_impact_crossed/crossed_sim3.R --cores=10 \
      > dev/dif_impact_crossed/crossed_sim3.log 2>&1 &

Output: `crossed_sim3.rds` (summary, tracked) + dated copy,
`crossed_sim3_cells/` (ignored). After the run: update the help page's
Intervals paragraph (it now says the new forms are unchecked).

### Results (host run 2026-12-11, 8 cores, 10.3 h, 500 replications per cell)

48 cells, no errors, no warnings, all truths converged. SE ratio = mean SE
/ SD of errors; coverage of 95% intervals. Ranges over the 8 cells of
each item type x share design (k, n, gamma):

| Quantity | SE ratio | Coverage | Lowest cells |
|---|---|---|---|
| Impact (all estimators) | 0.95 to 1.08 | .928 to .976 | poly .5/.5 |
| Projection | 0.95 to 1.08 | .926 to .978 | poly .5/.5, latent and WLE |
| Per-item, central item | 0.93 to 1.08 | .912 to .972 | .5/.5, n = 200 |
| Per-item, second item | 0.93 to 1.07 | .890 to .978 | .5/.5, n = 200 |
| Rates, keep and split | 0.90 to 1.09 | .916 to .972 | |

- Equal shares, the failure of step 4, now hold for every estimator
  (impact .928 to .970, projection at equal target shares .926 to .962).
- 30 of 576 impact, projection and per-item rows are below .925, all but
  a few per-item rows at equal shares with n = 200. Their SE ratios are
  0.93 to 1.03, so the SE has the right size and the shortfall comes from
  heavier tails of the errors near a true value of about zero.
- Bias up to 0.22 SD of the errors (latent and WLE, poly, .5/.5), mostly
  below 0.15.
- Rates keep - split, all replications: SE ratios down to 0.01 in some
  cells but coverage .982 to 1. With two DIF items the rule differs in a
  few replications (2.8% in cell 1), so the difference is exactly 0 in
  most and jumps in the rest. The SE describes the jump size, not the mix.
  Step 4 had no such rows (one DIF item, the rule never differed there).
  Where the rule differs, with 50 or more replications: .924 to .966,
  ratios 0.82 to 1.06. The 86 rows outside .90 coverage or 0.8 to 1.25
  ratio there have 2 to 50 replications (.85 to .88 at 26 to 50).

Docs updated 2026-12-11 (user yes): help page Intervals paragraph,
dev/dif_impact.qmd Study 4 (first run, diagnosis, influence values, final
run, fig-s4-coverage, tbl-s4-diag, tbl-s4-final, Implications 1/7/8,
Limitations, Run notes), rasch_book chapter Study 4 (final run only:
fig-dimp-s4-coverage, tbl-dimp-s4, estimation section, summary, items 1/7/9,
Not covered, Reproduction), with scripts/dif-impact/crossed_coverage.R (=
crossed_sim3.R adapted to the book) and results/dif-impact/crossed_coverage.rds
(= crossed_sim3.rds).

## Log

- 2026-12-09: plan, script, smoke test.
- 2026-12-09: full run on the host, results checked (above).
- 2026-12-09: book paragraph + appendix table (step 2), design sketch (step 3).
- 2026-12-09: user answers: caption length ok; rates per compared group yes;
  equal-shares note in caption and help page.
- 2026-12-09: implemented (uncommitted). `RMdifImpact()` gains `compare_var`,
  `compare_reference`, `estimators` (default sum, wle; order sum, wle,
  latent). New internals in `R/utils-dif-impact.R`: `.dimp_mml_fit_mix()`,
  `.dimp_compare_mix()`, `.dimp_project_mix()`, `.dimp_rates_compare()`.
  Rates table has a `By` column; with compare_var + target the target rates
  are for the compared groups only (DIF-group target distribution not
  defined). Target with compare_var takes `n` and `share`, cell latent
  distributions estimated per cell (MML, split model). Settings: Comparison
  is now the compared groups; new Compare_*, Share_focal_in_compare_*,
  Estimators, Target_share_*, n_compare_<group>. Cells need >= 2 or 0
  respondents. compare_var = dif_var reproduces the default (test).
  Tests: test-dif_impact.R all pass. Docs regenerated (only RMdifImpact.Rd
  changed). Vignette .Rmd.orig prose switched to the WLE row (not
  re-knitted). Book: chapter section "RMdifImpact()" items 5, 8, 9 and the
  Not covered sentence. Open: simulation check of compare_var intervals
  (ask first), vignette re-knit, jamovi plan B3 (ask first), /code-review.
- 2026-12-09: user: yes to the coverage simulation (step 4), re-knit the
  vignette now, update the jamovi plan B3; /code-review in a separate
  session. `crossed_sim.R` written, smoke test passed, handed to the host.
- 2026-12-09: vignette re-knitted in the container (text only: RMdifImpact
  tables now sum + WLE, prose numbers checked against them; other caption
  and p-value changes come from earlier uncommitted package edits). The
  figures came out with container fonts and were restored to the committed
  versions. jamovi plan B3 updated (signature, changes, decisions B3-e
  compare_var in the UI, B3-f estimators in the UI).
- 2026-12-10: step 4 results checked (above). Rates and the 0/1 and .3/.7
  designs hold; the impact interval is too narrow at equal shares. Proposed
  diagnostic before any fix (ask first).
- 2026-12-10: step 4b diagnostic run and checked (above). Fix options to the user.
- 2026-12-10: fix 1 (person part) implemented, tests pass, help page updated (step 4c).
- 2026-12-10: step 4d diagnostic (IF SE) run and checked: 0.93 to 1.08 in all cells.
- 2026-12-10: fix 2 (IF SE) implemented, tests pass, crossed_sim2.R written and smoke-tested (step 4e). Host run pending.
- 2026-12-10: crossed_sim2.R grid changed to poly 5/10, dich 10/20 (user), smoke-tested.
- 2026-12-10: batch 2 review fixes DS1/DS2 (per-item IF SE, full projection SE); crossed_sim3.R written and smoke-tested (step 4f), replaces crossed_sim2.R. Host run pending.
- 2026-12-11: crossed_sim3 host run checked (step 4f results). All intervals hold; help page update pending.
- 2026-12-11: help page, dev qmd and book chapter updated with Study 4 (above). Renders by the user.
- 2026-12-11: book reruns prepared for the new SEs (user yes): scripts/dif-impact/dif_impact_sim_v2.R + dif_impact_sim_analysis_v2.R (Study 2, impact SE from the package, 6-8 h) and dif_impact_ext_sim_3d.R (Study 3 per-item and projection SEs from the package, about 1 h). Run 3c records rates only and needs no rerun. Both smoke-tested; host runs pending.
- 2026-12-12: Study 2 v2 done on the host (12.7 h, 1000 reps, no errors, no missing SEs). Oracle sets: coverage of the influence-value impact SE .932-.963 on DIF data (shift-only SE in the same reps .906 min), .935-.964 on null data; SE ratio .95-1.05; 800/200 min .936, opposite-direction min .936. New SE / old 1.04 median (up to 1.15) on DIF data. Flagged sets as in v1 (DIF data min .174 where items are missed; null data ~.23 from selecting false flags, about 49 reps per cell). v1 and v2 data are not identical (per-worker streams), noted in the v2 header. Run 3d at 36/42 cells after 3 h (about 7 min per cell, not the 1 h total I estimated).
- 2026-12-12 correction: v2 ran on 6 workers (user), which explains the data difference from v1 (10 workers, per-worker streams) and the run time (about 7.5 h on 10). v2 header updated.
- 2026-12-12: run 3d is on 10 workers (user): about 7 min per cell, about 5 h in all. My 1 h estimate, scaled from the 8-replication smoke test, was too low by about 5x.
- 2026-12-12: run 3d done (3.7 h, 10 workers, 500 reps x 42 cells, 1.4.0.9017, no errors or warnings). Coverage of the package SEs: sample impact .922-.970, per-item impacts .916-.966 (median .952), projected impact .920-.970, bias_in_se .918-.972; SE ratio (mean SE / empirical SD) .92-1.09. Earlier SEs on the same cells: projection (first run, shifts only) .910-.960, ratio .87-1.03; per-item (3b, ratio SE) .912-, median .948. Lowest new values in poly k=5 one near_cut d=0.8 800/200 (projection .918-.924, ratio .92-.94) and the two_same k=10 per-item sum impact (.916). Opposite-direction items: per-item min .924. Copied to dev (user yes): dev/dif_impact_sim_v2.R, dev/dif_impact_sim_analysis_v2.R, dev/dif_impact_ext_sim_3d.R (dev paths, load_all via dif_impact_theory.R), dev/dif_impact_sim/sim2_results_slim.rds + run_v2.log, dev/dif_impact_ext_sim/ext3d_results.rds + run_3d.log; .gitignore exception for ext3d_results*.rds. Pending: dev qmd section, book Studies 2/3, Intervals help paragraph.
- 2026-12-12: write-ups done (user yes x3). dev/dif_impact.qmd: new Study 5 (Studies 2 and 3 with the present SEs, fig-s5-coverage, tbl-s5), Implications 1 and 7, Limitations, Run notes (Study 2 streams are per worker, not per replication: corrected). Book chapter: Study 2 reads sim2_results_slim.rds, Study 3 per-item/projection read ext3d_results.rds, shift-only SE text removed, null-flag sentence now gives the range (.47-.88, was 'most'), reproduction bullets, status line. Help Intervals paragraph rewritten from all studies; man/RMdifImpact.Rd regenerated (roxygenise also regenerated 34 other Rd files from the uncommitted @examplesIf work in R/, version 1.4.0.9018). analysis_v2 now also writes se_ratio_shift, mean_se_shift, pkg_errors, max_diff_pipeline (max 1.2e-11). Both docs knit-checked in the container; host renders pending.
- 2026-12-12: impact-table caption of RMdifImpact() said "CI by the delta method"; now "CI from per-person influence values (Intervals in ?RMdifImpact)" (user yes). test-dif_impact.R passes. DIF vignette re-precompiled in the container: only the two impact captions changed (numbers already from the new SEs); figures restored from HEAD (container fonts).
