# Batch 1: shared helpers (uncommitted diff)

Files: R/utils-multiplicity.R, R/zzz_reproducibility.R (new). Reviewed with
`/code-review high` on 2026-12-10, against `git diff HEAD` (so the review
covered the uncommitted diff, which settles the open question in PLAN.md).
All six fixed 2026-12-10 (B1-2 with option b, observed-p ranges); see Fixes at the end.

Verified correct by the reviewer: the SE arithmetic and the ±2 SE ranges at
p = .05; the Johansson (2026) figures, checked against the rendered
index.pdf; the scope of Dufour (2006) Section 3; the regenerated Rd; callers
of the changed helpers; no test asserts the old wording.

| # | File:line | Finding | Severity | Status |
|---|---|---|---|---|
| B1-1 | utils-multiplicity.R:520, :552 | `?easyRasch2-reproducibility` is parsed as `?(easyRasch2 - reproducibility)` and opens the Arithmetic help page | important | confirmed in main session (Rscript); fixed |
| B1-2 | zzz_reproducibility.R:88-98 | The floor sentence contradicts the table (1/101 = .0099 lies in .006-.094). The table centres ±2 SE(p = .05) on alpha, which describes where an observed p falls when the true p is .05, not which observed p can change | important | confirmed in main session; fixed |
| B1-3 | zzz_reproducibility.R:100 | The table and the floor 1/(B+1) do not apply to the equal-tailed restscore p (2·min tail, floor 2/(B+1), SE about 1.4x), yet the restscore functions are listed | nit | from review, not re-run; fixed |
| B1-4 | zzz_reproducibility.R:100 | "The flag is on the corrected p-value" is wrong under `correction = "none"` | nit | confirmed (reading); fixed |
| B1-5 | zzz_reproducibility.R:112 | Johansson (2026) misfit figures hold at the anchored misfit level (rho = .85) only, and the unstable-item rates are lower bounds from 25 seeds | nit | from review, not re-checked against the paper; fixed |
| B1-6 | utils-multiplicity.R:519 | Under fdr_bh/fdr_by the notice still says "close to the alpha level" and points to a page that says the table does not apply to FDR | nit | confirmed (reading); fixed |

## Important

**B1-1.** `as.list(quote(?easyRasch2-reproducibility))` gives `` `?` `` and
`easyRasch2 - reproducibility`. Fix: ``?`easyRasch2-reproducibility` `` in the
notice and the internal docstring, or `help("easyRasch2-reproducibility",
package = "easyRasch2")`.

**B1-2.** Ranges recomputed in the main session. Table style is alpha ± 2
SE(.05); observed-p style solves p̂ ± 2 SE(p̂) = .05:

| B | Table now | Observed p whose ±2 SE reaches .05 | Floor 1/(B+1) |
|---:|---|---|---:|
| 100 | .006-.094 | .021-.113 | .0099 |
| 400 | .028-.072 | .032-.077 | .0025 |
| 1000 | .036-.064 | .038-.066 | .0010 |
| 2000 | .040-.060 | .041-.061 | .0005 |

Two possible fixes: (a) relabel the table as "where a p-value whose true
value is .05 lands" and drop or qualify the floor sentence; (b) switch to the
observed-p ranges, which are asymmetric, and keep the floor sentence. Note
that "the same decision under any seed" is only true in probability even at
the floor: at B = 100, 0 exceedances is compatible with a true p of about
.03.

## Nits

**B1-3.** Either add one sentence (split two-tailed restscore p: range about
1.4 times wider, floor 2/(B+1)) or remove RMitemRestscoreBoot and
RMitemRestscoreCutoff from the functions the table covers.

**B1-4.** "The flag is on the corrected p-value (the uncorrected one under
`correction = "none"`)."

**B1-5.** Write "at the anchored misfit level of Johansson (2026)" and add
that disagreement depends on how many items sit near the threshold.

**B1-6.** Use an FDR-specific sentence in `.seed_flag_sentence()`, or drop
the "close to alpha" clause and the help pointer when the correction is fdr_*.

## Fixes (2026-12-10, approved by the user)

- **B1-1:** the notice now says ?`easyRasch2-reproducibility`; the internal
  docstring too. NEWS.md (1.4.0 section) still has the unquoted form and was
  left alone because that release is out.
- **B1-2:** table switched to the observed-p ranges (column "Observed
  p-values whose flag can change"), with a sentence on why they are not
  symmetric. Floor sentence kept but softened to "very unlikely to give a
  different decision".
- **B1-3:** new paragraph for the equal-tailed restscore p: floor 2/(B+1), SE
  about 1.4x, ranges .027-.092 at 400 and .034-.074 at 1000 (same
  observed-p method, SE = sqrt(2p(1 - p/2)/B)).
- **B1-4:** "(the uncorrected one under `correction = "none"`)".
- **B1-5:** "At the paper's anchored level of misfit"; 25 seeds per dataset,
  so lower bounds; disagreement grows with the number of items near alpha.
  The 25-seed design was checked against `_appendix.qmd` (MCSE table).
- **B1-6:** `.seed_flag_sentence()` has an FDR branch: flags depend on all
  p-values and can change even when a p-value is not close to alpha. The
  help page's FDR sentence says the same.

Rd regenerated (only easyRasch2-reproducibility.Rd changed). Tests run, all
pass: infit-flagging-defaults, locdep-flagging-defaults,
dif-flagging-defaults, infit_pvalue, item_cat_fit, item_sx2, cfa_cutoff,
partgam_ld, partgam_dif. Full suite not run (needs approval, per PLAN.md).
