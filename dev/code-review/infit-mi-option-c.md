# Code review: infit MI Option C (uncommitted, after b9fe6f8)

Date: 2026-12-04. Level: medium. Scope: the uncommitted working tree, mainly
`R/infit_cutoff_mi.R` and `R/conditional_infit_mi.R` (Option C null for
RMitemInfitCutoffMI() / RMitemInfitMI()), with tests, NEWS and vignette.

IM2 and IM3 were spot-checked against the code before logging: the
replicate calls `set.seed(seed)` at line 441 and passes the same `seed` to
`mice()` at line 505; easyRasch2jmv `R/iteminfitmi.b.R:196` builds the mids
with `mice::as.mids()`.

## Findings

| ID | Severity | File | Finding | Status |
|----|----------|------|---------|--------|
| IM1 | important | R/infit_cutoff_mi.R:277 | `mice_args` copies only m, method, predictorMatrix, visitSequence, blocks, post, maxit. `formulas`, `blots`, `ignore` and `...` arguments (`donors`, `ridge`, `matchtype`, `remove.collinear`) are dropped, so the null can re-impute with different settings than the analysed imputation, contrary to the help. | fixed 2026-12-04: `.mi_mice_settings()` copies formulas (formula calls), blots, ignore and extra call arguments, evaluated in the caller (error if not evaluable). Tested. |
| IM2 | important | R/infit_cutoff_mi.R:505 | `mice()` gets the same `seed` that `set.seed()` used at the top of the replicate, so it restarts the stream and reuses the uniforms that drew the generating model, thetas and responses. Fix: draw a separate mice seed from the stream, or omit `seed`. | fixed 2026-12-04: separate `mice_seed` drawn from the replicate stream. Values change, so Stage 4 no longer applies verbatim. impl_check.R: package = patched Stage 4 (diff 0), differs from Stage 4 as run. Stage 4b recalibration (`dev/infit_mi/stage4b_recal.R`, 300 reps): FWER infit 4.7%, outfit 4.3%. Closed. |
| IM3 | important | R/infit_cutoff_mi.R:214 | New iteration = 0 guard rejects mids from `mice::as.mids()`, which is how easyRasch2jmv strips auxiliary variables (`iteminfitmi.b.R:196`). The jmv module would always fail. jmv follow-up (jamovi auxVars are to be removed anyway); must be resolved before the pinned SHA is bumped. | by design, no package change: as.mids objects are invalid for Option C. jmv must drop auxVars and the as.mids round trip before the SHA bump. |
| IM4 | important | R/conditional_infit_mi.R:323 | RMitemInfitMI() checks only item names and n against `cutoff`, not `m`, `maxit` or imputation method. A null from a different mids is accepted silently. | fixed 2026-12-04: cutoff stores `n_missing`, `.mi_check_cutoff_match()` warns on m, iterations, method or missing-count mismatch. Tested. |
| IM5 | nit | R/conditional_infit_mi.R:316 | Low-iteration notice blames unused response categories; in the MI pipeline iterations also fail in `mice()` or with < 2 fitted imputations (`cutoff$failures`). | fixed 2026-12-04: `.mi_attrition_clause()` names validation, mice and fit failures in captions. Tested. |
| IM6 | nit | R/infit_cutoff_mi.R:477 | Dichotomous validation requires >= 8 ones per item but not >= 8 zeros, and does not check categories after masking. Such cases are counted as `fit` failures, not `validation`. | documented 2026-12-04: `failures` help says `fit` includes imputed datasets lacking a category. Validation unchanged, as Stage 4 ran it. |
