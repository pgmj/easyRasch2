# One-factor CFA fit and loadings against a simulated reference

Fits a one-factor CFA for ordinal items to `data` and compares its fit
indices and the standardized loading of each item with the simulations
from
[`RMdimCFACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFACutoff.md).
Returns two tables, fit indices and loadings, each with the observed
value, the simulated reference and a flag.

## Usage

``` r
RMdimCFA(
  data,
  cutoff,
  p_value = FALSE,
  correction = c("fwer", "fdr_bh", "fdr_by", "none"),
  alpha = 0.05,
  output = c("kable", "dataframe")
)
```

## Arguments

- data:

  A data.frame or matrix of item responses, items scored from 0, the
  same items as in the simulation. Only complete cases are used.

- cutoff:

  The result of
  [`RMdimCFACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFACutoff.md).
  Required, since the observed fit indices cannot be judged without it.

- p_value:

  Logical. Add bootstrap p-values from the simulations and flag on them
  instead of on the percentile cutoffs. The p-values are one-sided in
  the unfavourable direction for the fit indices (CFI low, RMSEA and
  SRMR high) and two-sided for the loadings. The fit indices and the
  loadings are corrected as two separate families. Default `FALSE`,
  which flags at the `percentile` cutoffs of
  [`RMdimCFACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFACutoff.md)
  (99 by default). This differs from
  [`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md),
  [`RMitemRestscore()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemrestscore.md)
  and
  [`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md),
  which use p-values whenever they get the full cutoff object. Here the
  percentile is chosen when the simulations are run, and the default
  keeps it as the decision rule.

- correction:

  Character. Correction of the p-values: `"fwer"` (default,
  Westfall-Young step-down), `"fdr_bh"` (Benjamini-Hochberg), `"fdr_by"`
  (Benjamini-Yekutieli) or `"none"`. Used only with `p_value = TRUE`.

- alpha:

  Numeric in (0, 1). A comparison is flagged when its corrected p-value
  is below `alpha`. Default `0.05`. Used only with `p_value = TRUE`.

- output:

  Character. `"kable"` (default) returns each table as a
  [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html),
  `"dataframe"` as a data.frame.

## Value

A named list with `fit` and `loadings`, each a `knitr_kable` or a
data.frame by `output`:

- `fit`:

  CFI, RMSEA and SRMR with the columns `Index`, `Observed`, `Cutoff`,
  `Direction` and `Flagged` (one-sided, in the unfavourable direction).
  With `p_value = TRUE`, also `p` and `padj`, and `Flagged` marks
  `padj < alpha`. `Flagged` is logical. An index lavaan could not
  compute for `data` has `Observed = NA` and `Flagged = NA` (shown as
  "not tested" in the kable).

- `loadings`:

  One row per item with the columns `Item`, `Observed`, `Expected_low`,
  `Expected_high` and `Flagged` (`"below"`, `"above"` or `""`). With
  `p_value = TRUE`, also `p_loading` and `padj_loading`, and `Flagged`
  marks `padj_loading < alpha`, with the direction from the deviation
  from the simulated mean.

## Details

**Bootstrap p-values.** The statistic for each comparison is the
deviation from the mean of the observed and simulated values together,
divided by their SD. The uncorrected p is `(1 + count) / (B + 1)` for B
simulated datasets, so it can be no smaller than `1 / (B + 1)`.
`correction = "fwer"` uses the Westfall-Young step-down on the
studentised maximum, which uses the dependence between the statistics
(Westfall & Young, 1993; Ferreira, 2024). It controls the family-wise
error rate at any number of iterations, but with few simulations a flag
whose corrected p-value is close to the alpha level may change with the
seed (see
[easyRasch2-reproducibility](https://pgmj.github.io/easyRasch2/dev/reference/easyRasch2-reproducibility.md)).
Use 1000 to 2000 `iterations` in
[`RMdimCFACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFACutoff.md)
for a final analysis. Below 400 a message says so once per session for
each correction, and below 1000 the table captions note it. The p-values
depend on the model and the sample size, and are reported with the
simulated ranges, not instead of them.

## Multiple comparisons

The uncorrected p-value controls the error rate of a single comparison.
For one item (or item pair) chosen in advance it is the relevant value.
Flagging whichever of k comparisons fall below `alpha` tests k
hypotheses at once, and the chance of at least one false flag rises to
about \\1 - (1 - \alpha)^k\\, for example 34% for k = 8 at
`alpha = 0.05`, even when every uncorrected p-value is calibrated. The
corrected p-value controls this. `correction = "fwer"` bounds the
probability of any false flag (strict, less power), and `"fdr_bh"` and
`"fdr_by"` bound the expected share of false flags among those raised.
Use the uncorrected p-value for a single comparison chosen in advance,
and a corrected one when screening the whole table, which is the usual
case.

## References

Ferreira, J. A. (2024). Methods of testing a 'small' or 'moderate'
number of hypotheses simultaneously. *Journal of Statistical Theory and
Practice, 19*(1), 6.
[doi:10.1007/s42519-024-00412-4](https://doi.org/10.1007/s42519-024-00412-4)

Westfall, P. H., & Young, S. S. (1993). *Resampling-Based Multiple
Testing*. Wiley.

## See also

[`RMdimCFACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFACutoff.md)
for the simulations,
[`RMdimCFAPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFAPlot.md)
for the figures.

## Examples

``` r
# \donttest{
data(phq9)
items <- phq9[1:300, 1:5]  # 300 respondents, PHQ-9 items q1-q5 (0-3)
sim <- RMdimCFACutoff(items, iterations = 50,
                      parallel = FALSE, seed = 1)
tabs <- RMdimCFA(items, cutoff = sim)
tabs$fit
#> 
#> 
#> Table: Partial Credit Model posterior-predictive CFA fit-index check. Observed CFA fit (one-factor, lavaan WLSMV, ordered = TRUE) vs simulated null under PCM unidimensionality (50 iterations at n = 300 simulees). n = 300 respondents. Cutoffs one-sided at the 99th percentile; flagged when the observed value lies in the worst 1% of the null in the unfavourable direction.
#> 
#> |Index | Observed| Cutoff|Direction  |Flagged |
#> |:-----|--------:|------:|:----------|:-------|
#> |CFI   |   0.9671| 0.9911|< 1st pct  |TRUE    |
#> |RMSEA |   0.1910| 0.0771|> 99th pct |TRUE    |
#> |SRMR  |   0.0634| 0.0335|> 99th pct |TRUE    |
tabs$loadings
#> 
#> 
#> Table: Standardized factor loadings (one-factor, lavaan WLSMV) vs the simulated expected range under PCM unidimensionality (50 iterations at n = 300 simulees). n = 300 respondents. Expected range is the two-sided central 99% interval of the simulated loadings; Flagged = below / above that range.
#> 
#> |Item | Observed| Expected low| Expected high|Flagged |
#> |:----|--------:|------------:|-------------:|:-------|
#> |q1   |    0.822|        0.695|         0.840|        |
#> |q2   |    0.880|        0.680|         0.860|above   |
#> |q3   |    0.678|        0.715|         0.872|below   |
#> |q4   |    0.843|        0.672|         0.825|above   |
#> |q5   |    0.677|        0.668|         0.857|        |

# Bootstrap p-values with family-wise (Westfall-Young) correction
# (use iterations >= 1000 in real analyses for stable p-values)
RMdimCFA(items, cutoff = sim, p_value = TRUE)
#> Bootstrap p-values are based on 50 iterations, below the recommended 400.
#> ℹ The family-wise error rate is controlled at any number of iterations. With few iterations the p-values are imprecise. Flags for fit indices and loadings whose corrected p-value is close to the alpha level may change with the seed (see ?`easyRasch2-reproducibility`).
#> ℹ See Johansson (2026), doi:10.31234/osf.io/7pqz4_v2.
#> ℹ Raise `iterations` in RMdimCFACutoff().
#> This message is displayed once per session.
#> $fit
#> 
#> 
#> Table: Partial Credit Model posterior-predictive CFA fit-index check. Observed CFA fit (one-factor, lavaan WLSMV, ordered = TRUE) vs simulated null under PCM unidimensionality (50 iterations at n = 300 simulees). n = 300 respondents. Cutoffs shown at the 99th percentile for reference. One-sided bootstrap p-values in the unfavourable direction (CFI low; RMSEA/SRMR high); multiplicity correction: Westfall-Young step-down (FWER); flagged at padj < 0.05. p-values cannot be smaller than 1/(50+1) = 0.02. This is below the recommended 400. The family-wise error rate is controlled at any number of iterations. Flags for fit indices whose corrected p-value is close to the alpha level may change with the seed, so use 1000 to 2000 for a final analysis (Johansson, 2026).
#> 
#> |Index | Observed| Cutoff|Direction  |      p| p (adj)|Flagged |
#> |:-----|--------:|------:|:----------|------:|-------:|:-------|
#> |CFI   |   0.9671| 0.9911|< 1st pct  | 0.0196|  0.0196|TRUE    |
#> |RMSEA |   0.1910| 0.0771|> 99th pct | 0.0196|  0.0196|TRUE    |
#> |SRMR  |   0.0634| 0.0335|> 99th pct | 0.0196|  0.0196|TRUE    |
#> 
#> $loadings
#> 
#> 
#> Table: Standardized factor loadings (one-factor, lavaan WLSMV) vs the simulated expected range under PCM unidimensionality (50 iterations at n = 300 simulees). n = 300 respondents. Expected range shown for reference (two-sided central 99% interval). p/p (adj): two-sided bootstrap p-values; multiplicity correction: Westfall-Young step-down (FWER); flagged at padj < 0.05 (below / above = direction of the deviation). This is below the recommended 400. The family-wise error rate is controlled at any number of iterations. Flags for loadings whose corrected p-value is close to the alpha level may change with the seed, so use 1000 to 2000 for a final analysis (Johansson, 2026).
#> 
#> |Item | Observed| Expected low| Expected high|      p| p (adj)|Flagged |
#> |:----|--------:|------------:|-------------:|------:|-------:|:-------|
#> |q1   |    0.822|        0.695|         0.840| 0.1176|  0.1176|        |
#> |q2   |    0.880|        0.680|         0.860| 0.0196|  0.0588|        |
#> |q3   |    0.678|        0.715|         0.872| 0.0392|  0.0392|below   |
#> |q4   |    0.843|        0.672|         0.825| 0.0196|  0.0980|        |
#> |q5   |    0.677|        0.668|         0.857| 0.0588|  0.0980|        |
#> 
# }
```
