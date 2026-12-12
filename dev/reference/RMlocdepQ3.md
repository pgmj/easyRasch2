# Yen's Q3 residual correlations

Computes Yen's \\Q_3\\, the correlations between the model residuals of
each pair of items, to assess local dependence. By default the item
parameters are estimated by conditional maximum likelihood and the
person locations by WLE (`estimator = "CML"`). With the result of
[`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md),
it also tests each pair against simulations, by default with a bootstrap
p-value corrected across pairs.

## Usage

``` r
RMlocdepQ3(
  data,
  cutoff = NULL,
  output = "kable",
  n_pairs = NULL,
  p_value = NULL,
  correction = c("fwer", "fdr_bh", "fdr_by", "none"),
  alpha = 0.05,
  estimator = c("CML", "MML")
)
```

## Arguments

- data:

  A data.frame or matrix of item responses, items scored from 0. Missing
  values (`NA`) are allowed. \\Q_3\\ is computed from the respondents
  who answered both items of a pair, and respondents with no responses
  are dropped.

- cutoff:

  Optional. Either of:

  - `NULL` (default): the \\Q_3\\ matrix.

  - A single number: the matrix with a global dynamic cutoff, the mean
    off-diagonal \\Q_3\\ plus this number (for example
    `suggested_cutoff` from
    [`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md)).

  - The full result of
    [`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md):
    a list of two tables, the matrix with the global cutoff and a table
    per pair (see Value).

- output:

  Character. `"kable"` (default) for
  [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html) tables,
  or `"dataframe"`.

- n_pairs:

  Integer or `NULL` (default). With the full cutoff object, shows only
  the `n_pairs` pairs that depart most from their expected range in the
  pair table. `NULL` shows all pairs. The correction always covers all
  pairs.

- p_value:

  Logical or `NULL`. Whether to flag pairs on one-sided bootstrap
  p-values (`p_q3`, `padj_q3`) for excess positive dependence. `NULL`
  (default) uses them whenever `cutoff` is the full
  [`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md)
  result, so a numeric cutoff or none keeps the interval. `FALSE` gives
  the behaviour before version 1.2.0. The interval describes where a
  pair's \\Q_3\\ is expected to fall. Used as a decision rule over m
  pairs, a width `w` gives a family-wise error rate of `1 - w^m`, and
  the number of pairs grows with the square of the number of items
  (Johansson, 2026).

- correction:

  Character. Correction of the p-values across all pairs: `"fwer"`
  (default, Westfall-Young step-down), `"fdr_bh"` or `"fdr_by"`
  (Benjamini-Hochberg or Benjamini-Yekutieli), or `"none"`.

- alpha:

  Numeric in (0, 1). A pair is flagged when its corrected p-value is
  below `alpha`. Default `0.05`. Used only with p-values.

- estimator:

  Character. How the residuals are computed. `"CML"` (default) uses CML
  item parameters (`psychotools`) and WLE person locations, which are
  finite at extreme scores. `"MML"` uses marginal maximum likelihood and
  EAP (`mirt`), kept for older analyses. It must match the estimator of
  [`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md).
  With the full cutoff object, its stored estimator is used, with a
  warning if `estimator` differs.

## Value

With `cutoff = NULL` or a number, one table (`knitr_kable` or
data.frame) with the lower triangle of the \\Q_3\\ matrix. A number adds
a flag for pairs above the dynamic cutoff and a caption describing it.

With the full
[`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md)
result, a named list:

- `matrix`:

  the \\Q_3\\ matrix with the global dynamic cutoff (mean off-diagonal
  \\Q_3\\ plus `suggested_cutoff`), as above.

- `pairs`:

  one row per item pair with `Item1`, `Item2`, `Observed` (\\Q_3\\),
  `Low` and `High` (the pair's simulated interval) and `Flagged`:
  `"above"` (above the interval, local dependence), `"below"` or `""`.
  Sorted by the departure from the pair's simulated median and cut to
  `n_pairs`. With p-values, also `p_q3` and `padj_q3`, and `Flagged`
  marks `padj_q3 < alpha`, only as `"above"`.

The \\Q_3\\ heatmap is drawn by
[`RMlocdepQ3Plot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3plot.md)
(its `matrix` element), so the tables and plots share the `matrix` and
`pairs` structure.

## Details

**Statistic.** \\Q_3\\ (Yen, 1984) is the correlation between the
residuals of two items after the latent variable is accounted for. Under
local independence it is around \\-1/(k-1)\\ for k items. With a
`cutoff`, the dynamic cutoff is the mean of all off-diagonal \\Q_3\\
plus `cutoff` (Christensen et al., 2017).

**Estimation.** \\Q_3\\ is the correlation matrix of the standardized
residuals \\(x - E)/\sqrt{Var}\\. With `"MML"` the residuals come from
`mirt`. The two estimators give very similar \\Q_3\\ (the off-diagonal
values typically correlate above .95). What matters for inference is
that the observed \\Q_3\\ and the simulations in
[`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md)
use the same estimator, which the functions enforce.

**Two views.** With the full
[`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md)
result, two tables are returned. `matrix` applies one global cutoff, the
99th percentile of the simulated maximum minus mean \\Q_3\\ (Christensen
et al., 2017), an overview of whether there is any local dependence.
`pairs` compares each observed \\Q_3\\ with its own simulated interval,
so that single dependent pairs can be read off and ranked.

**Bootstrap p-values.** Each observed \\Q_3\\ is tested against its
simulated values (`cutoff$pair_results`), one-sided for excess local
dependence. The statistic is the deviation from the mean of the observed
and simulated values together, divided by their SD. The uncorrected p is
`(1 + #{Q3* >= Q3}) / (B + 1)` for B simulated datasets, and
`correction` adjusts across the \\k(k-1)/2\\ pairs (Westfall-Young
step-down, Ferreira, 2024, or FDR). As for item fit, the family-wise
error rate is controlled at any number of iterations, but a flag whose
corrected p-value is close to the alpha level can change with the seed
(see
[easyRasch2-reproducibility](https://pgmj.github.io/easyRasch2/dev/reference/easyRasch2-reproducibility.md)).
Below 400 iterations a message says so once per session for each
correction, and between 400 and 1000 the caption notes it. A false
discovery rate correction needs far more iterations than the family-wise
one, since a bootstrap p-value cannot fall below `1/(B + 1)` and
Benjamini-Hochberg compares the smallest with `alpha/m`. Over the 36
pairs of a nine-item scale that takes 720 iterations, and over the 190
pairs of a twenty-item scale 3799, against 19 for Westfall-Young
whatever the number of pairs.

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

Christensen, K. B., Makransky, G., & Horton, M. (2017). Critical values
for Yen's \\Q_3\\: Identification of local dependence in the Rasch
model. *Applied Psychological Measurement, 41*(3), 178–194.
[doi:10.1177/0146621616677520](https://doi.org/10.1177/0146621616677520)

Ferreira, J. A. (2024). Methods of testing a 'small' or 'moderate'
number of hypotheses simultaneously. *Journal of Statistical Theory and
Practice, 19*(1), 6.
[doi:10.1007/s42519-024-00412-4](https://doi.org/10.1007/s42519-024-00412-4)

Johansson, M. (2026). Simulation-based cutoffs for conditional item fit
in Rasch models: Iterations, multiplicity correction, and decision
stability. *PsyArXiv*.
[doi:10.31234/osf.io/7pqz4_v2](https://doi.org/10.31234/osf.io/7pqz4_v2)

Yen, W. M. (1984). Effects of local item dependence on the fit and
equating performance of the three-parameter logistic model. *Applied
Psychological Measurement, 8*(2), 125–145.
[doi:10.1177/014662168400800201](https://doi.org/10.1177/014662168400800201)

## See also

[`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md)
for the simulations,
[`RMlocdepQ3Plot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3plot.md)
for the plots,
[`RMlocdepGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md)
for partial gamma.

## Examples

``` r
# \donttest{
# Simulate binary item response data (10 items, 200 persons)
set.seed(42)
sim_data <- as.data.frame(
  matrix(sample(0:1, 200 * 10, replace = TRUE), nrow = 200, ncol = 10)
)
colnames(sim_data) <- paste0("Item", 1:10)

# Raw Q3 matrix (no cutoff)
RMlocdepQ3(sim_data)
#> 
#> 
#> Table: Raw Q3 residual correlations (lower triangle). Use RMlocdepQ3Cutoff() to derive a cutoff. n = 200 respondents.
#> 
#> |       |Item1 |Item2 |Item3 |Item4 |Item5 |Item6 |Item7 |Item8 |Item9 |Item10 |
#> |:------|:-----|:-----|:-----|:-----|:-----|:-----|:-----|:-----|:-----|:------|
#> |Item1  |      |      |      |      |      |      |      |      |      |       |
#> |Item2  |-0.02 |      |      |      |      |      |      |      |      |       |
#> |Item3  |-0.17 |-0.2  |      |      |      |      |      |      |      |       |
#> |Item4  |-0.13 |-0.2  |-0.1  |      |      |      |      |      |      |       |
#> |Item5  |-0.19 |-0.06 |-0.02 |-0.12 |      |      |      |      |      |       |
#> |Item6  |-0.1  |-0.1  |-0.17 |0.03  |-0.19 |      |      |      |      |       |
#> |Item7  |-0.17 |-0.13 |-0.07 |0.03  |-0.04 |-0.11 |      |      |      |       |
#> |Item8  |-0.03 |-0.06 |-0.11 |-0.28 |-0.05 |-0.16 |-0.18 |      |      |       |
#> |Item9  |-0.03 |-0.08 |-0.16 |-0.19 |-0.22 |-0.03 |-0.1  |-0.02 |      |       |
#> |Item10 |-0.16 |-0.14 |0     |-0.09 |-0.1  |-0.18 |-0.15 |-0.12 |-0.09 |       |

# Get the underlying data.frame
q3_df <- RMlocdepQ3(sim_data, output = "dataframe")
# }

# \donttest{
# Simulation-based cutoff (use 1000 or more iterations in real analyses)
cutoff_res <- RMlocdepQ3Cutoff(sim_data, iterations = 50, parallel = FALSE)

# A single number gives the matrix only
RMlocdepQ3(sim_data, cutoff = cutoff_res$suggested_cutoff)
#> 
#> 
#> Table: Dynamic cut-off: 0.097 (mean Q3 -0.11 + 0.207). Correlations exceeding the cut-off may indicate local dependence; see the per-pair table for detail. n = 200 respondents.
#> 
#> |       |Item1 |Item2 |Item3 |Item4 |Item5 |Item6 |Item7 |Item8 |Item9 |Item10 |above_cutoff |
#> |:------|:-----|:-----|:-----|:-----|:-----|:-----|:-----|:-----|:-----|:------|:------------|
#> |Item1  |      |      |      |      |      |      |      |      |      |       |             |
#> |Item2  |-0.02 |      |      |      |      |      |      |      |      |       |             |
#> |Item3  |-0.17 |-0.2  |      |      |      |      |      |      |      |       |             |
#> |Item4  |-0.13 |-0.2  |-0.1  |      |      |      |      |      |      |       |             |
#> |Item5  |-0.19 |-0.06 |-0.02 |-0.12 |      |      |      |      |      |       |             |
#> |Item6  |-0.1  |-0.1  |-0.17 |0.03  |-0.19 |      |      |      |      |       |             |
#> |Item7  |-0.17 |-0.13 |-0.07 |0.03  |-0.04 |-0.11 |      |      |      |       |             |
#> |Item8  |-0.03 |-0.06 |-0.11 |-0.28 |-0.05 |-0.16 |-0.18 |      |      |       |             |
#> |Item9  |-0.03 |-0.08 |-0.16 |-0.19 |-0.22 |-0.03 |-0.1  |-0.02 |      |       |             |
#> |Item10 |-0.16 |-0.14 |0     |-0.09 |-0.1  |-0.18 |-0.15 |-0.12 |-0.09 |       |             |

# The full object gives two tables, $matrix and $pairs
res <- RMlocdepQ3(sim_data, cutoff = cutoff_res, output = "dataframe")
#> Bootstrap p-values are based on 50 iterations, below the recommended 400.
#> ℹ The family-wise error rate is controlled at any number of iterations. With few iterations the p-values are imprecise. Flags for item pairs whose corrected p-value is close to the alpha level may change with the seed (see ?`easyRasch2-reproducibility`).
#> ℹ See Johansson (2026), doi:10.31234/osf.io/7pqz4_v2.
#> ℹ Raise `iterations` in RMlocdepQ3Cutoff().
#> This message is displayed once per session.
res$pairs
#>    Item1  Item2      Observed        Low         High       p_q3   padj_q3
#> 1  Item4  Item8 -0.2765225048 -0.2377678  0.009937381 1.00000000 1.0000000
#> 2  Item4  Item7  0.0285193666 -0.2183735  0.016194476 0.01960784 0.6274510
#> 3  Item5  Item9 -0.2199294805 -0.2001671  0.032761639 1.00000000 1.0000000
#> 4  Item4  Item6  0.0279341896 -0.2592712 -0.003896209 0.01960784 0.6666667
#> 5  Item3 Item10  0.0005837293 -0.2339065  0.003444371 0.05882353 0.9411765
#> 6  Item1  Item2 -0.0238093947 -0.2121149  0.009485641 0.11764706 1.0000000
#> 7  Item5  Item6 -0.1939171002 -0.2411114 -0.014073815 0.90196078 1.0000000
#> 8  Item8  Item9 -0.0163347121 -0.2659961 -0.007500451 0.07843137 1.0000000
#> 9  Item1  Item9 -0.0299729148 -0.2584289 -0.015601063 0.15686275 1.0000000
#> 10 Item2  Item4 -0.2013268602 -0.2250207 -0.016811419 0.90196078 1.0000000
#> 11 Item2  Item3 -0.1972230296 -0.2538385  0.016549345 0.92156863 1.0000000
#> 12 Item3  Item5 -0.0220364742 -0.2263373 -0.005653347 0.05882353 1.0000000
#> 13 Item6  Item9 -0.0312746140 -0.2496349 -0.001070765 0.13725490 1.0000000
#> 14 Item1  Item8 -0.0310919249 -0.2364081 -0.013803649 0.13725490 1.0000000
#> 15 Item5  Item7 -0.0418984009 -0.2053413  0.018902994 0.11764706 1.0000000
#> 16 Item1  Item7 -0.1728482824 -0.2186503 -0.001034059 0.82352941 1.0000000
#> 17 Item1  Item5 -0.1874742717 -0.2254852  0.003173708 0.84313725 1.0000000
#> 18 Item3  Item9 -0.1562412367 -0.2049405  0.030279052 0.86274510 1.0000000
#> 19 Item6 Item10 -0.1831283282 -0.2361755  0.006891494 0.88235294 1.0000000
#> 20 Item4  Item9 -0.1892349014 -0.2130464  0.032321668 0.92156863 1.0000000
#> 21 Item7  Item8 -0.1751591822 -0.2241163  0.033424933 0.84313725 1.0000000
#> 22 Item1 Item10 -0.1573483493 -0.2100856  0.017253441 0.80392157 1.0000000
#> 23 Item5  Item8 -0.0457172993 -0.3077007  0.016221660 0.19607843 1.0000000
#> 24 Item1  Item3 -0.1654631587 -0.2082019  0.031608328 0.80392157 1.0000000
#> 25 Item3  Item6 -0.1680389417 -0.2057858  0.017500242 0.84313725 1.0000000
#> 26 Item6  Item8 -0.1579357454 -0.1949153  0.013982076 0.80392157 1.0000000
#> 27 Item3  Item7 -0.0728583221 -0.2670681  0.002973495 0.31372549 1.0000000
#> 28 Item7 Item10 -0.1504451264 -0.1921055  0.022362918 0.76470588 1.0000000
#> 29 Item2  Item7 -0.1316762507 -0.2214561  0.082314750 0.80392157 1.0000000
#> 30 Item9 Item10 -0.0900057260 -0.2500103 -0.024775860 0.35294118 1.0000000
#> 31 Item1  Item4 -0.1326958186 -0.2369106 -0.010388641 0.66666667 1.0000000
#> 32 Item2  Item6 -0.1026466663 -0.2879429 -0.018465820 0.39215686 1.0000000
#> 33 Item2  Item8 -0.0559460422 -0.1906334  0.015063172 0.33333333 1.0000000
#> 34 Item2  Item9 -0.0778134290 -0.2174028 -0.001537756 0.29411765 1.0000000
#> 35 Item2  Item5 -0.0648656448 -0.2266471  0.017715019 0.33333333 1.0000000
#> 36 Item3  Item4 -0.1013268842 -0.2206357  0.029204616 0.58823529 1.0000000
#> 37 Item2 Item10 -0.1365744991 -0.2233767  0.027924851 0.62745098 1.0000000
#> 38 Item5 Item10 -0.0956267275 -0.1930988  0.036690295 0.52941176 1.0000000
#> 39 Item8 Item10 -0.1157610182 -0.2061224  0.009761447 0.54901961 1.0000000
#> 40 Item6  Item7 -0.1073632149 -0.2069406  0.049395580 0.52941176 1.0000000
#> 41 Item3  Item8 -0.1090006016 -0.2291850  0.033010210 0.47058824 1.0000000
#> 42 Item4 Item10 -0.0867838987 -0.2029386  0.040344522 0.49019608 1.0000000
#> 43 Item4  Item5 -0.1227544636 -0.2667977  0.023315413 0.49019608 1.0000000
#> 44 Item1  Item6 -0.0951858878 -0.2043467  0.044289734 0.50980392 1.0000000
#> 45 Item7  Item9 -0.1014637352 -0.2467377  0.052867374 0.50980392 1.0000000
#>    Flagged
#> 1         
#> 2         
#> 3         
#> 4         
#> 5         
#> 6         
#> 7         
#> 8         
#> 9         
#> 10        
#> 11        
#> 12        
#> 13        
#> 14        
#> 15        
#> 16        
#> 17        
#> 18        
#> 19        
#> 20        
#> 21        
#> 22        
#> 23        
#> 24        
#> 25        
#> 26        
#> 27        
#> 28        
#> 29        
#> 30        
#> 31        
#> 32        
#> 33        
#> 34        
#> 35        
#> 36        
#> 37        
#> 38        
#> 39        
#> 40        
#> 41        
#> 42        
#> 43        
#> 44        
#> 45        

# Top 5 pairs, with bootstrap p-values (use iterations >= 1000 in practice)
RMlocdepQ3(sim_data, cutoff = cutoff_res, n_pairs = 5, p_value = TRUE,
           output = "dataframe")$pairs
#>   Item1  Item2      Observed        Low         High       p_q3   padj_q3
#> 1 Item4  Item8 -0.2765225048 -0.2377678  0.009937381 1.00000000 1.0000000
#> 2 Item4  Item7  0.0285193666 -0.2183735  0.016194476 0.01960784 0.6274510
#> 3 Item5  Item9 -0.2199294805 -0.2001671  0.032761639 1.00000000 1.0000000
#> 4 Item4  Item6  0.0279341896 -0.2592712 -0.003896209 0.01960784 0.6666667
#> 5 Item3 Item10  0.0005837293 -0.2339065  0.003444371 0.05882353 0.9411765
#>   Flagged
#> 1        
#> 2        
#> 3        
#> 4        
#> 5        
# }
```
