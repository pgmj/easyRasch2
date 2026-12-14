# Conditional item infit MSQ for multiply imputed data

The counterpart of
[`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md)
for data imputed with the mice package. Computes the conditional infit
MSQ in each imputed dataset and pools the results with Rubin's rules.
Given the result of
[`RMitemInfitCutoffMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoffMI.md),
it also flags misfitting items, by default on a bootstrap p-value
corrected across items.

## Usage

``` r
RMitemInfitMI(
  mids_object,
  cutoff = NULL,
  p_value = NULL,
  correction = c("fwer", "fdr_bh", "fdr_by", "none"),
  alpha = 0.05,
  output = "kable",
  sort,
  statistic = "infit"
)
```

## Arguments

- mids_object:

  A `mids` object from
  [`mice::mice()`](https://amices.org/mice/reference/mice.html). Each
  completed dataset must contain only the item response columns, with no
  ID, grouping or auxiliary variables. Items are scored from 0. Items
  imputed as factors, as the `polr` method needs, are converted back to
  numbers. Their levels must be the response codes (`"0"`, `"1"`, ...).

- cutoff:

  Optional. Default `NULL`, no flagging. Either of:

  - The full result of
    [`RMitemInfitCutoffMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoffMI.md)
    made from the same `mids_object`. This enables the p-values (see
    `p_value`), and the caption reports the number of iterations.

  - Its `$item_cutoffs` data.frame alone, with columns `Item`,
    `infit_low` and `infit_high` (or `outfit_low` and `outfit_high` with
    `statistic = "outfit"`). Items are then flagged against the
    interval.

  A result of
  [`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md)
  gives an error: its simulations come from complete data, which vary
  less than the pooled statistic, so flags against them are too
  frequent. Either adds the columns `Infit_low`, `Infit_high` and
  `Flagged`. `Flagged` gives the direction of misfit: `"overfit"` (below
  1, or below the interval), `"underfit"` (above) or `""` (no misfit).

- p_value:

  Logical or `NULL`. Whether to flag on bootstrap p-values computed from
  the simulated values in `cutoff`. `NULL` (default) uses them whenever
  `cutoff` is the full
  [`RMitemInfitCutoffMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoffMI.md)
  result, and flags against the interval otherwise. `TRUE` without the
  full result is an error. With `FALSE`, items are flagged against the
  interval, and a one-time message gives the family-wise error rate that
  implies, as in
  [`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md).

- correction:

  Character. Correction of the p-values across items when they are used:
  `"fwer"` (default, Westfall-Young step-down, controls the family-wise
  error rate), `"fdr_bh"` or `"fdr_by"` (Benjamini-Hochberg or
  Benjamini-Yekutieli, control the false discovery rate), or `"none"`.

- alpha:

  Numeric in (0, 1). An item is flagged when its corrected p-value is
  below `alpha`. Default `0.05`. Used only with p-values.

- output:

  Character. `"kable"` (default) for a
  [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html) table, or
  `"dataframe"`.

- sort:

  Optional. `sort = "infit"` (or `"outfit"`, matching `statistic`) sorts
  the rows by pooled MSQ, largest first. Other values leave the order
  unchanged.

- statistic:

  Character. Which conditional fit statistic to report and test:
  `"infit"` (default) or `"outfit"`. Both come from the same
  [`iarm::out_infit()`](https://rdrr.io/pkg/iarm/man/out_infit.html)
  call and the same simulations, and the column names, interval,
  p-values and `Flagged` follow the choice. The correction is applied
  across the k items for the chosen statistic. Testing both statistics
  and reporting whichever flags is a family of 2k tests, larger than
  either call corrects for.

## Value

- `output = "kable"`: a `knitr_kable` table with the columns "Item",
  "Infit MSQ", "Infit SE" and "Relative location", and a caption with
  the number of imputations and the sample size. With `cutoff`, also
  "Infit low", "Infit high" and "Flagged", and with p-values "p" and "p
  (adj)".

- `output = "dataframe"`: a data.frame with the columns `Item`,
  `Infit_MSQ`, `Infit_SE` and `Relative_location`. With `cutoff`, also
  `Infit_low`, `Infit_high` and `Flagged` (after `Infit_SE`). With
  p-values, also `p_infit` (uncorrected two-sided p) and `padj_infit`
  (corrected p), before `Flagged`. `Flagged` then marks items with
  `padj_infit < alpha`, with the direction from `Infit_MSQ` relative to
  1.

With `statistic = "outfit"` the columns are named after it:
`Outfit_MSQ`, `Outfit_SE`, `Outfit_low`, `Outfit_high`, `p_outfit`,
`padj_outfit`.

## Details

For each of the `m` imputed datasets, the function:

1.  Fits a Rasch model by CML via
    [`psychotools::pcmodel()`](https://rdrr.io/pkg/psychotools/man/pcmodel.html)
    (a dichotomous item is a 2-category partial credit model),
    consistent with
    [`RMitemInfit`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md)
    and the rest of the package.

2.  Computes conditional infit and outfit MSQ and their standard errors
    via
    [`iarm::out_infit()`](https://rdrr.io/pkg/iarm/man/out_infit.html).

3.  Computes item locations (mean of the grand-mean-centred CML Andrich
    thresholds) and the mean WLE person location.

The per-imputation estimates are then pooled using Rubin's rules:

- Pooled MSQ:

  The mean of the `m` MSQ point estimates.

- Within-imputation variance:

  The mean of the `m` squared standard errors.

- Between-imputation variance:

  The sample variance of the `m` point estimates.

- Total variance:

  Within + (1 + 1/m) \* Between.

- Pooled SE:

  The square root of the total variance.

Relative item location is the mean of per-imputation relative locations
(item location minus sample mean person location).

**Bootstrap p-values.** The pooled MSQ of each item is compared with the
pooled MSQ of the simulated datasets in `cutoff$results`, which
[`RMitemInfitCutoffMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoffMI.md)
imputed again with the same settings. The test statistic, the two-sided
p and the corrections are those of
[`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md).
The uncorrected p can be no smaller than `1 / (B + 1)` for B simulated
datasets. In simulations (see
[`RMitemInfitCutoffMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoffMI.md))
the Westfall-Young corrected p-values held the family-wise error rate at
5% for infit and outfit with `pmm` imputation. The simulation study is
reported at <https://pgmj.github.io/rasch_book/chapters/infit-mi.html>.

The decisions need not agree with those on the complete data. The
imputed values add noise to the pooled statistic, so with missing data
the test has less power than with complete data, and the items it flags
in a given dataset can differ from those a test on the complete data
would flag.

**Caveat on the pooled SE.** The within-imputation variance is the
squared conditional SE from
[`iarm::out_infit()`](https://rdrr.io/pkg/iarm/man/out_infit.html).
Müller (2020) showed that this asymptotic SE is an unreliable measure of
uncertainty for the conditional infit statistic, and Rubin's pooled SE
inherits that limitation. Read the SE column as a rough indication of
the variability between imputations, not as a standard error for
inference. For item misfit decisions, use the p-values.

Imputed datasets in which the model cannot be fitted are dropped with a
warning. So are imputed datasets in which an item lacks its lowest or a
middle response category, which can happen with `polr`, `polyreg` or
`norm` imputation of a rare category. The warning names the items, since
the pooled results then come only from imputations that filled the
category. If every imputation lacks the category (as with `pmm` when the
observed data lack it), the function stops and names the item. If all
imputations fail, the function stops with an error. At least two
imputations must succeed to estimate the between-imputation variance.

The mice and iarm packages must be installed (they are in Suggests).

## Cutoff objects from earlier versions

Before easyRasch2 1.5.0,
[`RMitemInfitCutoffMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoffMI.md)
stacked complete-data simulations from each imputed dataset. Those
simulations are too narrow for the pooled statistic, so such an object
gives no p-values: items are flagged against its interval, with a
message. Rerun
[`RMitemInfitCutoffMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoffMI.md)
for p-values.

## References

Johansson, M. (2026). Simulation-based cutoffs for conditional item fit
in Rasch models: Iterations, multiplicity correction, and decision
stability. *PsyArXiv*.
[doi:10.31234/osf.io/7pqz4_v2](https://doi.org/10.31234/osf.io/7pqz4_v2)

Müller, M. (2020). Item fit statistics for Rasch analysis: Can we trust
them? *Journal of Statistical Distributions and Applications*, 7(5).
[doi:10.1186/s40488-020-00108-7](https://doi.org/10.1186/s40488-020-00108-7)

## See also

[`RMitemInfitCutoffMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoffMI.md)
for the simulations,
[`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md)
for complete data.

## Examples

``` r
# \donttest{
# Example data with about 10% of responses missing completely at random
set.seed(42)
mat <- matrix(sample(0:1, 200 * 8, replace = TRUE), nrow = 200, ncol = 8)
mat[sample(length(mat), round(0.10 * length(mat)))] <- NA
sim_data <- as.data.frame(mat)
colnames(sim_data) <- paste0("Item", 1:8)

# Impute (use m = 5 or more in real analyses)
imp <- mice::mice(sim_data, m = 2, method = "pmm", seed = 123,
                  printFlag = FALSE)

# Pooled infit table (no cutoffs)
RMitemInfitMI(imp)
#> 
#> 
#> Table: Pooled MSQ values from 2 imputations (Rubin's rules). n = 200 respondents (missing values imputed, m = 2) per imputed dataset.
#> 
#> |Item  | Infit MSQ| Infit SE| Relative location|
#> |:-----|---------:|--------:|-----------------:|
#> |Item1 |     0.990|    0.047|             -0.19|
#> |Item2 |     0.992|    0.048|              0.09|
#> |Item3 |     1.013|    0.064|             -0.03|
#> |Item4 |     1.025|    0.052|             -0.01|
#> |Item5 |     0.993|    0.072|              0.09|
#> |Item6 |     1.024|    0.057|             -0.11|
#> |Item7 |     0.948|    0.049|             -0.05|
#> |Item8 |     1.013|    0.048|              0.02|

# Corrected p-values (use the default 400 iterations in real analyses)
cutoff_mi <- RMitemInfitCutoffMI(imp, iterations = 20, parallel = FALSE,
                                 seed = 42)
RMitemInfitMI(imp, cutoff = cutoff_mi)
#> 
#> 
#> Table: Pooled MSQ values from 2 imputations (Rubin's rules). n = 200 respondents (missing values imputed, m = 2) per imputed dataset. Two-sided bootstrap p-values from 20 simulated datasets, each imputed again with the same mice settings and pooled. Multiplicity correction: Westfall-Young step-down (FWER). Flagged on the corrected p-value at alpha = 0.05. p-values cannot be smaller than 1/(20+1) = 0.048. This is below the recommended 400. The family-wise error rate is controlled at any number of iterations. Flags for items whose corrected p-value is close to the alpha level may change with the seed, so use 1000 to 2000 for a final analysis (Johansson, 2026). Flagged: underfit (infit > 1) / overfit (infit < 1).
#> 
#> |Item  | Infit MSQ| Infit SE| Infit low| Infit high|      p| p (adj)|Flagged | Relative location|
#> |:-----|---------:|--------:|---------:|----------:|------:|-------:|:-------|-----------------:|
#> |Item1 |     0.990|    0.047|     0.841|      1.093| 0.6667|       1|        |             -0.19|
#> |Item2 |     0.992|    0.048|     0.843|      1.212| 0.6667|       1|        |              0.09|
#> |Item3 |     1.013|    0.064|     0.846|      1.137| 0.7619|       1|        |             -0.03|
#> |Item4 |     1.025|    0.052|     0.895|      1.150| 0.6190|       1|        |             -0.01|
#> |Item5 |     0.993|    0.072|     0.937|      1.088| 0.6667|       1|        |              0.09|
#> |Item6 |     1.024|    0.057|     0.882|      1.090| 0.7143|       1|        |             -0.11|
#> |Item7 |     0.948|    0.049|     0.940|      1.153| 0.4762|       1|        |             -0.05|
#> |Item8 |     1.013|    0.048|     0.864|      1.094| 0.7619|       1|        |              0.02|

# Outfit, as data.frame
RMitemInfitMI(imp, cutoff = cutoff_mi, statistic = "outfit",
              output = "dataframe")
#>    Item Outfit_MSQ  Outfit_SE Outfit_low Outfit_high  p_outfit padj_outfit
#> 1 Item1  1.0004054 0.07456271  0.7917679    1.134667 0.7619048           1
#> 2 Item2  0.9762489 0.06004301  0.7977358    1.252624 0.5714286           1
#> 3 Item3  1.0080524 0.07013957  0.8200061    1.192359 0.8095238           1
#> 4 Item4  1.0288018 0.07321148  0.8717908    1.156629 0.6190476           1
#> 5 Item5  1.0070582 0.08535388  0.8689555    1.178315 0.8571429           1
#> 6 Item6  1.0344302 0.06576002  0.8350272    1.113038 0.6190476           1
#> 7 Item7  0.9423733 0.06653985  0.9062446    1.216095 0.3809524           1
#> 8 Item8  1.0145744 0.06339470  0.8231685    1.116565 0.9047619           1
#>   Flagged Relative_location
#> 1               -0.19121284
#> 2                0.08743834
#> 3               -0.03184288
#> 4               -0.01196829
#> 5                0.08743834
#> 6               -0.11124474
#> 7               -0.05150797
#> 8                0.01799735
# }
```
