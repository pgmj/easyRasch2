# Item and threshold hierarchy plot

Plots the item and threshold locations of a partial credit model on the
logit scale. Items are sorted by location (the mean of their
thresholds). Each item's location is a black diamond and its thresholds
are coloured dots with confidence intervals.

## Usage

``` r
RMitemHierarchy(
  data,
  show_numbers = TRUE,
  sem_multiplier = 1.405,
  item_labels = NULL,
  output = c("ggplot", "dataframe")
)
```

## Arguments

- data:

  A data.frame or matrix of polytomous item responses, items scored from
  0, with at least one item above 1. One column per item, one row per
  person. Dichotomous data give an error.

- show_numbers:

  Logical. When `TRUE` (default), prints the numerical item location and
  threshold values next to the points on the plot. When `FALSE`, only
  the threshold labels (`T1`, `T2`, ...) are shown.

- sem_multiplier:

  Numeric multiplier for the threshold SE used to draw the error bars.
  Default `1.405` (84% CI). Common alternatives: `1.96` (95% CI),
  `2.576` (99% CI).

- item_labels:

  Optional character vector of length `ncol(data)` providing descriptive
  labels for items. Default `NULL` uses the column names of `data`.
  Labels are appended to the column names on the y-axis (`name - label`)
  and wrapped at 36 characters via base-R
  [`strwrap()`](https://rdrr.io/r/base/strwrap.html).

- output:

  `"ggplot"` (default) for the figure, or `"dataframe"` for its data,
  one row per item and threshold.

## Value

Either a `ggplot` (default) or a data.frame with columns `Item`,
`ItemLabel`, `Threshold`, `ThresholdLocation`, `ThresholdSE`, and
`ItemLocation` (the per-item mean of the centred thresholds).

## Details

The thresholds are centred on the mean of all thresholds, so the dashed
line at 0 marks the average threshold of the scale.

The intervals are 84% by default (`sem_multiplier = 1.405`), following
Payton, Greenstone and Schenker (2003). Two 84% intervals that do not
overlap correspond roughly to a two-sample test at \\\alpha = 0.05\\.
Use `sem_multiplier = 1.96` for 95% intervals.

**Polytomous only.** A dichotomous item has a single threshold, its
location, so the plot would show nothing more. For dichotomous data use
[`RMtargeting()`](https://pgmj.github.io/easyRasch2/dev/reference/RMtargeting.md)
or
[`RMscoreSE()`](https://pgmj.github.io/easyRasch2/dev/reference/RMscoreSE.md).

**Centring.** The CML thresholds
([`psychotools::pcmodel()`](https://rdrr.io/pkg/psychotools/man/pcmodel.html))
are shifted so that their mean is zero, and each item's location is the
mean of its centred thresholds. The dashed line marks this zero.

## References

Payton, M. E., Greenstone, M. H., & Schenker, N. (2003). Overlapping
confidence intervals or standard error intervals: What do they mean in
terms of statistical significance? *Journal of Insect Science, 3*(34),
1-6. [doi:10.1093/jis/3.1.34](https://doi.org/10.1093/jis/3.1.34)

## See also

[`RMtargeting()`](https://pgmj.github.io/easyRasch2/dev/reference/RMtargeting.md)
for the thresholds together with the person locations,
[`RMitemParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemParameters.md)
for the estimates as a table,
[`RMitemCatProb()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatProb.md),
[`RMscoreSE()`](https://pgmj.github.io/easyRasch2/dev/reference/RMscoreSE.md).

## Examples

``` r
# \donttest{
data(phq9)
items <- phq9[1:300, 2:5]  # 300 respondents, PHQ-9 items q2-q5 (0-3)
RMitemHierarchy(items)


# 95% CI instead of 84%
RMitemHierarchy(items, sem_multiplier = 1.96)


# Underlying data.frame
RMitemHierarchy(items, output = "dataframe")
#>    Item ItemLabel Threshold ThresholdLocation ThresholdSE ItemLocation
#> 1    q2        q2        T1       -1.17689503   0.2234479   0.20239345
#> 2    q2        q2        T2        0.66005918   0.1742329   0.20239345
#> 3    q2        q2        T3        1.12401621   0.1936526   0.20239345
#> 4    q3        q3        T1       -0.79661557   0.2192252   0.07459888
#> 5    q3        q3        T2        0.49663309   0.1903906   0.07459888
#> 6    q3        q3        T3        0.52377911   0.1849042   0.07459888
#> 7    q4        q4        T1       -2.17684321   0.3770136  -0.58502009
#> 8    q4        q4        T2        0.09669536   0.1879272  -0.58502009
#> 9    q4        q4        T3        0.32508759   0.1684813  -0.58502009
#> 10   q5        q5        T1       -0.61556927   0.2088210   0.30802776
#> 11   q5        q5        T2        0.31416178   0.1788837   0.30802776
#> 12   q5        q5        T3        1.22549078   0.1892585   0.30802776
# }
```
