# Does local dependence vary across the score range? (experimental)

**Experimental.** For an item pair already flagged by
[`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md)
or
[`RMlocdepGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md),
estimates whether the dependence is stronger at one end of the score
range than at the other. The partial gamma is computed within each
rest-score level, and the slope of these stratum coefficients on the
rest score is compared with the slope expected if the dependence were
equally strong across the whole range.

## Usage

``` r
RMlocdepGammaSlope(
  data,
  pairs,
  direction = c("auto", "1", "2"),
  iterations = 500,
  cal_iterations = 50,
  conf_level = 0.95,
  class_intervals = 4,
  error_band = TRUE,
  seed = NULL,
  output = c("kable", "dataframe", "ggplot", "list")
)
```

## Arguments

- data:

  A data.frame or matrix of item responses, items scored from 0. Rows
  with missing responses are removed.

- pairs:

  The pair(s) to examine: a vector of two item names or column
  positions, or a list of such vectors.

- direction:

  One of `"auto"` (default), `"1"` or `"2"`. Partial gamma conditions on
  the total score minus one item of the pair, so each pair has two
  versions. `"1"` excludes the second item named in `pairs`, `"2"` the
  first. `"auto"` uses whichever gives the larger absolute partial
  gamma.

- iterations:

  Number of datasets simulated for the reference distribution. Default
  `500`. Raise it for interval limits that vary less between runs.

- cal_iterations:

  Number of datasets simulated at each of nine dependence strengths, to
  find the strength that reproduces the observed partial gamma. Default
  `50`.

- conf_level:

  Coverage of the interval and of the plot's reference band. Default
  `0.95`.

- class_intervals:

  Integer \>= 2. Number of rest-score groups (quantile grouping) in the
  plot. Default `4`, as in
  [`RMitemICCPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemICCPlot.md).
  Fewer groups are formed when rest scores tie at the boundaries. Does
  not affect the slope, which uses every rest-score level.

- error_band:

  Logical. Draw the grey reference band in the plot. Default `TRUE`.

- seed:

  Optional integer for reproducible results.

- output:

  `"kable"` (default), `"dataframe"`, `"ggplot"`, or `"list"` for all
  results together.

## Value

With `output = "kable"`, a `knitr_kable` table with one row per pair.
With `output = "ggplot"`, a ggplot. With `output = "list"`, a list with
`table` (the `"dataframe"` output), `profile` (one row per pair and
rest-score group: `item1`, `item2`, `group`, `rest_mean`, `n`, `pairs`
(comparable response pairs, the weight behind `gamma`), `gamma`,
`expected`, `band_low`, `band_high`, and `percentile`, the percentage of
simulated datasets with a lower gamma in that group, counting ties as
half; pointwise, so with several groups an extreme value in one group is
expected now and then, which the simultaneous band allows for), `ggplot`
and `kable`. With `output = "dataframe"`, a data.frame with columns
`item1`, `item2`, `rest_excludes` (the item left out of the rest score),
`gamma` (pooled partial gamma), `slope` (observed slope per SD of rest
score), `slope_expected` (median slope under constant dependence),
`difference`, `ci_low`, `ci_high`, `n_strata` (strata contributing to
the slope), `strength` (calibrated dependence strength in the
simulation), `strength_clamped` (`TRUE` when the observed partial gamma
lay beyond the calibration grid) and `iterations` (simulated datasets
with an estimable slope).

## Details

Meant as a follow-up on flagged pairs, not as a screen over all pairs.

**The statistic.** Within each level of the rest score, partial gamma is
computed for the pair. The stratum coefficients are regressed on the
rest score by weighted least squares, weighting each stratum by its
number of concordant plus discordant response pairs, the same weights
that pool them into the partial gamma of
[`RMlocdepGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md).
The slope is expressed per standard deviation of the rest score, so it
reads as the change in partial gamma between respondents one SD apart. A
positive slope means the dependence is stronger among high scorers, a
negative slope among low scorers. The slope captures a steady increase
or decrease across the score range. Dependence that is stronger at both
ends, or only in the middle, leaves the slope close to its expected
value; look at the plot for such patterns.

**The reference.** Even when the dependence is equally strong
everywhere, the stratum coefficients are not flat, and the slope is
generally not zero. The simulation holds the odds ratio between adjacent
categories of the two items constant, but partial gamma also depends on
how many categories are in use within a stratum: the more categories,
the higher gamma at the same odds ratio. Toward the ends of the rest
score fewer categories are in use, because the first item is part of the
rest score, which limits its range, and because responses pile up at the
floor or ceiling, so gamma is lower there. In the sparsest strata, with
only a handful of comparable response pairs, gamma is mostly exactly 1
or -1, and its sign can depend on a single respondent. The expected
slope is therefore simulated. Datasets are drawn from the partial credit
model fitted to `data` (CML item thresholds, WLE person locations
resampled), with response dependence added to the pair at the strength
that reproduces its observed partial gamma. The expected slope is the
median slope across these datasets. The difference between the observed
and expected slope estimates how much the dependence changes across the
score range beyond what constant dependence produces, and the interval
is formed from the quantiles of the simulated slopes around it.

The reference is deliberately not drawn under local independence. That
would ask whether the pair is dependent at all, which the Q3 or partial
gamma analysis that flagged it has already answered.

**Reading the result.** An interval that excludes zero indicates that
the dependence is concentrated toward one end of the scale. That points
at a floor or ceiling effect, or a response process shared only among
low or high scorers, and suggests that a remedy assuming constant
dependence (a testlet, a polytomous super-item, a single loglinear
interaction term) may not fit the pair.

An interval that includes zero is **not** evidence that the dependence
is constant. Detecting that an association varies takes far more data
than detecting the association itself, and below several hundred
respondents only large changes are detectable. If the aim is to combine
the pair into a super-item, build it and check its fit directly with
[`RMitemCatFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatFit.md)
and the item fit and local dependence functions.

**Calibration.** In a simulation with partial credit data from the
[phq9](https://pgmj.github.io/easyRasch2/dev/reference/phq9.md)
thresholds, 9 items, one dependent pair at partial gamma about .48, 500
replications per condition, `iterations = 400` and
`cal_iterations = 40`, the 95% interval excluded zero in 4.4% to 5.0% of
replications when the dependence was constant (n = 300, 600 and 1000).
When the dependence was about 7 times stronger one SD above the mean
than one SD below, it excluded zero in 48%, 87% and 99% of replications
at the same sample sizes, and when it was about 2.7 times stronger, in
18%, 37% and 65%.

**Why experimental.** That simulation generated constant dependence with
the same mechanism the reference uses, and examined a pre-specified pair
rather than one selected for being flagged. The interval assumes that
the simulated slopes vary about as much when the dependence changes
across the range as when it does not. The observed partial gamma of a
flagged pair tends to be inflated by selection, which makes the
reference somewhat conservative. Dichotomous items give few comparable
pairs per stratum, so the interval is wide.

**The plot.** One panel per pair, in the style of
[`RMitemICCPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemICCPlot.md).
Diamonds show the observed partial gamma in each rest-score group,
pooled from the single rest-score levels in the group with the same
weights as the slope. A coefficient recomputed on the grouped data would
pick up the association that conditioning on the rest score removes. The
black line is the median of the same simulated datasets used for the
expected slope, and the grey band is a simultaneous band: in
`conf_level` of the simulated datasets the whole profile lies inside it.
The line is not flat at the pooled gamma, for the reasons given above.
In a sparse group at either end, most simulated datasets can give a
gamma of exactly 1 or -1, so the line bends toward that value and the
band spans nearly the whole range. An observed value of 1 in such a
group is then typical under constant dependence, which the `pairs` and
`percentile` columns of the `profile` output show. Groups without any
comparable response pair are omitted. The plot shows where along the
score range a difference arises; the slope and its interval are the
result.

## See also

[`RMlocdepGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md),
[`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md)

## Examples

``` r
# \donttest{
items <- phq9[, paste0("q", 1:9)]
RMlocdepGammaSlope(items, pairs = list(c("q1", "q2"), c("q3", "q4")),
                   iterations = 100, seed = 1)
#> 
#> 
#> Table: Experimental. Slope of stratum partial gamma per SD of rest score. Expected slope: median of 100 datasets simulated with constant local dependence at the pair's observed partial gamma. Difference = slope - expected slope, 95% interval. Positive: dependence stronger among high scorers. An interval including zero does not show that the dependence is constant. n = 600 respondents.
#> 
#> |Item 1 |Item 2 |Rest score excludes | Partial gamma|  Slope| Expected slope| Difference| CI low| CI high|
#> |:------|:------|:-------------------|-------------:|------:|--------------:|----------:|------:|-------:|
#> |q1     |q2     |q1                  |         0.577| -0.014|          0.009|     -0.023| -0.132|   0.113|
#> |q3     |q4     |q3                  |         0.361|  0.129|         -0.022|      0.152| -0.047|   0.383|

# Table and plot together
res <- RMlocdepGammaSlope(items, pairs = c("q3", "q4"), iterations = 100,
                          seed = 1, output = "list")
res$ggplot

# }
```
