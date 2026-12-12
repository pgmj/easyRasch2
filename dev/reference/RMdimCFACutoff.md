# Simulated reference for one-factor CFA fit and loadings

Simulates datasets from the Rasch or partial credit model fitted to your
data, fits a one-factor CFA for ordinal items to each with
[`lavaan::cfa()`](https://rdrr.io/pkg/lavaan/man/cfa.html) (Rosseel,
2012), and records the fit indices (CFI, RMSEA, SRMR) and the
standardized loading of each item. The simulated data are unidimensional
by construction, so the result shows what a unidimensional scale gives
at this sample size and with these items. Pass it to
[`RMdimCFA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFA.md)
for the tables and to
[`RMdimCFAPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFAPlot.md)
for the figures.

## Usage

``` r
RMdimCFACutoff(
  data,
  iterations = 250L,
  percentile = 99,
  output = c("list", "kable"),
  parallel = TRUE,
  n_cores = NULL,
  verbose = FALSE,
  seed = NULL,
  estimator = "WLSMV"
)
```

## Arguments

- data:

  A data.frame or matrix of item responses, items scored from 0. One
  column per item, one row per person. Only complete cases are used. At
  least 4 items: with 3, the one-factor model has no degrees of freedom
  and the fit indices are perfect by construction.

- iterations:

  Integer. Number of simulated datasets. Default `250`. For p-values in
  [`RMdimCFA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFA.md),
  use at least 1000.

- percentile:

  Numeric in (50, 100). How strict the cutoffs are. Default `99`. The
  fit indices get a one-sided cutoff in the unfavourable direction (CFI
  from below, RMSEA and SRMR from above). The loadings get a two-sided
  central interval covering `percentile`% of the simulated values, so an
  item is flagged when its observed loading falls in the outer
  `100 - percentile`%, split between the two tails.

- output:

  Character. Only `"list"` (default) is supported, and the function
  always returns the simulations. `"kable"` gives an error that points
  to
  [`RMdimCFA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFA.md),
  where the tables now come from.

- parallel:

  Logical. Run the simulations in parallel via mirai when it is
  installed. Default `TRUE`.

- n_cores:

  Integer or `NULL`. Number of parallel workers. When `NULL`,
  `getOption("mc.cores")` is used. If that is unset too, a warning is
  given and the simulations run sequentially.

- verbose:

  Logical. Show a progress bar. Default `FALSE`.

- seed:

  Integer or `NULL`. Random seed for reproducibility. See
  [easyRasch2-reproducibility](https://pgmj.github.io/easyRasch2/dev/reference/easyRasch2-reproducibility.md)
  for what this guarantees and how it interacts with `parallel`.

- estimator:

  Character. The lavaan estimator: `"WLSMV"` (default), `"ULSMV"`,
  `"WLSM"`, `"ULSM"`, `"WLSMVS"` or `"ULSMVS"`. CFI and RMSEA are always
  the scaled versions, so only estimators with a scaled test statistic
  are accepted.

## Value

A list with:

- `simulated`:

  data.frame with one row per simulated dataset and the columns
  `iteration`, `cfi`, `rmsea` and `srmr`.

- `simulated_loadings`:

  data.frame with one row per simulated dataset, an `iteration` column
  and one column per item with its standardized loading.

- `percentile`:

  The strictness setting.

- `cutoffs`:

  Named numeric vector (`cfi`, `rmsea`, `srmr`) of the one-sided
  cutoffs.

- `loading_cutoffs`:

  data.frame with `Item`, `low` and `high`, the two-sided interval of
  the loadings per item.

- `actual_iterations`:

  Number of simulated datasets that could be used.

- `sample_n`:

  Number of complete cases used.

- `sample_n_total`:

  Number of respondents in `data`, before the complete-case filter.

- `sample_has_na`:

  Logical. Whether `data` contained missing values.

- `n_items`:

  Number of items.

- `item_names`:

  Item names.

- `is_polytomous`:

  Logical. Whether a PCM (rather than the Rasch model) generated the
  data.

- `estimator`:

  The lavaan estimator.

## Details

**Generating model.** Each dataset is simulated from the partial credit
model (or Rasch model, for dichotomous items) fitted to the observed
data, with person locations drawn with replacement from the estimated
ones. The simulated data therefore satisfy unidimensionality.

**Estimation model.** Each simulated dataset is fitted with a one-factor
model with all items as ordinal indicators (`F1 =~ I1 + I2 + ...`), by
`WLSMV` unless `estimator` says otherwise. CFI and RMSEA are the scaled
versions (`cfi.scaled`, `rmsea.scaled`) for the observed and the
simulated data alike. SRMR is used as it is. A simulated dataset for
which lavaan cannot compute a scaled index gets `NA` for it and is left
out of that index's cutoff and p-value, with a message giving the count.
The standardized loadings are `est.std` of the `=~` paths from
[`lavaan::standardizedSolution()`](https://rdrr.io/pkg/lavaan/man/standardizedSolution.html).

**Why simulate.** Data that are unidimensional under the partial credit
model will usually not give CFA fit indices at their ideal values (CFI =
1, RMSEA = 0), nor equal loadings for all items. The PCM is a logistic
model, while WLSMV fits a probit model to the polychoric correlations,
and finite samples add sampling variability. The simulations capture
both, which gives a better reference than fixed cutoffs derived for
continuous data and ML estimation.

**Datasets that fail.** Some simulated datasets make the estimation fail
(a polychoric matrix that is not positive definite, thresholds on the
boundary, empty categories). They are left out, and `actual_iterations`
gives the number that remained, and
[`RMdimCFA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFA.md)
reports how many were left out in its caption. A category used only by
respondents with a zero or perfect total score stops the function before
it simulates, since CML cannot estimate its threshold.

## References

Rosseel, Y. (2012). lavaan: An R Package for Structural Equation
Modeling. *Journal of Statistical Software, 48*(2), 1-36.
[doi:10.18637/jss.v048.i02](https://doi.org/10.18637/jss.v048.i02)

## See also

[`RMdimCFA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFA.md)
for the tables,
[`RMdimCFAPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFAPlot.md)
for the figures,
[`RMdimResidualPCA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimResidualPCA.md)
and
[`RMdimMartinLof()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLof.md)
for other checks of unidimensionality.

## Examples

``` r
# \donttest{
data(phq9)
items <- phq9[1:300, 1:5]  # 300 respondents, PHQ-9 items q1-q5 (0-3)

# Few iterations for a fast example. Use 250 or more in real analyses.
sim <- RMdimCFACutoff(items, iterations = 50,
                      parallel = FALSE, seed = 1)

# Observed-vs-expected tables
RMdimCFA(items, cutoff = sim)
#> $fit
#> 
#> 
#> Table: Partial Credit Model posterior-predictive CFA fit-index check. Observed CFA fit (one-factor, lavaan WLSMV, ordered = TRUE) vs simulated null under PCM unidimensionality (50 iterations at n = 300 simulees). n = 300 respondents. Cutoffs one-sided at the 99th percentile; flagged when the observed value lies in the worst 1% of the null in the unfavourable direction.
#> 
#> |Index | Observed| Cutoff|Direction  |Flagged |
#> |:-----|--------:|------:|:----------|:-------|
#> |CFI   |   0.9671| 0.9911|< 1st pct  |TRUE    |
#> |RMSEA |   0.1910| 0.0771|> 99th pct |TRUE    |
#> |SRMR  |   0.0634| 0.0335|> 99th pct |TRUE    |
#> 
#> $loadings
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
#> 
# }
# \donttest{
plots <- RMdimCFAPlot(sim, data = items)
plots$loadings

plots$fit

# }
```
