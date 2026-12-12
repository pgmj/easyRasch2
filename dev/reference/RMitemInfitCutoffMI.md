# Simulation-based infit MSQ null for multiply imputed data

The counterpart of
[`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md)
for data imputed with the mice package. Each iteration repeats the whole
analysis: it simulates a dataset from the fitted Rasch model, deletes
the cells that are missing in the real data, imputes it again with the
same mice settings and pools infit and outfit over the imputations. The
pooled values form the null distribution of the pooled statistic,
imputation included, which
[`RMitemInfitMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitMI.md)
uses for corrected p-values.

## Usage

``` r
RMitemInfitCutoffMI(
  mids_object,
  iterations = 400,
  parallel = TRUE,
  n_cores = NULL,
  verbose = FALSE,
  seed = NULL,
  cutoff_method = "hdci",
  hdci_width = 0.95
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
  The object must come from a `mice()` run with at least one iteration,
  since its settings are reused (see Details).

- iterations:

  Integer. Number of simulated datasets, each imputed `m` times and
  pooled. Default `400`. See the section on run time.

- parallel:

  Logical. Run the iterations in parallel via mirai. Default `TRUE`.

- n_cores:

  Integer or `NULL`. Number of parallel workers. When `NULL`,
  `getOption("mc.cores")` is used, and without it the function runs
  sequentially with a warning.

- verbose:

  Logical. Show a progress bar. Default `FALSE`.

- seed:

  Integer or `NULL`. Random seed for reproducibility. See
  [easyRasch2-reproducibility](https://pgmj.github.io/easyRasch2/dev/reference/easyRasch2-reproducibility.md)
  for what this guarantees and how it interacts with `parallel`.

- cutoff_method:

  Character. How the interval per item is computed from the simulated
  pooled values: `"hdci"` (default), the highest-density continuous
  interval from
  [`ggdist::hdci()`](https://mjskay.github.io/ggdist/reference/point_interval.html)
  (needs ggdist), or `"quantile"`, the 2.5th to 97.5th percentiles.

- hdci_width:

  Numeric. Width of the interval with `cutoff_method = "hdci"`. Default
  `0.95`, as in
  [`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md).
  Ignored with `"quantile"`.

## Value

A list like that of
[`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md),
which
[`RMitemInfitMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitMI.md)
and
[`RMitemInfitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitPlot.md)
accept, with:

- `results`:

  data.frame with the columns `iteration`, `Item`, `InfitMSQ` and
  `OutfitMSQ`, one row per item and simulated dataset. The values are
  pooled: the mean over the `m` imputations of that simulated dataset.

- `item_cutoffs`:

  data.frame with the interval per item: `Item`, `infit_low`,
  `infit_high`, `outfit_low`, `outfit_high`, computed by
  `cutoff_method`.

- `actual_iterations`:

  Number of simulated datasets that could be used, the number to report.

- `requested_iterations`:

  The `iterations` argument.

- `failures`:

  Named integer vector: how many iterations were lost because a
  simulated item lacked a response category (`validation`), because
  `mice()` failed (`mice`), or because fewer than two imputations could
  be fitted (`fit`). `fit` includes imputed datasets in which an item
  lacks a category, which can happen when the deleted cells held all of
  an item's responses in that category.

- `sample_n`:

  Number of rows (respondents) per imputed dataset.

- `sample_n_total`, `sample_has_na`:

  As in
  [`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md):
  `sample_n` and `FALSE`, since imputed datasets drop no one.

- `sample_summary`:

  Summary of the WLE person locations in the first completed dataset.

- `item_names`:

  Item names.

- `cutoff_method`:

  `"hdci"` or `"quantile"`.

- `hdci_width`:

  The HDCI width (used only with `"hdci"`).

- `n_imputations`:

  `m`, the number of imputations per simulated dataset.

- `maxit`:

  Number of mice iterations per imputation, taken from `mids_object`.

- `imputation_method`:

  The mice method per item.

- `n_missing`:

  Number of missing responses per item in `mids_object`, the pattern the
  null was simulated with.

- `null`:

  `"pipeline"`: the values are pooled over re-imputed simulated
  datasets. Objects made before easyRasch2 1.5.0 lack it.

- `dgp`:

  `"resample"`.

## Details

Each iteration does what the analysis did:

1.  Picks one of the `m` completed datasets at random, takes its CML
    item thresholds and WLE person locations, and simulates a complete
    dataset of the same size by resampling the locations, as
    [`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md)
    does. A simulated dataset in which an item lacks a response category
    is discarded.

2.  Sets the cells that were missing in the real data
    (`mids_object$where`) to `NA`.

3.  Imputes it with
    [`mice::mice()`](https://amices.org/mice/reference/mice.html), using
    the settings stored in `mids_object`: `m`, `method`,
    `predictorMatrix` (or `formulas`), `visitSequence`, `blocks`,
    `post`, `blots`, `ignore`, and its number of iterations as `maxit`.
    Arguments passed on to the imputation methods, such as `donors = 3`,
    are taken from the `mice()` call stored in the object and evaluated
    where `RMitemInfitCutoffMI()` is called. For an object continued
    with
    [`mice::mice.mids()`](https://amices.org/mice/reference/mice.mids.html),
    only the arguments of the last call are stored, and only those are
    reused.

4.  Computes the conditional infit and outfit MSQ in each completed
    dataset and averages them over the imputations, as
    [`RMitemInfitMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitMI.md)
    does with the real data.

Imputation changes the pooled statistic: it varies more than infit on
complete data, and the imputation model can move it. A null simulated
from complete data, or one simulated within each completed dataset, has
neither property, and its corrected p-values reject too often. The
rebuilt null carries both. In simulations with `pmm`, `m = 5` and 25%
missing responses, missing completely at random or at random given a
fully observed item, the family-wise error rate of the Westfall-Young
corrected p-values in
[`RMitemInfitMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitMI.md)
was at the nominal 5%, for infit and for outfit. Other imputation
methods were not checked for error rates, nor were stronger
missing-at-random mechanisms or missingness that depends on the missing
values themselves. The simulation study, including power by imputation
method, is reported at
<https://pgmj.github.io/rasch_book/chapters/infit-mi.html>.

The missingness pattern is reused as it is, so in every simulated
dataset the same respondents miss the same items, whatever their
simulated responses. Auxiliary variables in the imputation model are not
supported, since the null would have to simulate them too.

The mice and iarm packages must be installed (they are in Suggests).

## Run time

Each iteration imputes a simulated dataset `m` times and fits the model
to every completed dataset, so the run time is roughly `iterations`
times one call to `mice()` plus `m` model fits. Most of it is `mice()`,
whose cost grows faster than the number of items and slowly with the
number of respondents. In the simulations above, the default 400
iterations took about 1.5 minutes on one core for 9 items with four
categories and 250 respondents, about 2 minutes for 500 respondents, and
about 4.5 minutes for 20 dichotomous items and 250 respondents (`pmm`,
`m = 5`, `maxit = 5`).
[`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md)
takes seconds for the same data. The time drops with the number of
parallel workers. A predictor matrix from
[`mice::quickpred()`](https://amices.org/mice/reference/quickpred.html)
makes each `mice()` call cheaper on long scales, and the null uses
whatever imputation model `mids_object` holds.

Fewer iterations (100 to 200) kept the error rate in the simulations,
but give p-values that vary more between seeds. Use them to explore, and
the default or more before reporting, in particular when an item's
p-value is close to `alpha`.

## References

Johansson, M. (2026). Simulation-based cutoffs for conditional item fit
in Rasch models: Iterations, multiplicity correction, and decision
stability. *PsyArXiv*.
[doi:10.31234/osf.io/7pqz4_v2](https://doi.org/10.31234/osf.io/7pqz4_v2)

## See also

[`RMitemInfitMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitMI.md)
for the pooled test,
[`RMitemInfitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitPlot.md)
to plot the simulated values,
[`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md)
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

# Null of the pooled statistic. Each iteration runs mice() once, so
# this is slow. Use the default 400 iterations in real analyses.
cutoff_mi <- RMitemInfitCutoffMI(imp, iterations = 20, parallel = FALSE,
                                 seed = 42)
cutoff_mi$item_cutoffs
#>    Item infit_low infit_high outfit_low outfit_high
#> 1 Item1 0.8409434   1.093099  0.7917679    1.134667
#> 2 Item2 0.8431684   1.211548  0.7977358    1.252624
#> 3 Item3 0.8457963   1.137114  0.8200061    1.192359
#> 4 Item4 0.8950624   1.150449  0.8717908    1.156629
#> 5 Item5 0.9374692   1.088286  0.8689555    1.178315
#> 6 Item6 0.8816757   1.090294  0.8350272    1.113038
#> 7 Item7 0.9396191   1.153335  0.9062446    1.216095
#> 8 Item8 0.8637153   1.093609  0.8231685    1.116565

# Corrected p-values with RMitemInfitMI()
RMitemInfitMI(imp, cutoff = cutoff_mi)
#> Bootstrap p-values are based on 20 iterations, below the recommended 400.
#> ℹ The family-wise error rate is controlled at any number of iterations. With few iterations the p-values are imprecise. Flags for items whose corrected p-value is close to the alpha level may change with the seed (see ?`easyRasch2-reproducibility`).
#> ℹ See Johansson (2026), doi:10.31234/osf.io/7pqz4_v2.
#> ℹ Raise `iterations` in RMitemInfitCutoffMI().
#> This message is displayed once per session.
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
# }
```
