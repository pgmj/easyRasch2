# Partial gamma local dependence

Computes the partial gamma coefficient for each pair of items, the
association between the two items given the rest score (the total score
minus one item of the pair), to assess local dependence. With the result
of
[`RMlocdepGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaCutoff.md),
it tests each pair against simulations, by default with a bootstrap
p-value corrected across pairs.

## Usage

``` r
RMlocdepGamma(
  data,
  cutoff = NULL,
  p_value = NULL,
  correction = c("fwer", "fdr_bh", "fdr_by", "none"),
  alpha = 0.05,
  output = "kable",
  n_pairs = NULL
)

# S3 method for class 'RMlocdepGamma'
print(x, ...)

# S3 method for class 'RMlocdepGamma'
knit_print(x, ...)
```

## Arguments

- data:

  A data.frame or matrix of item responses, items scored from 0. Missing
  values (`NA`) are allowed, but only complete cases are used, so at
  least one is needed.

- cutoff:

  Optional. Default `NULL`, the asymptotic test of
  [`iarm::partgam_LD()`](https://rdrr.io/pkg/iarm/man/partgam_LD.html).
  Either of:

  - The full result of
    [`RMlocdepGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaCutoff.md).
    This enables the bootstrap p-values (see `p_value`), and the caption
    reports the simulation settings.

  - Its `$pair_cutoffs` data.frame alone, with columns `Item1`, `Item2`,
    `gamma_low` and `gamma_high`. Pairs are flagged against the
    interval.

  Either adds the columns `Gamma_low`, `Gamma_high` and a logical
  `Flagged` (`TRUE` when the partial gamma is outside the simulated
  interval, or with p-values when the pair is flagged).

- p_value:

  Logical or `NULL`. Whether to flag on one-sided bootstrap p-values for
  excess positive local dependence (`p_gamma`, `padj_gamma`), as in
  [`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md).
  Each pair is tested once, on `gamma_pair`, the larger of its two
  rest-score directions, and the p-value is repeated in both tables. The
  asymptotic p-value and star columns are then dropped, and the
  simulated interval is kept as a reference. `NULL` (default) uses the
  p-values whenever `cutoff` is the full
  [`RMlocdepGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaCutoff.md)
  result, so a call without a cutoff keeps the asymptotic table. `FALSE`
  gives the behaviour before version 1.2.0. The interval is a poor
  decision rule, since over m pairs a width `w` gives a family-wise
  error rate of `1 - w^m` (Johansson, 2026).

- correction:

  Character. Correction of the bootstrap p-values across all pairs
  (before any `n_pairs` filter): `"fwer"` (default, Westfall-Young
  step-down), `"fdr_bh"`, `"fdr_by"` or `"none"`. Used only with
  p-values.

- alpha:

  Numeric in (0, 1). A pair is flagged when its corrected p-value is
  below `alpha`. Default `0.05`. Used only with p-values.

- output:

  Character. `"kable"` (default) for
  [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html) tables,
  or `"dataframe"`.

- n_pairs:

  Optional positive integer. Keeps only the `n_pairs` pairs with the
  largest absolute partial gamma in each table, largest first. Default
  `NULL`, all pairs in iarm's order. Values above the number of pairs
  keep all pairs.

- x:

  An `RMlocdepGamma` object (the kable output), for the print methods.

- ...:

  Not used by [`print()`](https://rdrr.io/r/base/print.html). Passed to
  [`knitr::asis_output()`](https://rdrr.io/pkg/knitr/man/asis_output.html)
  by `knit_print()`.

## Value

- `output = "kable"`: an object of class `"RMlocdepGamma"`, a list of
  two `knitr_kable` tables, `direction1` and `direction2`. In both, the
  rest score is the total score minus Item 2, and the two tables list
  each pair in its two orders, so together they cover both rest-score
  directions. The columns are "Item 1", "Item 2", "Partial gamma", "Adj.
  p-value (BH)" and "p-value sign." (stars, as iarm shows them), plus
  "Gamma low", "Gamma high" and "Flagged" with a `cutoff`. In the
  console the object prints the two tables one after the other, and in a
  Quarto or R Markdown chunk it renders as two tables.

- `output = "dataframe"`: a named list of two data.frames, `direction1`
  and `direction2`, with the columns `Item1`, `Item2`, `gamma`, `se`,
  `lower` and `upper` (95% Wald interval), `padj_bh`, `Significance` and
  `gamma_pair` (the larger of the pair's two directions). With a
  `cutoff`, also `gamma_low`, `gamma_high` and `Flagged`. With p-values,
  `padj_bh` and `Significance` are replaced by `p_gamma` and
  `padj_gamma`, the same for a pair in both tables.

## Details

**Statistic.** The partial gamma (Christensen, Kreiner & Mesbah, 2013)
measures the association between two items after controlling for the
rest score. Which item is subtracted from the total matters, so each
pair is computed in both directions, which gives the two tables. Values
near 0 indicate local independence, large positive values positive
dependence (the items share variance beyond the latent variable), and
large negative values negative dependence. The iarm package must be
installed (it is in Suggests).

**Asymptotic p-values.** The adjusted p-value is a Benjamini-Hochberg
adjustment, made by easyRasch2, of the p-values from
[`iarm::partgam_LD()`](https://rdrr.io/pkg/iarm/man/partgam_LD.html)
over all \\k(k-1)\\ tests in both directions. iarm's own adjusted column
is a Bonferroni correction whatever method is named, since iarm adjusts
one p-value at a time, so it is not used.

**Bootstrap p-values.** Each pair is tested once, on the larger of its
two directions (`gamma_pair`), against its simulated values
(`cutoff$results`, simulated under local independence and built from the
same maximum). The statistic is the deviation from the mean of the
observed and simulated values together, divided by their SD. The
uncorrected p is one-sided for excess positive dependence (redundancy,
as in
[`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md)),
`(1 + #\{t* >= t\}) / (B + 1)` for B simulated datasets, so it can be no
smaller than `1 / (B + 1)`. The interval still shows both bounds.
`correction = "fwer"` uses the Westfall-Young step-down over all pairs,
which uses the dependence between them (Westfall & Young, 1993,
Ferreira, 2024). It controls the family-wise error rate at any number of
iterations in
[`RMlocdepGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaCutoff.md).
Below 400 iterations a flag whose corrected p-value is close to the
alpha level may change with the seed (see
[easyRasch2-reproducibility](https://pgmj.github.io/easyRasch2/dev/reference/easyRasch2-reproducibility.md)),
and a message says so. Use 1000 to 2000 for a final analysis. Unlike the
asymptotic p-values, these are calibrated against simulations from the
Rasch model. They depend on the model and the sample size, and are
reported with the simulated interval, not instead of it.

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

Christensen, K. B., Kreiner, S. & Mesbah, M. (Eds.) (2013). *Rasch
Models in Health*, pp. 133–135. ISTE & Wiley.
[doi:10.1002/9781118574454](https://doi.org/10.1002/9781118574454)

Ferreira, J. A. (2024). Methods of testing a 'small' or 'moderate'
number of hypotheses simultaneously. *Journal of Statistical Theory and
Practice, 19*(1), 6.
[doi:10.1007/s42519-024-00412-4](https://doi.org/10.1007/s42519-024-00412-4)

Johansson, M. (2026). Simulation-based cutoffs for conditional item fit
in Rasch models: Iterations, multiplicity correction, and decision
stability. *PsyArXiv*.
[doi:10.31234/osf.io/7pqz4_v2](https://doi.org/10.31234/osf.io/7pqz4_v2)

Westfall, P. H., & Young, S. S. (1993). *Resampling-Based Multiple
Testing*. Wiley.

## See also

[`RMlocdepGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaCutoff.md)
for the simulations,
[`RMlocdepGammaPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaPlot.md)
for the plot,
[`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md)
for \\Q_3\\.

## Examples

``` r
# \donttest{
set.seed(42)
sim_data <- as.data.frame(
  matrix(sample(0:1, 200 * 10, replace = TRUE), nrow = 200, ncol = 10)
)
colnames(sim_data) <- paste0("Item", 1:10)

# Default kable output
RMlocdepGamma(sim_data)
#> 
#> 
#> Table: Partial gamma LD analysis. n = 200 respondents. Positive gamma indicates positive local dependence between items. Direction 1: rest score = total - Item2.
#> 
#> |Item 1 |Item 2 | Partial gamma| Adj. p-value (BH)|p-value sign. | Gamma pair (max)|
#> |:------|:------|-------------:|-----------------:|:-------------|----------------:|
#> |Item1  |Item2  |         0.320|             0.385|              |            0.320|
#> |Item1  |Item3  |        -0.143|             0.699|              |           -0.143|
#> |Item1  |Item4  |        -0.069|             0.953|              |           -0.069|
#> |Item1  |Item5  |        -0.153|             0.699|              |           -0.152|
#> |Item1  |Item6  |        -0.031|             0.953|              |           -0.031|
#> |Item1  |Item7  |        -0.163|             0.699|              |           -0.116|
#> |Item1  |Item8  |         0.191|             0.600|              |            0.237|
#> |Item1  |Item9  |         0.124|             0.757|              |            0.193|
#> |Item1  |Item10 |        -0.039|             0.953|              |           -0.039|
#> |Item2  |Item3  |        -0.206|             0.600|              |           -0.206|
#> |Item2  |Item4  |        -0.202|             0.600|              |           -0.202|
#> |Item2  |Item5  |         0.058|             0.953|              |            0.058|
#> |Item2  |Item6  |         0.025|             0.953|              |            0.025|
#> |Item2  |Item7  |        -0.230|             0.600|              |           -0.195|
#> |Item2  |Item8  |         0.150|             0.699|              |            0.220|
#> |Item2  |Item9  |         0.154|             0.699|              |            0.199|
#> |Item2  |Item10 |         0.024|             0.953|              |            0.024|
#> |Item3  |Item4  |         0.021|             0.953|              |            0.021|
#> |Item3  |Item5  |         0.190|             0.600|              |            0.201|
#> |Item3  |Item6  |        -0.143|             0.699|              |           -0.143|
#> |Item3  |Item7  |         0.086|             0.939|              |            0.211|
#> |Item3  |Item8  |        -0.042|             0.953|              |            0.024|
#> |Item3  |Item9  |        -0.074|             0.953|              |           -0.008|
#> |Item3  |Item10 |         0.221|             0.600|              |            0.221|
#> |Item4  |Item5  |        -0.024|             0.953|              |            0.021|
#> |Item4  |Item6  |         0.224|             0.600|              |            0.224|
#> |Item4  |Item7  |         0.333|             0.312|              |            0.428|
#> |Item4  |Item8  |        -0.406|             0.153|              |           -0.319|
#> |Item4  |Item9  |        -0.153|             0.699|              |           -0.071|
#> |Item4  |Item10 |        -0.084|             0.937|              |           -0.084|
#> |Item5  |Item6  |        -0.136|             0.705|              |           -0.136|
#> |Item5  |Item7  |         0.157|             0.699|              |            0.218|
#> |Item5  |Item8  |         0.130|             0.732|              |            0.152|
#> |Item5  |Item9  |        -0.348|             0.312|              |           -0.256|
#> |Item5  |Item10 |         0.014|             0.974|              |            0.014|
#> |Item6  |Item7  |         0.004|             0.988|              |            0.093|
#> |Item6  |Item8  |        -0.133|             0.710|              |           -0.022|
#> |Item6  |Item9  |         0.062|             0.953|              |            0.218|
#> |Item6  |Item10 |        -0.243|             0.600|              |           -0.235|
#> |Item7  |Item8  |        -0.198|             0.600|              |           -0.198|
#> |Item7  |Item9  |        -0.005|             0.988|              |           -0.001|
#> |Item7  |Item10 |         0.021|             0.953|              |            0.021|
#> |Item8  |Item9  |         0.301|             0.390|              |            0.357|
#> |Item8  |Item10 |         0.045|             0.953|              |            0.045|
#> |Item9  |Item10 |         0.036|             0.953|              |            0.036|
#> 
#> 
#> 
#> Table: Partial gamma LD analysis. n = 200 respondents. Positive gamma indicates positive local dependence between items. Direction 2: rest score = total - Item2 (item pairs shown in the reverse order to direction 1).
#> 
#> |Item 1 |Item 2 | Partial gamma| Adj. p-value (BH)|p-value sign. | Gamma pair (max)|
#> |:------|:------|-------------:|-----------------:|:-------------|----------------:|
#> |Item2  |Item1  |         0.300|             0.390|              |            0.320|
#> |Item3  |Item1  |        -0.158|             0.699|              |           -0.143|
#> |Item3  |Item2  |        -0.230|             0.600|              |           -0.206|
#> |Item4  |Item1  |        -0.141|             0.699|              |           -0.069|
#> |Item4  |Item2  |        -0.263|             0.600|              |           -0.202|
#> |Item4  |Item3  |        -0.042|             0.953|              |            0.021|
#> |Item5  |Item1  |        -0.152|             0.699|              |           -0.152|
#> |Item5  |Item2  |         0.039|             0.953|              |            0.058|
#> |Item5  |Item3  |         0.201|             0.600|              |            0.201|
#> |Item5  |Item4  |         0.021|             0.953|              |            0.021|
#> |Item6  |Item1  |        -0.102|             0.865|              |           -0.031|
#> |Item6  |Item2  |        -0.063|             0.953|              |            0.025|
#> |Item6  |Item3  |        -0.208|             0.600|              |           -0.143|
#> |Item6  |Item4  |         0.206|             0.600|              |            0.224|
#> |Item6  |Item5  |        -0.201|             0.600|              |           -0.136|
#> |Item7  |Item1  |        -0.116|             0.822|              |           -0.116|
#> |Item7  |Item2  |        -0.195|             0.600|              |           -0.195|
#> |Item7  |Item3  |         0.211|             0.600|              |            0.211|
#> |Item7  |Item4  |         0.428|             0.126|              |            0.428|
#> |Item7  |Item5  |         0.218|             0.600|              |            0.218|
#> |Item7  |Item6  |         0.093|             0.919|              |            0.093|
#> |Item8  |Item1  |         0.237|             0.600|              |            0.237|
#> |Item8  |Item2  |         0.220|             0.600|              |            0.220|
#> |Item8  |Item3  |         0.024|             0.953|              |            0.024|
#> |Item8  |Item4  |        -0.319|             0.390|              |           -0.319|
#> |Item8  |Item5  |         0.152|             0.699|              |            0.152|
#> |Item8  |Item6  |        -0.022|             0.953|              |           -0.022|
#> |Item8  |Item7  |        -0.222|             0.600|              |           -0.198|
#> |Item9  |Item1  |         0.193|             0.600|              |            0.193|
#> |Item9  |Item2  |         0.199|             0.600|              |            0.199|
#> |Item9  |Item3  |        -0.008|             0.988|              |           -0.008|
#> |Item9  |Item4  |        -0.071|             0.953|              |           -0.071|
#> |Item9  |Item5  |        -0.256|             0.600|              |           -0.256|
#> |Item9  |Item6  |         0.218|             0.600|              |            0.218|
#> |Item9  |Item7  |        -0.001|             0.994|              |           -0.001|
#> |Item9  |Item8  |         0.357|             0.312|              |            0.357|
#> |Item10 |Item1  |        -0.071|             0.953|              |           -0.039|
#> |Item10 |Item2  |        -0.023|             0.953|              |            0.024|
#> |Item10 |Item3  |         0.176|             0.648|              |            0.221|
#> |Item10 |Item4  |        -0.088|             0.919|              |           -0.084|
#> |Item10 |Item5  |        -0.029|             0.953|              |            0.014|
#> |Item10 |Item6  |        -0.235|             0.600|              |           -0.235|
#> |Item10 |Item7  |        -0.040|             0.953|              |            0.021|
#> |Item10 |Item8  |        -0.047|             0.953|              |            0.045|
#> |Item10 |Item9  |        -0.069|             0.953|              |            0.036|

# Return as data.frame list
RMlocdepGamma(sim_data, output = "dataframe")
#> $direction1
#>    Item1  Item2        gamma        se       lower       upper   padj_bh
#> 1  Item1  Item2  0.319681456 0.1432970  0.03882458  0.60053833 0.3853144
#> 2  Item1  Item3 -0.143187067 0.1606749 -0.45810418  0.17173004 0.6990814
#> 3  Item1  Item4 -0.069478908 0.1591124 -0.38133356  0.24237574 0.9529731
#> 4  Item1  Item5 -0.152585120 0.1603455 -0.46685651  0.16168627 0.6990369
#> 5  Item1  Item6 -0.031210986 0.1609887 -0.34674305  0.28432107 0.9529731
#> 6  Item1  Item7 -0.163240629 0.1588380 -0.47455731  0.14807605 0.6990369
#> 7  Item1  Item8  0.190697674 0.1542705 -0.11166703  0.49306238 0.5997598
#> 8  Item1  Item9  0.124413146 0.1601356 -0.18944683  0.43827312 0.7566988
#> 9  Item1 Item10 -0.039190898 0.1606385 -0.35403655  0.27565475 0.9529731
#> 10 Item2  Item3 -0.205542725 0.1585150 -0.51622650  0.10514105 0.5997598
#> 11 Item2  Item4 -0.202469136 0.1546746 -0.50562571  0.10068744 0.5997598
#> 12 Item2  Item5  0.057692308 0.1588853 -0.25371708  0.36910170 0.9529731
#> 13 Item2  Item6  0.024937656 0.1596142 -0.28790040  0.33777571 0.9529731
#> 14 Item2  Item7 -0.230024213 0.1584601 -0.54060033  0.08055190 0.5997598
#> 15 Item2  Item8  0.150057274 0.1603992 -0.16431942  0.46443397 0.6990369
#> 16 Item2  Item9  0.153846154 0.1591964 -0.15817299  0.46586530 0.6990369
#> 17 Item2 Item10  0.023839398 0.1612274 -0.29216056  0.33983935 0.9529731
#> 18 Item3  Item4  0.020737327 0.1650756 -0.30280487  0.34427953 0.9529731
#> 19 Item3  Item5  0.190424374 0.1569296 -0.11715197  0.49800072 0.5997598
#> 20 Item3  Item6 -0.142857143 0.1577938 -0.45212740  0.16641312 0.6990814
#> 21 Item3  Item7  0.085653105 0.1656989 -0.23911086  0.41041707 0.9391220
#> 22 Item3  Item8 -0.042222222 0.1687135 -0.37289469  0.28845025 0.9529731
#> 23 Item3  Item9 -0.074398249 0.1659882 -0.39972914  0.25093264 0.9529731
#> 24 Item3 Item10  0.220689655 0.1571460 -0.08731083  0.52869014 0.5997598
#> 25 Item4  Item5 -0.024390244 0.1543578 -0.32692592  0.27814543 0.9529731
#> 26 Item4  Item6  0.223609535 0.1476403 -0.06576015  0.51297922 0.5997598
#> 27 Item4  Item7  0.332624867 0.1397878  0.05864578  0.60660395 0.3120520
#> 28 Item4  Item8 -0.405895692 0.1385430 -0.67743505 -0.13435633 0.1526584
#> 29 Item4  Item9 -0.152542373 0.1561449 -0.45858075  0.15349601 0.6990369
#> 30 Item4 Item10 -0.083839611 0.1570041 -0.39156194  0.22388271 0.9368590
#> 31 Item5  Item6 -0.135678392 0.1558843 -0.44120610  0.16984931 0.7054780
#> 32 Item5  Item7  0.157417894 0.1534992 -0.14343499  0.45827078 0.6990369
#> 33 Item5  Item8  0.129807692 0.1592747 -0.18236496  0.44198034 0.7324880
#> 34 Item5  Item9 -0.348182884 0.1462168 -0.63476249 -0.06160328 0.3120520
#> 35 Item5 Item10  0.013836478 0.1581814 -0.29619341  0.32386636 0.9735658
#> 36 Item6  Item7  0.004484305 0.1586812 -0.30652521  0.31549382 0.9884376
#> 37 Item6  Item8 -0.133409350 0.1567139 -0.44056304  0.17374434 0.7102928
#> 38 Item6  Item9  0.061728395 0.1577577 -0.24747098  0.37092777 0.9529731
#> 39 Item6 Item10 -0.243309002 0.1478988 -0.53318525  0.04656724 0.5997598
#> 40 Item7  Item8 -0.197916667 0.1660299 -0.52332928  0.12749595 0.5997598
#> 41 Item7  Item9 -0.004926108 0.1665351 -0.33132891  0.32147669 0.9884376
#> 42 Item7 Item10  0.021276596 0.1652290 -0.30256636  0.34511955 0.9529731
#> 43 Item8  Item9  0.301478953 0.1460257  0.01527382  0.58768409 0.3896458
#> 44 Item8 Item10  0.044973545 0.1601356 -0.26888653  0.35883362 0.9529731
#> 45 Item9 Item10  0.035761589 0.1655990 -0.28880658  0.36032976 0.9529731
#>    Significance   gamma_pair
#> 1                0.319681456
#> 2               -0.143187067
#> 3               -0.069478908
#> 4               -0.151515152
#> 5               -0.031210986
#> 6               -0.116219668
#> 7                0.236714976
#> 8                0.193026152
#> 9               -0.039190898
#> 10              -0.205542725
#> 11              -0.202469136
#> 12               0.057692308
#> 13               0.024937656
#> 14              -0.194936709
#> 15               0.219927096
#> 16               0.198589894
#> 17               0.023839398
#> 18               0.020737327
#> 19               0.200878156
#> 20              -0.142857143
#> 21               0.211469534
#> 22               0.023752969
#> 23              -0.008206331
#> 24               0.220689655
#> 25               0.020656136
#> 26               0.223609535
#> 27               0.428246014
#> 28              -0.318595579
#> 29              -0.070631970
#> 30              -0.083839611
#> 31              -0.135678392
#> 32               0.218116806
#> 33               0.151960784
#> 34              -0.255689424
#> 35               0.013836478
#> 36               0.092682927
#> 37              -0.021879022
#> 38               0.217503218
#> 39              -0.234932349
#> 40              -0.197916667
#> 41              -0.001236094
#> 42               0.021276596
#> 43               0.357058126
#> 44               0.044973545
#> 45               0.035761589
#> 
#> $direction2
#>     Item1 Item2        gamma        se       lower       upper   padj_bh
#> 1   Item2 Item1  0.300448430 0.1445592  0.01711755  0.58377931 0.3896458
#> 2   Item3 Item1 -0.157775255 0.1605048 -0.47235893  0.15680842 0.6990369
#> 3   Item3 Item2 -0.229563270 0.1562271 -0.53576281  0.07663627 0.5997598
#> 4   Item4 Item1 -0.140893471 0.1563189 -0.44727290  0.16548596 0.6990814
#> 5   Item4 Item2 -0.263397948 0.1494361 -0.55628727  0.02949137 0.5997598
#> 6   Item4 Item3 -0.042162162 0.1614684 -0.35863443  0.27431010 0.9529731
#> 7   Item5 Item1 -0.151515152 0.1616437 -0.46833104  0.16530074 0.6990369
#> 8   Item5 Item2  0.038961039 0.1611175 -0.27682347  0.35474555 0.9529731
#> 9   Item5 Item3  0.200878156 0.1537484 -0.10046312  0.50221943 0.5997598
#> 10  Item5 Item4  0.020656136 0.1569318 -0.28692454  0.32823681 0.9529731
#> 11  Item6 Item1 -0.101851852 0.1579840 -0.41149479  0.20779109 0.8652056
#> 12  Item6 Item2 -0.062713797 0.1573442 -0.37110274  0.24567514 0.9529731
#> 13  Item6 Item3 -0.208287895 0.1535339 -0.50920875  0.09263296 0.5997598
#> 14  Item6 Item4  0.205816555 0.1502536 -0.08867500  0.50030811 0.5997598
#> 15  Item6 Item5 -0.200929152 0.1506350 -0.49616836  0.09431005 0.5997598
#> 16  Item7 Item1 -0.116219668 0.1659714 -0.44151768  0.20907835 0.8215099
#> 17  Item7 Item2 -0.194936709 0.1632885 -0.51497633  0.12510292 0.5997598
#> 18  Item7 Item3  0.211469534 0.1597576 -0.10164965  0.52458872 0.5997598
#> 19  Item7 Item4  0.428246014 0.1340087  0.16559385  0.69089817 0.1255607
#> 20  Item7 Item5  0.218116806 0.1526861 -0.08114249  0.51737611 0.5997598
#> 21  Item7 Item6  0.092682927 0.1596508 -0.22022694  0.40559279 0.9185262
#> 22  Item8 Item1  0.236714976 0.1523104 -0.06180795  0.53523790 0.5997598
#> 23  Item8 Item2  0.219927096 0.1554129 -0.08467656  0.52453075 0.5997598
#> 24  Item8 Item3  0.023752969 0.1650663 -0.29977106  0.34727699 0.9529731
#> 25  Item8 Item4 -0.318595579 0.1504600 -0.61349172 -0.02369943 0.3896458
#> 26  Item8 Item5  0.151960784 0.1559234 -0.15364344  0.45756501 0.6990369
#> 27  Item8 Item6 -0.021879022 0.1610349 -0.33750169  0.29374365 0.9529731
#> 28  Item8 Item7 -0.222222222 0.1610302 -0.53783558  0.09339114 0.5997598
#> 29  Item9 Item1  0.193026152 0.1589923 -0.11859311  0.50464542 0.5997598
#> 30  Item9 Item2  0.198589894 0.1594713 -0.11396802  0.51114781 0.5997598
#> 31  Item9 Item3 -0.008206331 0.1676919 -0.33687651  0.32046385 0.9884376
#> 32  Item9 Item4 -0.070631970 0.1628262 -0.38976550  0.24850156 0.9529731
#> 33  Item9 Item5 -0.255689424 0.1569567 -0.56331899  0.05194014 0.5997598
#> 34  Item9 Item6  0.217503218 0.1563077 -0.08885421  0.52386065 0.5997598
#> 35  Item9 Item7 -0.001236094 0.1664800 -0.32753090  0.32505872 0.9940759
#> 36  Item9 Item8  0.357058126 0.1457329  0.07142697  0.64268928 0.3120520
#> 37 Item10 Item1 -0.070904645 0.1597779 -0.38406353  0.24225423 0.9529731
#> 38 Item10 Item2 -0.022754491 0.1604775 -0.33728468  0.29177570 0.9529731
#> 39 Item10 Item3  0.176079734 0.1560401 -0.12975315  0.48191262 0.6478496
#> 40 Item10 Item4 -0.088270859 0.1560097 -0.39404435  0.21750263 0.9185262
#> 41 Item10 Item5 -0.028915663 0.1560887 -0.33484397  0.27701264 0.9529731
#> 42 Item10 Item6 -0.234932349 0.1488034 -0.52658173  0.05671703 0.5997598
#> 43 Item10 Item7 -0.040000000 0.1595171 -0.35264769  0.27264769 0.9529731
#> 44 Item10 Item8 -0.047044632 0.1605876 -0.36179047  0.26770120 0.9529731
#> 45 Item10 Item9 -0.069047619 0.1606941 -0.38400232  0.24590708 0.9529731
#>    Significance   gamma_pair
#> 1                0.319681456
#> 2               -0.143187067
#> 3               -0.205542725
#> 4               -0.069478908
#> 5               -0.202469136
#> 6                0.020737327
#> 7               -0.151515152
#> 8                0.057692308
#> 9                0.200878156
#> 10               0.020656136
#> 11              -0.031210986
#> 12               0.024937656
#> 13              -0.142857143
#> 14               0.223609535
#> 15              -0.135678392
#> 16              -0.116219668
#> 17              -0.194936709
#> 18               0.211469534
#> 19               0.428246014
#> 20               0.218116806
#> 21               0.092682927
#> 22               0.236714976
#> 23               0.219927096
#> 24               0.023752969
#> 25              -0.318595579
#> 26               0.151960784
#> 27              -0.021879022
#> 28              -0.197916667
#> 29               0.193026152
#> 30               0.198589894
#> 31              -0.008206331
#> 32              -0.070631970
#> 33              -0.255689424
#> 34               0.217503218
#> 35              -0.001236094
#> 36               0.357058126
#> 37              -0.039190898
#> 38               0.023839398
#> 39               0.220689655
#> 40              -0.083839611
#> 41               0.013836478
#> 42              -0.234932349
#> 43               0.021276596
#> 44               0.044973545
#> 45               0.035761589
#> 
# }
# \donttest{
# Simulation-based cutoffs (use 1000 or more iterations in real analyses)
cutoff_res <- RMlocdepGammaCutoff(sim_data, iterations = 100,
                                  parallel = FALSE, seed = 42)
RMlocdepGamma(sim_data, cutoff = cutoff_res)
#> Bootstrap p-values are based on 100 iterations, below the recommended 400.
#> ℹ The family-wise error rate is controlled at any number of iterations. With few iterations the p-values are imprecise. Flags for item pairs whose corrected p-value is close to the alpha level may change with the seed (see ?`easyRasch2-reproducibility`).
#> ℹ See Johansson (2026), doi:10.31234/osf.io/7pqz4_v2.
#> ℹ Raise `iterations` in RMlocdepGammaCutoff().
#> This message is displayed once per session.
#> 
#> 
#> Table: Partial gamma LD analysis. n = 200 respondents. One-sided bootstrap p-values for excess positive LD from 100 iterations, computed on Gamma pair (max), the larger of the pair's two conditioning directions, and repeated across both tables (replacing the asymptotic p-values). Multiplicity correction: Westfall-Young step-down (FWER). Flagged at padj < 0.05. p-values cannot be smaller than 1/(100+1) = 0.0099. The interval is shown as description and is not the decision rule, so a pair below the lower bound is not flagged. This is below the recommended 400. The family-wise error rate is controlled at any number of iterations. Flags for item pairs whose corrected p-value is close to the alpha level may change with the seed, so use 1000 to 2000 for a final analysis (Johansson, 2026). Direction 1: rest score = total - Item2.
#> 
#> |Item 1 |Item 2 | Partial gamma| Gamma pair (max)| Gamma low| Gamma high|      p| p (adj)|Flagged |
#> |:------|:------|-------------:|----------------:|---------:|----------:|------:|-------:|:-------|
#> |Item1  |Item2  |         0.320|            0.320|    -0.278|      0.320| 0.0198|  0.6931|FALSE   |
#> |Item1  |Item3  |        -0.143|           -0.143|    -0.257|      0.384| 0.8812|  1.0000|FALSE   |
#> |Item1  |Item4  |        -0.069|           -0.069|    -0.227|      0.326| 0.7228|  1.0000|FALSE   |
#> |Item1  |Item5  |        -0.153|           -0.152|    -0.311|      0.354| 0.8317|  1.0000|FALSE   |
#> |Item1  |Item6  |        -0.031|           -0.031|    -0.268|      0.330| 0.7030|  1.0000|FALSE   |
#> |Item1  |Item7  |        -0.163|           -0.116|    -0.209|      0.295| 0.8713|  1.0000|FALSE   |
#> |Item1  |Item8  |         0.191|            0.237|    -0.317|      0.305| 0.1683|  0.9901|FALSE   |
#> |Item1  |Item9  |         0.124|            0.193|    -0.271|      0.380| 0.1485|  0.9901|FALSE   |
#> |Item1  |Item10 |        -0.039|           -0.039|    -0.271|      0.296| 0.6634|  1.0000|FALSE   |
#> |Item2  |Item3  |        -0.206|           -0.206|    -0.261|      0.369| 0.9109|  1.0000|FALSE   |
#> |Item2  |Item4  |        -0.202|           -0.202|    -0.214|      0.338| 0.9604|  1.0000|FALSE   |
#> |Item2  |Item5  |         0.058|            0.058|    -0.197|      0.418| 0.5545|  1.0000|FALSE   |
#> |Item2  |Item6  |         0.025|            0.025|    -0.320|      0.293| 0.6238|  1.0000|FALSE   |
#> |Item2  |Item7  |        -0.230|           -0.195|    -0.358|      0.402| 0.8218|  1.0000|FALSE   |
#> |Item2  |Item8  |         0.150|            0.220|    -0.268|      0.358| 0.1386|  0.9901|FALSE   |
#> |Item2  |Item9  |         0.154|            0.199|    -0.342|      0.269| 0.1386|  0.9901|FALSE   |
#> |Item2  |Item10 |         0.024|            0.024|    -0.289|      0.298| 0.4653|  1.0000|FALSE   |
#> |Item3  |Item4  |         0.021|            0.021|    -0.250|      0.322| 0.5248|  1.0000|FALSE   |
#> |Item3  |Item5  |         0.190|            0.201|    -0.291|      0.259| 0.1287|  0.9901|FALSE   |
#> |Item3  |Item6  |        -0.143|           -0.143|    -0.336|      0.354| 0.8020|  1.0000|FALSE   |
#> |Item3  |Item7  |         0.086|            0.211|    -0.342|      0.375| 0.2079|  0.9901|FALSE   |
#> |Item3  |Item8  |        -0.042|            0.024|    -0.345|      0.333| 0.5248|  1.0000|FALSE   |
#> |Item3  |Item9  |        -0.074|           -0.008|    -0.232|      0.331| 0.5941|  1.0000|FALSE   |
#> |Item3  |Item10 |         0.221|            0.221|    -0.224|      0.444| 0.1386|  0.9901|FALSE   |
#> |Item4  |Item5  |        -0.024|            0.021|    -0.292|      0.390| 0.4455|  1.0000|FALSE   |
#> |Item4  |Item6  |         0.224|            0.224|    -0.209|      0.417| 0.1188|  0.9901|FALSE   |
#> |Item4  |Item7  |         0.333|            0.428|    -0.356|      0.289| 0.0198|  0.2871|FALSE   |
#> |Item4  |Item8  |        -0.406|           -0.319|    -0.223|      0.356| 0.9901|  1.0000|FALSE   |
#> |Item4  |Item9  |        -0.153|           -0.071|    -0.349|      0.261| 0.6931|  1.0000|FALSE   |
#> |Item4  |Item10 |        -0.084|           -0.084|    -0.274|      0.338| 0.7426|  1.0000|FALSE   |
#> |Item5  |Item6  |        -0.136|           -0.136|    -0.263|      0.303| 0.8614|  1.0000|FALSE   |
#> |Item5  |Item7  |         0.157|            0.218|    -0.253|      0.326| 0.1089|  0.9901|FALSE   |
#> |Item5  |Item8  |         0.130|            0.152|    -0.330|      0.328| 0.1881|  1.0000|FALSE   |
#> |Item5  |Item9  |        -0.348|           -0.256|    -0.267|      0.365| 0.9604|  1.0000|FALSE   |
#> |Item5  |Item10 |         0.014|            0.014|    -0.253|      0.320| 0.4554|  1.0000|FALSE   |
#> |Item6  |Item7  |         0.004|            0.093|    -0.247|      0.398| 0.3069|  1.0000|FALSE   |
#> |Item6  |Item8  |        -0.133|           -0.022|    -0.213|      0.350| 0.6733|  1.0000|FALSE   |
#> |Item6  |Item9  |         0.062|            0.218|    -0.244|      0.397| 0.1089|  0.9901|FALSE   |
#> |Item6  |Item10 |        -0.243|           -0.235|    -0.238|      0.350| 0.9703|  1.0000|FALSE   |
#> |Item7  |Item8  |        -0.198|           -0.198|    -0.346|      0.295| 0.8911|  1.0000|FALSE   |
#> |Item7  |Item9  |        -0.005|           -0.001|    -0.269|      0.336| 0.5842|  1.0000|FALSE   |
#> |Item7  |Item10 |         0.021|            0.021|    -0.204|      0.308| 0.5347|  1.0000|FALSE   |
#> |Item8  |Item9  |         0.301|            0.357|    -0.259|      0.316| 0.0198|  0.6040|FALSE   |
#> |Item8  |Item10 |         0.045|            0.045|    -0.267|      0.375| 0.4752|  1.0000|FALSE   |
#> |Item9  |Item10 |         0.036|            0.036|    -0.264|      0.302| 0.4851|  1.0000|FALSE   |
#> 
#> 
#> 
#> Table: Partial gamma LD analysis. n = 200 respondents. One-sided bootstrap p-values for excess positive LD from 100 iterations, computed on Gamma pair (max), the larger of the pair's two conditioning directions, and repeated across both tables (replacing the asymptotic p-values). Multiplicity correction: Westfall-Young step-down (FWER). Flagged at padj < 0.05. p-values cannot be smaller than 1/(100+1) = 0.0099. The interval is shown as description and is not the decision rule, so a pair below the lower bound is not flagged. This is below the recommended 400. The family-wise error rate is controlled at any number of iterations. Flags for item pairs whose corrected p-value is close to the alpha level may change with the seed, so use 1000 to 2000 for a final analysis (Johansson, 2026). Direction 2: rest score = total - Item2 (item pairs shown in the reverse order to direction 1).
#> 
#> |Item 1 |Item 2 | Partial gamma| Gamma pair (max)| Gamma low| Gamma high|      p| p (adj)|Flagged |
#> |:------|:------|-------------:|----------------:|---------:|----------:|------:|-------:|:-------|
#> |Item2  |Item1  |         0.300|            0.320|    -0.278|      0.320| 0.0198|  0.6931|FALSE   |
#> |Item3  |Item1  |        -0.158|           -0.143|    -0.257|      0.384| 0.8812|  1.0000|FALSE   |
#> |Item3  |Item2  |        -0.230|           -0.206|    -0.261|      0.369| 0.9109|  1.0000|FALSE   |
#> |Item4  |Item1  |        -0.141|           -0.069|    -0.227|      0.326| 0.7228|  1.0000|FALSE   |
#> |Item4  |Item2  |        -0.263|           -0.202|    -0.214|      0.338| 0.9604|  1.0000|FALSE   |
#> |Item4  |Item3  |        -0.042|            0.021|    -0.250|      0.322| 0.5248|  1.0000|FALSE   |
#> |Item5  |Item1  |        -0.152|           -0.152|    -0.311|      0.354| 0.8317|  1.0000|FALSE   |
#> |Item5  |Item2  |         0.039|            0.058|    -0.197|      0.418| 0.5545|  1.0000|FALSE   |
#> |Item5  |Item3  |         0.201|            0.201|    -0.291|      0.259| 0.1287|  0.9901|FALSE   |
#> |Item5  |Item4  |         0.021|            0.021|    -0.292|      0.390| 0.4455|  1.0000|FALSE   |
#> |Item6  |Item1  |        -0.102|           -0.031|    -0.268|      0.330| 0.7030|  1.0000|FALSE   |
#> |Item6  |Item2  |        -0.063|            0.025|    -0.320|      0.293| 0.6238|  1.0000|FALSE   |
#> |Item6  |Item3  |        -0.208|           -0.143|    -0.336|      0.354| 0.8020|  1.0000|FALSE   |
#> |Item6  |Item4  |         0.206|            0.224|    -0.209|      0.417| 0.1188|  0.9901|FALSE   |
#> |Item6  |Item5  |        -0.201|           -0.136|    -0.263|      0.303| 0.8614|  1.0000|FALSE   |
#> |Item7  |Item1  |        -0.116|           -0.116|    -0.209|      0.295| 0.8713|  1.0000|FALSE   |
#> |Item7  |Item2  |        -0.195|           -0.195|    -0.358|      0.402| 0.8218|  1.0000|FALSE   |
#> |Item7  |Item3  |         0.211|            0.211|    -0.342|      0.375| 0.2079|  0.9901|FALSE   |
#> |Item7  |Item4  |         0.428|            0.428|    -0.356|      0.289| 0.0198|  0.2871|FALSE   |
#> |Item7  |Item5  |         0.218|            0.218|    -0.253|      0.326| 0.1089|  0.9901|FALSE   |
#> |Item7  |Item6  |         0.093|            0.093|    -0.247|      0.398| 0.3069|  1.0000|FALSE   |
#> |Item8  |Item1  |         0.237|            0.237|    -0.317|      0.305| 0.1683|  0.9901|FALSE   |
#> |Item8  |Item2  |         0.220|            0.220|    -0.268|      0.358| 0.1386|  0.9901|FALSE   |
#> |Item8  |Item3  |         0.024|            0.024|    -0.345|      0.333| 0.5248|  1.0000|FALSE   |
#> |Item8  |Item4  |        -0.319|           -0.319|    -0.223|      0.356| 0.9901|  1.0000|FALSE   |
#> |Item8  |Item5  |         0.152|            0.152|    -0.330|      0.328| 0.1881|  1.0000|FALSE   |
#> |Item8  |Item6  |        -0.022|           -0.022|    -0.213|      0.350| 0.6733|  1.0000|FALSE   |
#> |Item8  |Item7  |        -0.222|           -0.198|    -0.346|      0.295| 0.8911|  1.0000|FALSE   |
#> |Item9  |Item1  |         0.193|            0.193|    -0.271|      0.380| 0.1485|  0.9901|FALSE   |
#> |Item9  |Item2  |         0.199|            0.199|    -0.342|      0.269| 0.1386|  0.9901|FALSE   |
#> |Item9  |Item3  |        -0.008|           -0.008|    -0.232|      0.331| 0.5941|  1.0000|FALSE   |
#> |Item9  |Item4  |        -0.071|           -0.071|    -0.349|      0.261| 0.6931|  1.0000|FALSE   |
#> |Item9  |Item5  |        -0.256|           -0.256|    -0.267|      0.365| 0.9604|  1.0000|FALSE   |
#> |Item9  |Item6  |         0.218|            0.218|    -0.244|      0.397| 0.1089|  0.9901|FALSE   |
#> |Item9  |Item7  |        -0.001|           -0.001|    -0.269|      0.336| 0.5842|  1.0000|FALSE   |
#> |Item9  |Item8  |         0.357|            0.357|    -0.259|      0.316| 0.0198|  0.6040|FALSE   |
#> |Item10 |Item1  |        -0.071|           -0.039|    -0.271|      0.296| 0.6634|  1.0000|FALSE   |
#> |Item10 |Item2  |        -0.023|            0.024|    -0.289|      0.298| 0.4653|  1.0000|FALSE   |
#> |Item10 |Item3  |         0.176|            0.221|    -0.224|      0.444| 0.1386|  0.9901|FALSE   |
#> |Item10 |Item4  |        -0.088|           -0.084|    -0.274|      0.338| 0.7426|  1.0000|FALSE   |
#> |Item10 |Item5  |        -0.029|            0.014|    -0.253|      0.320| 0.4554|  1.0000|FALSE   |
#> |Item10 |Item6  |        -0.235|           -0.235|    -0.238|      0.350| 0.9703|  1.0000|FALSE   |
#> |Item10 |Item7  |        -0.040|            0.021|    -0.204|      0.308| 0.5347|  1.0000|FALSE   |
#> |Item10 |Item8  |        -0.047|            0.045|    -0.267|      0.375| 0.4752|  1.0000|FALSE   |
#> |Item10 |Item9  |        -0.069|            0.036|    -0.264|      0.302| 0.4851|  1.0000|FALSE   |

# Bootstrap p-values with family-wise (Westfall-Young) correction
# (use iterations >= 1000 in real analyses for stable p-values)
RMlocdepGamma(sim_data, cutoff = cutoff_res, p_value = TRUE,
              output = "dataframe")
#> $direction1
#>    Item1  Item2        gamma   gamma_pair        se       lower       upper
#> 1  Item1  Item2  0.319681456  0.319681456 0.1432970  0.03882458  0.60053833
#> 2  Item1  Item3 -0.143187067 -0.143187067 0.1606749 -0.45810418  0.17173004
#> 3  Item1  Item4 -0.069478908 -0.069478908 0.1591124 -0.38133356  0.24237574
#> 4  Item1  Item5 -0.152585120 -0.151515152 0.1603455 -0.46685651  0.16168627
#> 5  Item1  Item6 -0.031210986 -0.031210986 0.1609887 -0.34674305  0.28432107
#> 6  Item1  Item7 -0.163240629 -0.116219668 0.1588380 -0.47455731  0.14807605
#> 7  Item1  Item8  0.190697674  0.236714976 0.1542705 -0.11166703  0.49306238
#> 8  Item1  Item9  0.124413146  0.193026152 0.1601356 -0.18944683  0.43827312
#> 9  Item1 Item10 -0.039190898 -0.039190898 0.1606385 -0.35403655  0.27565475
#> 10 Item2  Item3 -0.205542725 -0.205542725 0.1585150 -0.51622650  0.10514105
#> 11 Item2  Item4 -0.202469136 -0.202469136 0.1546746 -0.50562571  0.10068744
#> 12 Item2  Item5  0.057692308  0.057692308 0.1588853 -0.25371708  0.36910170
#> 13 Item2  Item6  0.024937656  0.024937656 0.1596142 -0.28790040  0.33777571
#> 14 Item2  Item7 -0.230024213 -0.194936709 0.1584601 -0.54060033  0.08055190
#> 15 Item2  Item8  0.150057274  0.219927096 0.1603992 -0.16431942  0.46443397
#> 16 Item2  Item9  0.153846154  0.198589894 0.1591964 -0.15817299  0.46586530
#> 17 Item2 Item10  0.023839398  0.023839398 0.1612274 -0.29216056  0.33983935
#> 18 Item3  Item4  0.020737327  0.020737327 0.1650756 -0.30280487  0.34427953
#> 19 Item3  Item5  0.190424374  0.200878156 0.1569296 -0.11715197  0.49800072
#> 20 Item3  Item6 -0.142857143 -0.142857143 0.1577938 -0.45212740  0.16641312
#> 21 Item3  Item7  0.085653105  0.211469534 0.1656989 -0.23911086  0.41041707
#> 22 Item3  Item8 -0.042222222  0.023752969 0.1687135 -0.37289469  0.28845025
#> 23 Item3  Item9 -0.074398249 -0.008206331 0.1659882 -0.39972914  0.25093264
#> 24 Item3 Item10  0.220689655  0.220689655 0.1571460 -0.08731083  0.52869014
#> 25 Item4  Item5 -0.024390244  0.020656136 0.1543578 -0.32692592  0.27814543
#> 26 Item4  Item6  0.223609535  0.223609535 0.1476403 -0.06576015  0.51297922
#> 27 Item4  Item7  0.332624867  0.428246014 0.1397878  0.05864578  0.60660395
#> 28 Item4  Item8 -0.405895692 -0.318595579 0.1385430 -0.67743505 -0.13435633
#> 29 Item4  Item9 -0.152542373 -0.070631970 0.1561449 -0.45858075  0.15349601
#> 30 Item4 Item10 -0.083839611 -0.083839611 0.1570041 -0.39156194  0.22388271
#> 31 Item5  Item6 -0.135678392 -0.135678392 0.1558843 -0.44120610  0.16984931
#> 32 Item5  Item7  0.157417894  0.218116806 0.1534992 -0.14343499  0.45827078
#> 33 Item5  Item8  0.129807692  0.151960784 0.1592747 -0.18236496  0.44198034
#> 34 Item5  Item9 -0.348182884 -0.255689424 0.1462168 -0.63476249 -0.06160328
#> 35 Item5 Item10  0.013836478  0.013836478 0.1581814 -0.29619341  0.32386636
#> 36 Item6  Item7  0.004484305  0.092682927 0.1586812 -0.30652521  0.31549382
#> 37 Item6  Item8 -0.133409350 -0.021879022 0.1567139 -0.44056304  0.17374434
#> 38 Item6  Item9  0.061728395  0.217503218 0.1577577 -0.24747098  0.37092777
#> 39 Item6 Item10 -0.243309002 -0.234932349 0.1478988 -0.53318525  0.04656724
#> 40 Item7  Item8 -0.197916667 -0.197916667 0.1660299 -0.52332928  0.12749595
#> 41 Item7  Item9 -0.004926108 -0.001236094 0.1665351 -0.33132891  0.32147669
#> 42 Item7 Item10  0.021276596  0.021276596 0.1652290 -0.30256636  0.34511955
#> 43 Item8  Item9  0.301478953  0.357058126 0.1460257  0.01527382  0.58768409
#> 44 Item8 Item10  0.044973545  0.044973545 0.1601356 -0.26888653  0.35883362
#> 45 Item9 Item10  0.035761589  0.035761589 0.1655990 -0.28880658  0.36032976
#>     gamma_low gamma_high    p_gamma padj_gamma Flagged
#> 1  -0.2777321  0.3198758 0.01980198  0.6930693   FALSE
#> 2  -0.2571429  0.3843537 0.88118812  1.0000000   FALSE
#> 3  -0.2265372  0.3262195 0.72277228  1.0000000   FALSE
#> 4  -0.3109244  0.3537519 0.83168317  1.0000000   FALSE
#> 5  -0.2680723  0.3297003 0.70297030  1.0000000   FALSE
#> 6  -0.2089041  0.2947559 0.87128713  1.0000000   FALSE
#> 7  -0.3167702  0.3052264 0.16831683  0.9900990   FALSE
#> 8  -0.2711268  0.3800000 0.14851485  0.9900990   FALSE
#> 9  -0.2714777  0.2960000 0.66336634  1.0000000   FALSE
#> 10 -0.2605364  0.3693694 0.91089109  1.0000000   FALSE
#> 11 -0.2141653  0.3376906 0.96039604  1.0000000   FALSE
#> 12 -0.1967865  0.4179104 0.55445545  1.0000000   FALSE
#> 13 -0.3203540  0.2933912 0.62376238  1.0000000   FALSE
#> 14 -0.3580264  0.4016620 0.82178218  1.0000000   FALSE
#> 15 -0.2684564  0.3580705 0.13861386  0.9900990   FALSE
#> 16 -0.3421927  0.2688498 0.13861386  0.9900990   FALSE
#> 17 -0.2885662  0.2979177 0.46534653  1.0000000   FALSE
#> 18 -0.2500000  0.3216561 0.52475248  1.0000000   FALSE
#> 19 -0.2911392  0.2585670 0.12871287  0.9900990   FALSE
#> 20 -0.3357143  0.3543860 0.80198020  1.0000000   FALSE
#> 21 -0.3416537  0.3750000 0.20792079  0.9900990   FALSE
#> 22 -0.3453355  0.3333333 0.52475248  1.0000000   FALSE
#> 23 -0.2324723  0.3308271 0.59405941  1.0000000   FALSE
#> 24 -0.2238806  0.4440559 0.13861386  0.9900990   FALSE
#> 25 -0.2923077  0.3902848 0.44554455  1.0000000   FALSE
#> 26 -0.2087912  0.4170854 0.11881188  0.9900990   FALSE
#> 27 -0.3563636  0.2890365 0.01980198  0.2871287   FALSE
#> 28 -0.2226402  0.3563579 0.99009901  1.0000000   FALSE
#> 29 -0.3491311  0.2613241 0.69306931  1.0000000   FALSE
#> 30 -0.2740741  0.3381555 0.74257426  1.0000000   FALSE
#> 31 -0.2629969  0.3025335 0.86138614  1.0000000   FALSE
#> 32 -0.2527472  0.3256151 0.10891089  0.9900990   FALSE
#> 33 -0.3303965  0.3283358 0.18811881  1.0000000   FALSE
#> 34 -0.2671233  0.3651877 0.96039604  1.0000000   FALSE
#> 35 -0.2531876  0.3196481 0.45544554  1.0000000   FALSE
#> 36 -0.2467190  0.3983051 0.30693069  1.0000000   FALSE
#> 37 -0.2130584  0.3502235 0.67326733  1.0000000   FALSE
#> 38 -0.2437886  0.3966102 0.10891089  0.9900990   FALSE
#> 39 -0.2382609  0.3498350 0.97029703  1.0000000   FALSE
#> 40 -0.3460803  0.2953216 0.89108911  1.0000000   FALSE
#> 41 -0.2693498  0.3362319 0.58415842  1.0000000   FALSE
#> 42 -0.2040201  0.3078261 0.53465347  1.0000000   FALSE
#> 43 -0.2593918  0.3160813 0.01980198  0.6039604   FALSE
#> 44 -0.2667877  0.3750000 0.47524752  1.0000000   FALSE
#> 45 -0.2635379  0.3019197 0.48514851  1.0000000   FALSE
#> 
#> $direction2
#>     Item1 Item2        gamma   gamma_pair        se       lower       upper
#> 1   Item2 Item1  0.300448430  0.319681456 0.1445592  0.01711755  0.58377931
#> 2   Item3 Item1 -0.157775255 -0.143187067 0.1605048 -0.47235893  0.15680842
#> 3   Item3 Item2 -0.229563270 -0.205542725 0.1562271 -0.53576281  0.07663627
#> 4   Item4 Item1 -0.140893471 -0.069478908 0.1563189 -0.44727290  0.16548596
#> 5   Item4 Item2 -0.263397948 -0.202469136 0.1494361 -0.55628727  0.02949137
#> 6   Item4 Item3 -0.042162162  0.020737327 0.1614684 -0.35863443  0.27431010
#> 7   Item5 Item1 -0.151515152 -0.151515152 0.1616437 -0.46833104  0.16530074
#> 8   Item5 Item2  0.038961039  0.057692308 0.1611175 -0.27682347  0.35474555
#> 9   Item5 Item3  0.200878156  0.200878156 0.1537484 -0.10046312  0.50221943
#> 10  Item5 Item4  0.020656136  0.020656136 0.1569318 -0.28692454  0.32823681
#> 11  Item6 Item1 -0.101851852 -0.031210986 0.1579840 -0.41149479  0.20779109
#> 12  Item6 Item2 -0.062713797  0.024937656 0.1573442 -0.37110274  0.24567514
#> 13  Item6 Item3 -0.208287895 -0.142857143 0.1535339 -0.50920875  0.09263296
#> 14  Item6 Item4  0.205816555  0.223609535 0.1502536 -0.08867500  0.50030811
#> 15  Item6 Item5 -0.200929152 -0.135678392 0.1506350 -0.49616836  0.09431005
#> 16  Item7 Item1 -0.116219668 -0.116219668 0.1659714 -0.44151768  0.20907835
#> 17  Item7 Item2 -0.194936709 -0.194936709 0.1632885 -0.51497633  0.12510292
#> 18  Item7 Item3  0.211469534  0.211469534 0.1597576 -0.10164965  0.52458872
#> 19  Item7 Item4  0.428246014  0.428246014 0.1340087  0.16559385  0.69089817
#> 20  Item7 Item5  0.218116806  0.218116806 0.1526861 -0.08114249  0.51737611
#> 21  Item7 Item6  0.092682927  0.092682927 0.1596508 -0.22022694  0.40559279
#> 22  Item8 Item1  0.236714976  0.236714976 0.1523104 -0.06180795  0.53523790
#> 23  Item8 Item2  0.219927096  0.219927096 0.1554129 -0.08467656  0.52453075
#> 24  Item8 Item3  0.023752969  0.023752969 0.1650663 -0.29977106  0.34727699
#> 25  Item8 Item4 -0.318595579 -0.318595579 0.1504600 -0.61349172 -0.02369943
#> 26  Item8 Item5  0.151960784  0.151960784 0.1559234 -0.15364344  0.45756501
#> 27  Item8 Item6 -0.021879022 -0.021879022 0.1610349 -0.33750169  0.29374365
#> 28  Item8 Item7 -0.222222222 -0.197916667 0.1610302 -0.53783558  0.09339114
#> 29  Item9 Item1  0.193026152  0.193026152 0.1589923 -0.11859311  0.50464542
#> 30  Item9 Item2  0.198589894  0.198589894 0.1594713 -0.11396802  0.51114781
#> 31  Item9 Item3 -0.008206331 -0.008206331 0.1676919 -0.33687651  0.32046385
#> 32  Item9 Item4 -0.070631970 -0.070631970 0.1628262 -0.38976550  0.24850156
#> 33  Item9 Item5 -0.255689424 -0.255689424 0.1569567 -0.56331899  0.05194014
#> 34  Item9 Item6  0.217503218  0.217503218 0.1563077 -0.08885421  0.52386065
#> 35  Item9 Item7 -0.001236094 -0.001236094 0.1664800 -0.32753090  0.32505872
#> 36  Item9 Item8  0.357058126  0.357058126 0.1457329  0.07142697  0.64268928
#> 37 Item10 Item1 -0.070904645 -0.039190898 0.1597779 -0.38406353  0.24225423
#> 38 Item10 Item2 -0.022754491  0.023839398 0.1604775 -0.33728468  0.29177570
#> 39 Item10 Item3  0.176079734  0.220689655 0.1560401 -0.12975315  0.48191262
#> 40 Item10 Item4 -0.088270859 -0.083839611 0.1560097 -0.39404435  0.21750263
#> 41 Item10 Item5 -0.028915663  0.013836478 0.1560887 -0.33484397  0.27701264
#> 42 Item10 Item6 -0.234932349 -0.234932349 0.1488034 -0.52658173  0.05671703
#> 43 Item10 Item7 -0.040000000  0.021276596 0.1595171 -0.35264769  0.27264769
#> 44 Item10 Item8 -0.047044632  0.044973545 0.1605876 -0.36179047  0.26770120
#> 45 Item10 Item9 -0.069047619  0.035761589 0.1606941 -0.38400232  0.24590708
#>     gamma_low gamma_high    p_gamma padj_gamma Flagged
#> 1  -0.2777321  0.3198758 0.01980198  0.6930693   FALSE
#> 2  -0.2571429  0.3843537 0.88118812  1.0000000   FALSE
#> 3  -0.2605364  0.3693694 0.91089109  1.0000000   FALSE
#> 4  -0.2265372  0.3262195 0.72277228  1.0000000   FALSE
#> 5  -0.2141653  0.3376906 0.96039604  1.0000000   FALSE
#> 6  -0.2500000  0.3216561 0.52475248  1.0000000   FALSE
#> 7  -0.3109244  0.3537519 0.83168317  1.0000000   FALSE
#> 8  -0.1967865  0.4179104 0.55445545  1.0000000   FALSE
#> 9  -0.2911392  0.2585670 0.12871287  0.9900990   FALSE
#> 10 -0.2923077  0.3902848 0.44554455  1.0000000   FALSE
#> 11 -0.2680723  0.3297003 0.70297030  1.0000000   FALSE
#> 12 -0.3203540  0.2933912 0.62376238  1.0000000   FALSE
#> 13 -0.3357143  0.3543860 0.80198020  1.0000000   FALSE
#> 14 -0.2087912  0.4170854 0.11881188  0.9900990   FALSE
#> 15 -0.2629969  0.3025335 0.86138614  1.0000000   FALSE
#> 16 -0.2089041  0.2947559 0.87128713  1.0000000   FALSE
#> 17 -0.3580264  0.4016620 0.82178218  1.0000000   FALSE
#> 18 -0.3416537  0.3750000 0.20792079  0.9900990   FALSE
#> 19 -0.3563636  0.2890365 0.01980198  0.2871287   FALSE
#> 20 -0.2527472  0.3256151 0.10891089  0.9900990   FALSE
#> 21 -0.2467190  0.3983051 0.30693069  1.0000000   FALSE
#> 22 -0.3167702  0.3052264 0.16831683  0.9900990   FALSE
#> 23 -0.2684564  0.3580705 0.13861386  0.9900990   FALSE
#> 24 -0.3453355  0.3333333 0.52475248  1.0000000   FALSE
#> 25 -0.2226402  0.3563579 0.99009901  1.0000000   FALSE
#> 26 -0.3303965  0.3283358 0.18811881  1.0000000   FALSE
#> 27 -0.2130584  0.3502235 0.67326733  1.0000000   FALSE
#> 28 -0.3460803  0.2953216 0.89108911  1.0000000   FALSE
#> 29 -0.2711268  0.3800000 0.14851485  0.9900990   FALSE
#> 30 -0.3421927  0.2688498 0.13861386  0.9900990   FALSE
#> 31 -0.2324723  0.3308271 0.59405941  1.0000000   FALSE
#> 32 -0.3491311  0.2613241 0.69306931  1.0000000   FALSE
#> 33 -0.2671233  0.3651877 0.96039604  1.0000000   FALSE
#> 34 -0.2437886  0.3966102 0.10891089  0.9900990   FALSE
#> 35 -0.2693498  0.3362319 0.58415842  1.0000000   FALSE
#> 36 -0.2593918  0.3160813 0.01980198  0.6039604   FALSE
#> 37 -0.2714777  0.2960000 0.66336634  1.0000000   FALSE
#> 38 -0.2885662  0.2979177 0.46534653  1.0000000   FALSE
#> 39 -0.2238806  0.4440559 0.13861386  0.9900990   FALSE
#> 40 -0.2740741  0.3381555 0.74257426  1.0000000   FALSE
#> 41 -0.2531876  0.3196481 0.45544554  1.0000000   FALSE
#> 42 -0.2382609  0.3498350 0.97029703  1.0000000   FALSE
#> 43 -0.2040201  0.3078261 0.53465347  1.0000000   FALSE
#> 44 -0.2667877  0.3750000 0.47524752  1.0000000   FALSE
#> 45 -0.2635379  0.3019197 0.48514851  1.0000000   FALSE
#> 
# }
```
