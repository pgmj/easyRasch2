# S-X2 item fit given the total score

Tests, for each item, whether its responses in each total-score group
follow the Rasch or partial credit model. The observed number of
respondents in each category at each total score is compared with the
number the model expects, by Pearson's S-X2 statistic (Orlando and
Thissen, 2000; Kang and Chen, 2008). The expected counts depend on the
item parameters alone, estimated by conditional maximum likelihood
(CML), so no person locations or latent distribution are estimated. The
p-values come from datasets simulated given each respondent's total
score, with the model refitted in each, and are corrected across items.

## Usage

``` r
RMitemSX2(
  data,
  iterations = 1000L,
  correction = c("fwer", "fdr_bh", "fdr_by", "none"),
  item_labels = NULL,
  parallel = TRUE,
  n_cores = NULL,
  seed = NULL,
  output = c("kable", "dataframe", "list")
)
```

## Arguments

- data:

  A data.frame or matrix of item responses, items scored from 0.
  Respondents with missing responses are left out (complete cases),
  since the total score must cover the same items for everyone.

- iterations:

  Integer, at least 20. Number of datasets simulated from the model.
  Default `1000L`. Below 400 a notice is given. The smallest possible p
  is 1 / (`iterations_used` + 1).

- correction:

  Character. Correction of the item p-values across items: `"fwer"`
  (default, Westfall-Young step-down, controls the family-wise error
  rate), `"fdr_bh"` or `"fdr_by"` (Benjamini-Hochberg or
  Benjamini-Yekutieli, control the false discovery rate), or `"none"`.
  The FDR corrections need more iterations than `"fwer"`. A warning says
  when there are too few for a single item to reach .05 after
  correction.

- item_labels:

  Optional character vector of unique item labels, one per column of
  `data`. Default: column names.

- parallel, n_cores:

  Logical / integer. Run the simulations in parallel via mirai when
  available. Default `TRUE`. When `n_cores` is `NULL`,
  `getOption("mc.cores")` is used. If that is unset too, a warning is
  given and the simulations run sequentially.

- seed:

  Optional integer for reproducible simulations. See
  [easyRasch2-reproducibility](https://pgmj.github.io/easyRasch2/dev/reference/easyRasch2-reproducibility.md).

- output:

  Character. `"kable"` (default), `"dataframe"`, or `"list"`.

## Value

- `output = "kable"`: a
  [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html) table,
  one row per item, with S-X2, its mean over the simulated datasets, the
  number of cells, the item p and the corrected item p.

- `output = "dataframe"`: a data.frame with columns `item`, `sx2`
  (observed S-X2), `sx2_sim` (mean of the simulated S-X2, about what the
  item would show if it fit), `groups` (groups of score groups after
  merging), `cells` (merged cells), `p` and `padj`. `sx2`, `sx2_sim`,
  `p` and `padj` are `NA` for an item that cannot be tested.

- `output = "list"`: a list of class `RMitemSX2` with `table` (the
  data.frame above), `correction`, `iterations` (requested),
  `iterations_used` (refitted), `n_used`, `n_total`, `qualifiers`,
  `item_labels`, `cells` (a list with one data.frame per item: the score
  range and categories of each merged cell with its observed and
  expected count), `sim` (the simulated S-X2, one row per refitted
  dataset, one column per item), and `kable` (the table from
  `output = "kable"`).

## Details

**Data.** Respondents with the lowest or highest possible total score
are left out, since their responses are fixed by the score. Every
category of every item must be used by the remaining respondents. A
category that is empty, or used only by respondents with an extreme
total score, stops the function with an error that names the item, since
its threshold cannot be estimated.

**Statistic.** For item i, let \\O\_{rx}\\ be the number of respondents
with total score r who answered in category x, and \\E\_{rx} = N_r P(X_i
= x \mid r)\\ the number the model expects, where \\N_r\\ is the number
of respondents with score r. The conditional probability is the item's
category weight times the elementary symmetric function of the other
items at score \\r - x\\, divided by the elementary symmetric function
of all items at r, evaluated at the CML threshold estimates (van den
Wollenberg, 1982; Glas, 1988). After sparse cells are merged (below),
S-X2 is \$\$\sum\_{c} \frac{(O_c - E_c)^2}{E_c}\$\$ over the merged
cells c. For dichotomous items this is van den Wollenberg's (1982)
\\q_i\\. Because CML makes the expected total of each category equal its
observed total, an item fits when its responses are spread over the
score groups as the model predicts: an item that discriminates more or
less than the others, or that also depends on another trait, gives too
many or too few responses in its higher categories at low and high
scores.

**Merging sparse cells.** Cells are merged until every merged cell has
an expected count of at least 1. Within a group of score groups,
adjacent categories are merged first, the smallest cell into its smaller
neighbour (Kang and Chen, 2008). A group of score groups in which this
leaves fewer than two cells, or a cell below 1, is merged with its
neighbour, from both ends of the score range toward the middle (Orlando
and Thissen, 2000). The merges are decided once from the observed data's
expected counts and kept in every simulated dataset, which has the same
score groups. An item whose score groups all end up merged into one
cannot be tested: CML then makes the observed and expected counts equal,
and S-X2 is 0. Its statistic and p-values are `NA`, it is left out of
the correction, and a message names it. In the simulations below this
happened only for very easy or very hard items at n = 150 (0.5% of items
spread over -4 to 4 logits).

**Reference distribution.** Response patterns are simulated from the
model given each respondent's total score, at the CML threshold
estimates, and the thresholds are re-estimated in every simulated
dataset. The estimation of the item parameters and the dependence among
the items' tables are therefore part of the reference distribution, so
no degrees of freedom are needed. A simulated dataset in which some
category of some item is empty cannot be refitted. It is left out, and
`iterations_used` gives the number of simulated datasets that remain.

**p-values.** For each item, p is the share of the observed S-X2 and the
simulated ones that lie at or above the observed value, that is (1 + the
number of simulated values at or above it) divided by
(`iterations_used` + 1). The corrected p (`padj`) adjusts it across
items. With `"fwer"` this is the Westfall-Young step-down on the
statistics studentised by their mean and SD (Ge et al., 2003; Ferreira,
2024). With `"none"`, `padj` equals `p`. Westfall-Young flagged more
misfitting items than Holm's correction of the same p in the
simulations, since Holm's first step needs p below .05 divided by the
number of items, which the bootstrap p reaches only at its floor.

**No RMSEA.** An RMSEA computed from S-X2 and its degrees of freedom is
not given. With a simulated reference it behaves like S-X2 itself, and a
fixed cutoff such as .05 fails in both directions, as the book chapter
linked below shows.

**Calibration and power.** In a simulation study with 400 simulated
datasets per analysis, n = 150 to 2000, 20 dichotomous items (on -2 to 2
or -4 to 4 logits) or 5, 9 or 10 polytomous items with four or five
categories, and a normal or skewed latent distribution, the item p was
below .05 in .042 to .055 of items when the model held, and the
family-wise rate with Westfall-Young was .032 to .070 per condition
(Monte Carlo SE about .01). One misfitting item among 20 dichotomous
ones, which also depended on a second trait correlated .50 with the
first, was flagged in .60 of datasets at n = 150 and in .99 or more from
n = 500. At a correlation of .75 the rates were .48 at n = 500 and .845
at n = 1000. Among 9 polytomous items with four categories, one item
with a slope of 0.55 was flagged in .685 of datasets at n = 500 and in
all from n = 1000, but one with a slope of 1.6 in .185 at n = 1000 and
.87 at n = 2000. The study is described at
<https://pgmj.github.io/rasch_book/chapters/sx2-infit.html#sec-sx2-cml>.

**What a flag means.** Conditional infit with Westfall-Young, from
[`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md),
detected misfitting items at least as often in every condition. When
several items misfit, however, infit also flags items that fit, since
the misfitting items shift the estimates the others are judged by. With
3 of 20 items on a second trait correlated .15 with the first, a fitting
item was flagged in .51 of datasets at n = 500 and .97 at n = 1000 by
infit, and in .01 and .07 by S-X2, which found the misfitting items in
.99 and 1 of datasets. S-X2 is not immune (.48 at n = 2000), but it is a
useful second opinion at larger n. Read the two together, and with local
dependence, since an item's fit is judged relative to the others.

**What no flag does not rule out.** When the items fall into two halves
with the same item parameters, each measuring its own trait with the
same distribution, the total score distribution and every item's
expected counts are those of a unidimensional scale, so S-X2 cannot see
the second trait (van den Wollenberg, 1982). In the simulations (two
halves on traits correlated .50), S-X2 flagged any of 20 dichotomous
items in .075 and .03 of datasets at n = 500 and 2000, and any of 10
polytomous items with four categories in .075 and .13. Infit flagged any
item in .025 to .07. Residual correlations, from
[`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md),
flagged a pair within a half in .955 to 1 of the same datasets.

## References

Ferreira, J. A. (2024). Methods of testing a 'small' or 'moderate'
number of hypotheses simultaneously. *Journal of Statistical Theory and
Practice, 19*(1), 6.
[doi:10.1007/s42519-024-00412-4](https://doi.org/10.1007/s42519-024-00412-4)

Ge, Y., Dudoit, S., & Speed, T. P. (2003). Resampling-based multiple
testing for microarray data analysis. *Test, 12*(1), 1–77.
[doi:10.1007/BF02595811](https://doi.org/10.1007/BF02595811)

Glas, C. A. W. (1988). The derivation of some tests for the Rasch model
from the multinomial distribution. *Psychometrika, 53*(4), 525–546.
[doi:10.1007/BF02294405](https://doi.org/10.1007/BF02294405)

Kang, T., & Chen, T. T. (2008). Performance of the generalized S-X2 item
fit index for polytomous IRT models. *Journal of Educational
Measurement, 45*(4), 391–406.
[doi:10.1111/j.1745-3984.2008.00071.x](https://doi.org/10.1111/j.1745-3984.2008.00071.x)

Orlando, M., & Thissen, D. (2000). Likelihood-based item-fit indices for
dichotomous item response theory models. *Applied Psychological
Measurement, 24*(1), 50–64.
[doi:10.1177/01466216000241003](https://doi.org/10.1177/01466216000241003)

van den Wollenberg, A. L. (1982). Two new test statistics for the Rasch
model. *Psychometrika, 47*(2), 123–140.
[doi:10.1007/BF02296270](https://doi.org/10.1007/BF02296270)

## See also

[`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md)
for conditional infit,
[`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md)
for local dependence,
[`RMitemCatFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatFit.md)
for category functioning.

## Examples

``` r
# \donttest{
data(phq9)
items <- phq9[1:300, 2:5]  # 300 respondents, PHQ-9 items q2-q5 (0-3)
RMitemSX2(items, iterations = 200, parallel = FALSE, seed = 1)
#> Bootstrap p-values are based on 200 iterations, below the recommended 400.
#> ℹ The family-wise error rate is controlled at any number of iterations. With few iterations the p-values are imprecise. Flags for items whose corrected p-value is close to the alpha level may change with the seed (see ?`easyRasch2-reproducibility`).
#> ℹ See Johansson (2026), doi:10.31234/osf.io/7pqz4_v2.
#> ℹ Raise `iterations` in RMitemSX2().
#> This message is displayed once per session.
#> 
#> 
#> Table: S-X2: observed against expected counts by total score and category, with sparse cells merged. Expected: mean S-X2 in the simulated datasets. p: share of simulated S-X2 at or above the observed. Adjusted p: corrected across items with the Westfall-Young step-down (FWER). Reference: 200 datasets simulated given each respondent's total score, with item parameters re-estimated in each. n = 233 of 300 respondents (extreme scores excluded). This is below the recommended 400. The family-wise error rate is controlled at any number of iterations. Flags for items whose corrected p-value is close to the alpha level may change with the seed, so use 1000 to 2000 for a final analysis (Johansson, 2026).
#> 
#> |Item |S-X2  |Expected | Cells|p      |Adjusted p |
#> |:----|:-----|:--------|-----:|:------|:----------|
#> |q2   |30.11 |15.76    |    29|0.0149 |0.0448     |
#> |q3   |25.01 |16.81    |    30|0.0647 |0.2438     |
#> |q4   |24.43 |16.50    |    29|0.0995 |0.2438     |
#> |q5   |24.44 |17.28    |    30|0.1542 |0.2438     |
# }
```
