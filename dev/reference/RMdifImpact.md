# Practical impact of DIF on group comparisons and person scores

Estimates how much uniform DIF in the given items biases a comparison of
two groups and the scores of persons, so that DIF flagged by
[`RMdifAnchor`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifAnchor.md)
or
[`RMdifTree`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifTree.md)
can be judged by its size. The items are given a focal-group shift in a
split model, and the estimates when the items are kept (scored with
pooled parameters) are compared with the split model's. Everything is
reported on several scales, without a threshold or a verdict. The groups
compared are the DIF groups, or with `compare_var` two other groups (for
example DIF by gender in a comparison of two clinics).

## Usage

``` r
RMdifImpact(
  data,
  dif_var,
  items,
  reference = NULL,
  compare_var = NULL,
  compare_reference = NULL,
  estimators = c("sum", "wle"),
  cut = NULL,
  cut_scale = c("theta", "sum"),
  target = NULL,
  conf = 0.95,
  table = c("impact", "dif", "items", "local", "rates", "projection"),
  output = c("kable", "dataframe", "ggplot", "list")
)
```

## Arguments

- data:

  A data.frame or matrix of item responses (non-negative integers,
  0-based). One column per item, one row per person. Pass the grouping
  variable separately via `dif_var`.

- dif_var:

  Vector of length `nrow(data)` (factor, character or numeric) with
  exactly two groups. Rows where it is `NA` are dropped with a message.

- items:

  The items with DIF, by column name or position, usually those flagged
  by
  [`RMdifAnchor`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifAnchor.md).
  At least one item must stay common to both groups, to link them.

- reference:

  The reference group, one of the two levels of `dif_var`. Default
  `NULL`, the first level. The other group is the focal group, and
  differences are focal minus reference.

- compare_var:

  Optional vector of length `nrow(data)` with exactly two groups to
  compare instead of the DIF groups, for example two clinics when the
  DIF is by gender. Each person is still scored with their DIF group's
  parameters. Rows where it is `NA` are dropped with a message. Default
  `NULL`: the DIF groups are compared. See Details.

- compare_reference:

  The reference group of `compare_var`. Default `NULL`, the first level.
  Differences between the compared groups are focal minus reference.

- estimators:

  The estimators of the group difference to report in the impact,
  per-item and projection tables: one or more of `"sum"` (raw sum
  score), `"wle"` (mean WLE) and `"latent"` (latent mean). Default
  `c("sum", "wle")`. Rows are always in that order. The latent
  distributions are estimated in any case, since the local-bias range,
  the rates, the projection and the SEs of the impact rest on them; the
  function stops if one cannot be estimated.

- cut:

  Optional cut-off for the classification rates and the local bias at
  the cut. On the logit scale (`cut_scale = "theta"`) or a raw sum score
  (`cut_scale = "sum"`, a whole number from 1 to the maximum score). A
  person is classified at or above the cut when their WLE (or raw score)
  is at or above it. Default `NULL`, no rates.

- cut_scale:

  `"theta"` (default) or `"sum"`.

- target:

  Optional target population for a projection: a list with `n` (group
  sizes, reference then focal) and optionally `mean` and `sd` (the
  latent mean and SD of each group, on the scale described in Details;
  default the estimates from the data; an SD of at least 0.1, and the
  mean plus or minus 4 SD within -10 to 10). With `compare_var`, `n`
  gives the sizes of the compared groups and the optional `share` the
  share of the DIF focal group in each (default the shares in the data).
  `mean` and `sd` are then not used: the latent distribution of each
  combination of a DIF group and a compared group is the one estimated
  from the data. Elements may also be named by the group labels. Default
  `NULL`, no projection.

- conf:

  Confidence level of the intervals. Default `0.95`.

- table:

  With `output = "kable"` or `"dataframe"`, the table to return:
  `"impact"` (default, the group comparison), `"dif"` (the estimated
  shifts), `"items"` (the impact of each item, with two or more items),
  `"local"` (the local bias), `"rates"` (needs `cut`) or `"projection"`
  (needs `target`).

- output:

  `"kable"` (default), `"dataframe"`, `"ggplot"` (the local bias curve)
  or `"list"` (all tables and the kable of the one chosen by `table`,
  see Value).

## Value

A data.frame, a `knitr_kable`, a `ggplot` or a list, depending on
`output`. Nothing is attached as attributes. With `output = "dataframe"`
or `"kable"`, the table chosen by `table`, which is the list element of
the same name described below (formatted for display in the kable). With
`output = "ggplot"`, a plot of the local bias curve.

With `output = "list"`: a list with

- `impact`:

  one row per estimator in `estimators` (`Estimator`: sum score, WLE
  mean, latent mean; `Units`) with `Delta_keep` and `Delta_split` (the
  group difference, focal minus reference, of the DIF groups or of
  `compare_var`, when the items are kept and when they are split),
  `SE_Delta` (the sampling SE of `Delta_split` in these data), `Impact`
  (`Delta_keep - Delta_split`, the bias in the group difference from
  keeping the items), `SE`, `lower` and `upper`, `Pct_of_Delta`
  (`100 * Impact / abs(Delta_split)`), `SMD` (`Impact` divided by the
  estimator's SD under split, the square root of the average of the two
  group variances) and `Impact_in_SE` (`Impact / SE_Delta`).

- `dif`:

  one row per item in `items` with `Item`, `DIF` (the focal shift in
  logits, positive when the item is harder for the focal group), `SE`,
  `lower` and `upper`.

- `items`:

  with two or more items, the impact of each: one row per item and
  estimator with `Item`, `Estimator`, `Units`, `Impact` (the change in
  the group difference when this item is kept and the others stay
  split), `SE`, `lower` and `upper`. `NULL` with one item.

- `local`:

  the local bias: one row per summary with `Quantity`, `Estimate`, `SE`,
  `lower`, `upper` and `Theta` (where it occurs). The rows are the local
  bias where its absolute value is largest, in logits and in SEM units,
  and, with a `cut`, the local bias at the cut in logits and in SEM
  units. All four are signed.

- `rates`:

  with a `cut`: one row per population (`"sample"`, and `"target"` with
  a `target`), grouping (`By`: `"dif_var"`, and with `compare_var` also
  `"compare_var"`), group, strategy (`"keep"`, `"split"`,
  `"keep - split"`) and rate, with `Estimate`, `SE`, `lower` and
  `upper`. The rates are shares of the group: `"at or above"`
  (classified at or above the cut), `"false negative"` (latent value at
  or above the cut, classified below) and `"false positive"`. With
  `compare_var` and a `target`, the target rates are given for the
  compared groups only. `NULL` without a cut.

- `rule`:

  with a `cut`: the classification rule, one row per DIF group and
  strategy with `Lowest_raw_score` (the lowest raw score classified at
  or above the cut; the maximum score plus 1 when none is) and, for a
  cut on the logit scale, `WLE` (that score's WLE).

- `projection`:

  with a `target`: one row per estimator in `estimators` with `Impact`,
  `SE`, `lower`, `upper`, `SE_Delta` (the SE of the group difference in
  a study of the target's size) and `Impact_in_SE`.

- `curve`:

  the local bias over the central 95% of the latent distribution:
  `Theta`, `b`, `SE`, `lower`, `upper` and `SEM` (the reference group's
  standard error of measurement at `Theta`).

- `settings`:

  a one-row data.frame with `Reference`, `Focal` (the DIF groups),
  `Comparison` (the groups whose difference the impact refers to),
  `Compare_reference`, `Compare_focal`, `Share_focal_in_compare_ref` and
  `Share_focal_in_compare_focal` (the share of the DIF focal group in
  each compared group; all four `NA` without `compare_var`),
  `Estimators`, `Items_split`, `Common_items`, `Cut`, `Cut_scale`,
  `Conf`, the latent means and SDs (`Mean_ref`, `SD_ref`, `Mean_focal`,
  `SD_focal`), `Range_lo` and `Range_hi` (the central 95% of the latent
  distribution), `Theta_to_pooled` (see Details), the target
  (`Target_n_ref`, `Target_n_focal`, `Target_mean_ref`, `Target_sd_ref`,
  `Target_mean_focal`, `Target_sd_focal`, `Target_share_ref`,
  `Target_share_focal`, `NA` without one or when not used; with
  `compare_var` the sizes are those of the compared groups), `Items`,
  `N` (respondents used), `N_excluded` (rows dropped for a missing
  `dif_var` or `compare_var`, no responses or incomplete responses),
  `N_incomplete` (of these, rows dropped for incomplete responses), one
  `n_<group>` column per DIF group and, with `compare_var`, one
  `n_compare_<group>` column per compared group.

- `kable`:

  the table chosen by `table`, as `output = "kable"` gives it.

## Details

**Models.** Under *keep*, everyone is scored with one set of item
parameters, a CML partial credit (or Rasch) fit to both groups. Under
*split*, each item in `items` has its thresholds shifted by the same
amount in the focal group (uniform DIF), the other items are common to
both groups and link them, and the model is fitted by CML. Three
estimators of the group difference are available: the raw sum score
(under split, the focal group's sum score is equated to the reference
group's items by true-score equating), the mean WLE (Warm, 1989), which
is what a WLE lookup table gives, and the latent mean (normal latent
distribution per group, fitted by marginal ML with the item parameters
fixed). The first two are reported by default, since they are what is
usually compared. The latent mean is for analyses in a latent-variable
model. Removing the items gives about the same group difference as
splitting them, so it is not reported.

**Comparing other groups.** With `compare_var`, the DIF is still
estimated between the groups of `dif_var`, and every person is scored
with their DIF group's parameters, but the group difference is between
the groups of `compare_var`. Each compared group is then a mixture of
the DIF groups: its latent mean is fitted with one normal distribution,
each person's likelihood from their DIF group's parameters. Keeping the
items biases this difference in proportion to how much the two compared
groups differ in their share of the DIF focal group. With equal shares
the bias in the group difference nearly cancels, but the local bias and
the classification rates do not change: a person in one DIF group is
still shifted relative to a person with the same latent value in the
other, whatever group they are compared in. The local bias and the rule
are therefore reported between the DIF groups. The rates are reported
for the DIF groups and for the compared groups, the latter from the
latent distribution of each combination of a DIF group and a compared
group (fitted by marginal ML under the split model), weighted by the
shares. Every combination needs at least 2 respondents, or none. With a
`cut`, and with a `target` for the combinations it gives weight, each
combination's latent distribution is fitted on its own, so its
respondents must also differ in raw score; otherwise the function stops
and names the combination.

**Size of the impact.** A DIF test that is significant says that DIF
exists, not that it matters (Meade, 2010). The impact is the bias in the
group difference from keeping the items, reported in the estimator's own
units, as a percentage of the group difference, as a standardised mean
difference (the SD is the square root of the average of the two group
variances, so it does not depend on the ratio of the group sizes), and
in units of the SE of the group difference in these data. The last one
grows with the sample size for the same DIF. It shows whether a
confidence interval for the group difference can be trusted, not whether
the DIF matters. When the items were flagged in the same data, an impact
interval that excludes zero adds nothing to the DIF test. Its size is
what to judge.

**Local bias.** For a person at latent value \\\theta\\, the local bias
\\b(\theta)\\ is how far a focal person lands from a reference person
with the same \\\theta\\ when both are scored with the reference group's
parameters (the horizontal distance between the two test characteristic
curves). It is negative when the DIF makes the items harder for the
focal group. It is reported where its absolute value is largest over the
central 95% of the latent distribution of both groups together, with its
sign, in logits and in units of the reference group's standard error of
measurement (SEM). With DIF items in opposite directions the group-mean
bias can cancel while persons in parts of the scale are still shifted.

**Rates at a cut.** With a `cut`, persons are classified by their WLE
(or raw score). Under split, the focal group's WLE comes from its own
item parameters, and its raw score is equated. The rule (which raw
scores are classified at or above the cut, per group and strategy) is
taken from the fit and held fixed. An equated focal score counts as at
or above a sum-score cut when it is at or above `cut - 0.5`. The rates
of the rule are computed from the split model and each group's estimated
latent distribution. They therefore describe the rule these data give,
which can differ from the rule of the population by one raw score, so
the rule is reported with them (`rule`). The difference keep - split is
zero whenever the two strategies classify the same raw scores. On the
sum-score scale, the true status is a latent value at or above the point
where the reference group's expected score is `cut - 0.5`.

**Projection.** A study that uses the scale in another population, or
with other group sizes, gets the same item parameters and DIF but a
different bias in the group difference, a different SE, and different
rates. With `target`, these are computed for the target population from
the estimated split model (population CML for the keep parameters).
Their uncertainty comes from the present data and does not shrink with
the target size. For the rates it includes the uncertainty of the
estimated latent means and SDs when `target` leaves them at their
defaults. The rates in the target population are those of the rule
fitted to these data, as when a scoring table from one study is used in
another population, while the projected impact refits the pooled model
in the target population. With a sum-score cut the keep rule is the cut
itself, so only a `theta` cut is affected. The projection assumes that
the item parameters and the DIF are the same in the target population.

**Scale.** Latent values (`cut`, the latent means and SDs, the range and
location of the local bias, the `target` means) are on the logit scale
of the split model with the reference group's thresholds centred to mean
zero.
[`RMpersonParameters`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonParameters.md)
and
[`RMitemParameters`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemParameters.md)
centre all thresholds of the pooled model instead. Linked through the
common items, a value on this function's scale plus `Theta_to_pooled`
(in the settings) is the same latent value on that scale.

**Intervals.** The SE of the impact comes from each person's
contribution to its error: through the pooled (keep) parameters, the
split parameters, and the raw-score distributions of the groups. Keep
and split are estimated from the same persons, so much of their error
cancels in the impact. The impact of each item has its SE from the same
influence values, with the model that keeps that item common in place of
the pooled one. The per-item impacts need not add up to the joint impact
(in the simulations their sum was somewhat larger). The local bias has
delta-method intervals on the estimated shifts. The rates and the
projected impact have delta-method intervals on all parameters of the
split model and on the latent means and SDs that come from the data
(those `target` leaves at their defaults, or with `compare_var` those of
each combination of groups). In simulations with the true DIF items
split, these intervals covered close to 95%. With 5 and 10 four-category
items, one or two DIF items of 0.5 or 0.8 logits (two in the same or in
opposite directions) and 250 to 800 persons per group, they covered .92
to .97 for the impact, the per-item impacts and the impact projected to
a target population with other means and SDs, and .92 to .98 for the
rates. The interval for keep - split rates was the least accurate, down
to .84 in a few cells with a theta cut when the two rules differed. With
`compare_var` and two DIF items (1 and 0.6 logits), 5 and 10
four-category or 10 and 20 dichotomous items and 200 or 500 persons per
compared group, where the compared groups had shares of the focal group
of .5 and .5, .3 and .7, or 0 and 1 (the last is the comparison without
`compare_var`), they covered .93 to .98 for the impact and the projected
impact, .89 to .98 for the per-item impacts (lowest with equal shares
and 200 persons), and .92 to .97 for the rates. With equal shares the
impact is small, and an interval from the shifts alone, without the
sampling of persons, covered as little as .31 there. The results hold
for the items given: an item with DIF that is not in `items` biases
every estimate, and with few items a falsely flagged item can cancel
part of a real impact. The studies are reported in full at
<https://pgmj.github.io/rasch_book/chapters/dif-impact.html>.

**Data.** Respondents with missing responses are dropped (with a
message), since the latent means are fitted to the raw-score
distribution. Every category an item uses must be used in the data, and
not only by respondents with a zero or perfect score, or the function
stops and names the items. Unlike
[`RMdifAnchor`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifAnchor.md),
a category need not be used in both groups, since the shift model shares
an item's thresholds across groups.

## References

Meade, A. W. (2010). A taxonomy of effect size measures for the
differential functioning of items and scales. *Journal of Applied
Psychology, 95*(4), 728-743.
[doi:10.1037/a0018966](https://doi.org/10.1037/a0018966)

Warm, T. A. (1989). Weighted likelihood estimation of ability in item
response theory. *Psychometrika, 54*(3), 427-450.
[doi:10.1007/BF02294627](https://doi.org/10.1007/BF02294627)

## See also

[`RMdifAnchor`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifAnchor.md)
to find the items with DIF,
[`RMdifLR`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifLR.md)
and
[`RMdifTree`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifTree.md).

## Examples

``` r
# \donttest{
data(phq9)
items <- phq9[, 1:9]

# q9 is the item RMdifAnchor() flags for gender. Impact of keeping it on
# the comparison of men and women (rows with missing gender are dropped)
RMdifImpact(items, dif_var = phq9$gender, items = "q9")
#> 31 row(s) with NA in `dif_var` dropped.
#> 
#> 
#> Table: Impact of keeping the DIF items on the group difference ('Male' minus 'Female'). Impact = Delta_keep - Delta_split, 95% CI from per-person influence values (Intervals in ?RMdifImpact). Pct_of_Delta: impact as a percentage of |Delta_split|. SMD: impact / SD (square root of the average of the two group variances). Impact_in_SE: impact / SE of Delta_split in these data. No threshold is implied. Split: q9 (8 common items). n = 569 of 600 respondents (Female: 426, Male: 143).
#> 
#> |Estimator |Units      | Delta_keep| Delta_split| SE_Delta| Impact|    SE| lower| upper| Pct_of_Delta|   SMD| Impact_in_SE|
#> |:---------|:----------|----------:|-----------:|--------:|------:|-----:|-----:|-----:|------------:|-----:|------------:|
#> |Sum score |raw points |      0.240|       0.033|    0.663|  0.206| 0.092| 0.026| 0.387|        618.2| 0.030|         0.31|
#> |WLE mean  |logits     |      0.107|       0.059|    0.139|  0.047| 0.020| 0.008| 0.087|         80.4| 0.033|         0.34|

# Local bias, and rates at a sum score of 10
RMdifImpact(items, dif_var = phq9$gender, items = "q9", table = "local")
#> 31 row(s) with NA in `dif_var` dropped.
#> 
#> 
#> Table: Local bias b(theta): the shift of a focal person relative to a reference person with the same latent value, when both are scored with the reference parameters. Signed values where the absolute value is largest over the central 95% of the latent distribution (theta -2.13 to 2.99), 95% CI. SEM: the reference group's standard error of measurement. Split: q9 (8 common items). n = 569 of 600 respondents (Female: 426, Male: 143).
#> 
#> |Quantity                                    | Estimate|    SE| lower| upper| Theta|
#> |:-------------------------------------------|--------:|-----:|-----:|-----:|-----:|
#> |b where absolute b is largest (logits)      |    0.092| 0.029| 0.035| 0.150|  1.94|
#> |b / SEM where its absolute value is largest |    0.190| 0.066| 0.061| 0.319|  1.49|
RMdifImpact(items, dif_var = phq9$gender, items = "q9", cut = 10,
            cut_scale = "sum", table = "rates")
#> 31 row(s) with NA in `dif_var` dropped.
#> 
#> 
#> Table: Classification at a raw score of 10, as shares of each group, for the rule these data give (lowest raw score classified at or above the cut, per group and strategy, in the list output). 95% CI by the delta method. Split: q9 (8 common items). n = 569 of 600 respondents (Female: 426, Male: 143).
#> 
#> |Population |By      |Group  |Strategy     |Rate           | Estimate|    SE| lower| upper|
#> |:----------|:-------|:------|:------------|:--------------|--------:|-----:|-----:|-----:|
#> |sample     |dif_var |Female |keep         |at or above    |    0.770| 0.017| 0.736| 0.803|
#> |sample     |dif_var |Female |keep         |false negative |    0.044| 0.002| 0.040| 0.048|
#> |sample     |dif_var |Female |keep         |false positive |    0.032| 0.002| 0.029| 0.035|
#> |sample     |dif_var |Female |split        |at or above    |    0.770| 0.017| 0.736| 0.803|
#> |sample     |dif_var |Female |split        |false negative |    0.044| 0.002| 0.040| 0.048|
#> |sample     |dif_var |Female |split        |false positive |    0.032| 0.002| 0.029| 0.035|
#> |sample     |dif_var |Female |keep - split |at or above    |    0.000| 0.000| 0.000| 0.000|
#> |sample     |dif_var |Female |keep - split |false negative |    0.000| 0.000| 0.000| 0.000|
#> |sample     |dif_var |Female |keep - split |false positive |    0.000| 0.000| 0.000| 0.000|
#> |sample     |dif_var |Male   |keep         |at or above    |    0.768| 0.030| 0.711| 0.826|
#> |sample     |dif_var |Male   |keep         |false negative |    0.039| 0.003| 0.033| 0.045|
#> |sample     |dif_var |Male   |keep         |false positive |    0.032| 0.003| 0.027| 0.038|
#> |sample     |dif_var |Male   |split        |at or above    |    0.768| 0.030| 0.711| 0.826|
#> |sample     |dif_var |Male   |split        |false negative |    0.039| 0.003| 0.033| 0.045|
#> |sample     |dif_var |Male   |split        |false positive |    0.032| 0.003| 0.027| 0.038|
#> |sample     |dif_var |Male   |keep - split |at or above    |    0.000| 0.000| 0.000| 0.000|
#> |sample     |dif_var |Male   |keep - split |false negative |    0.000| 0.000| 0.000| 0.000|
#> |sample     |dif_var |Male   |keep - split |false positive |    0.000| 0.000| 0.000| 0.000|

# Two items, with the impact of each
RMdifImpact(items, dif_var = phq9$gender, items = c("q2", "q9"),
            table = "items")
#> 31 row(s) with NA in `dif_var` dropped.
#> 
#> 
#> Table: Impact of each item: change in the group difference ('Male' minus 'Female') when this item is kept and the other DIF items stay split, 95% CI. Split: q2, q9 (7 common items). n = 569 of 600 respondents (Female: 426, Male: 143).
#> 
#> |Item |Estimator |Units      | Impact|    SE| lower| upper|
#> |:----|:---------|:----------|------:|-----:|-----:|-----:|
#> |q2   |Sum score |raw points |  0.290| 0.076| 0.142| 0.438|
#> |q2   |WLE mean  |logits     |  0.061| 0.016| 0.031| 0.092|
#> |q9   |Sum score |raw points |  0.265| 0.105| 0.059| 0.471|
#> |q9   |WLE mean  |logits     |  0.060| 0.023| 0.016| 0.105|

# DIF by gender, comparing respondents with and without a university
# degree, all three estimators
uni <- ifelse(phq9$edu == "University", "university", "other")
RMdifImpact(items, dif_var = phq9$gender, items = "q9", compare_var = uni,
            estimators = c("sum", "wle", "latent"))
#> 31 row(s) with NA in `dif_var` dropped.
#> 
#> 
#> Table: Impact of keeping the DIF items on the group difference ('university' minus 'other', the groups of compare_var). Impact = Delta_keep - Delta_split, 95% CI from per-person influence values (Intervals in ?RMdifImpact). Pct_of_Delta: impact as a percentage of |Delta_split|. SMD: impact / SD (square root of the average of the two group variances). Impact_in_SE: impact / SE of Delta_split in these data. No threshold is implied. DIF is between 'Male' and 'Female' (dif_var), and the share of 'Male' is .28 in 'other' and .22 in 'university'. The impact grows with the difference between these shares. With equal shares it nearly cancels, but persons in the two DIF groups are still shifted relative to each other (table = "local"). Split: q9 (8 common items). n = 569 of 600 respondents (Female: 426, Male: 143; other: 264, university: 305).
#> 
#> |Estimator   |Units      | Delta_keep| Delta_split| SE_Delta| Impact|    SE|  lower| upper| Pct_of_Delta|    SMD| Impact_in_SE|
#> |:-----------|:----------|----------:|-----------:|--------:|------:|-----:|------:|-----:|------------:|------:|------------:|
#> |Sum score   |raw points |     -2.407|      -2.390|    0.558| -0.017| 0.009| -0.035|     0|         -0.7| -0.003|        -0.03|
#> |WLE mean    |logits     |     -0.479|      -0.476|    0.117| -0.002| 0.001| -0.005|     0|         -0.5| -0.002|        -0.02|
#> |Latent mean |logits     |     -0.491|      -0.489|    0.116| -0.002| 0.001| -0.005|     0|         -0.5| -0.002|        -0.02|

# Projection to a survey of 2 000 women and 2 000 men
RMdifImpact(items, dif_var = phq9$gender, items = "q9",
            target = list(n = c(2000, 2000)), table = "projection")
#> 31 row(s) with NA in `dif_var` dropped.
#> 
#> 
#> Table: Projected impact on the group difference ('Male' minus 'Female') in a target population of n = 2000 ('Female', latent mean 0.42, SD 1.28) and 2000 ('Male', latent mean 0.46, SD 1.37). SE_Delta: SE of the group difference at that size. 95% CI from the present data. Split: q9 (8 common items). n = 569 of 600 respondents (Female: 426, Male: 143).
#> 
#> |Estimator |Units      | Impact|    SE| lower| upper| SE_Delta| Impact_in_SE|
#> |:---------|:----------|------:|-----:|-----:|-----:|--------:|------------:|
#> |Sum score |raw points |  0.211| 0.078| 0.058| 0.364|    0.218|         0.97|
#> |WLE mean  |logits     |  0.048| 0.017| 0.014| 0.082|    0.044|         1.10|
# }

# \donttest{
# Local bias curve
RMdifImpact(items, dif_var = phq9$gender, items = "q9",
            output = "ggplot")
#> 31 row(s) with NA in `dif_var` dropped.

# }
```
