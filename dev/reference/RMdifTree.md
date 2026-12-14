# Tree-based DIF analysis with effect-size classification

Detects differential item functioning (DIF) by splitting the sample on
one or more covariates with model-based recursive partitioning:
[`psychotree::raschtree()`](https://rdrr.io/pkg/psychotree/man/raschtree.html)
for dichotomous data (Strobl et al., 2015) or
[`psychotree::pctree()`](https://rdrr.io/pkg/psychotree/man/pctree.html)
for polytomous data (Komboz et al., 2018). For every split it computes
an effect size per item, the Mantel-Haenszel odds ratio on the Delta
scale of the Educational Testing Service (ETS) for dichotomous data
(Holland & Thayer, 1986, Zwick, 2012, Henninger et al., 2023), or the
partial gamma coefficient for polytomous data (Bjorner et al., 1998,
Henninger et al., 2025), and classifies it as A, B or C. Optional steps
are iterative purification (Henninger et al., 2025) and an assessment of
the stability of the tree across resamples with
[`stablelearner::stabletree()`](https://rdrr.io/pkg/stablelearner/man/stabletree.html)
(Philipp et al., 2018).

## Usage

``` r
RMdifTree(
  data,
  covariates,
  model = c("auto", "PCM", "RM"),
  effect_size = c("auto", "MH", "pgamma"),
  purification = c("iterative", "none"),
  p_adj = c("fdr", "bonferroni", "none"),
  thresholds = c(0.21, 0.31),
  alpha = 0.05,
  prune_negligible = FALSE,
  stability = FALSE,
  stability_B = 100L,
  stability_sampler = c("subsampling", "bootstrap"),
  min_n_per_level = 20L,
  on_rescale = c("message", "warning", "stop"),
  output = c("kable", "dataframe", "tree", "plot", "list"),
  ...
)
```

## Arguments

- data:

  A data.frame or matrix of item responses, items scored from 0. One
  column per item and items only. Pass the covariates in `covariates`.

- covariates:

  A data.frame with `nrow(data)` rows and at least one column of DIF
  covariates. Columns can be numeric (continuous), factor, ordered
  factor or logical. Character columns are used as factors. Rows with a
  missing covariate or a missing item response are dropped with a
  message (psychotree fits the tree to complete responses), and at least
  30 rows must remain.

- model:

  One of `"auto"` (default), `"PCM"` or `"RM"`. `"auto"` picks the Rasch
  model when every item is dichotomous and the partial credit model
  otherwise.

- effect_size:

  One of `"auto"` (default), `"MH"` (Mantel-Haenszel) or `"pgamma"`
  (partial gamma). `"auto"` uses MH with the Rasch model and partial
  gamma with the PCM.

- purification:

  `"iterative"` (default) or `"none"`. Iterative purification recomputes
  the effect size with the items already classified as DIF left out of
  the matching score (Bjorner et al., 1998). Henninger et al. (2025)
  found it matters most in short tests, where DIF items make up more of
  the matching score.
  [`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md)
  and
  [`RMitemICCPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemICCPlot.md)
  do not purify, so their results can differ from the tree's on the same
  data.

- p_adj:

  Adjustment for multiple testing in the partial gamma classification:
  `"fdr"` (default, Benjamini-Hochberg), `"bonferroni"` or `"none"`.
  Without an adjustment, the chance of flagging at least one item
  without DIF grows with the number of items (Henninger et al., 2025).
  Not used for MH, which uses the ETS test directly.

- thresholds:

  Numeric vector of length 2, the partial gamma boundaries between A and
  B and between B and C. Default `c(0.21, 0.31)`. Not used for MH, which
  uses the ETS boundaries 1.0 and 1.5 on the Delta scale.

- alpha:

  Significance level of the tests in the A and C rules. Default `0.05`.

- prune_negligible:

  Logical. Prune splits in which every item is classified A. Default
  `FALSE`.

- stability:

  Logical. Run
  [`stablelearner::stabletree()`](https://rdrr.io/pkg/stablelearner/man/stabletree.html)
  on the fitted tree to assess how stable the selected covariates and
  cutpoints are across resamples. Default `FALSE`.

- stability_B:

  Integer. Number of resamples for the stability assessment. Default
  `100`.

- stability_sampler:

  `"subsampling"` (default) or `"bootstrap"`. Subsampling is recommended
  for trees, since bootstrap resamples can lose levels of categorical
  covariates, which breaks the fit in small subsamples.

- min_n_per_level:

  Integer. Smallest count allowed for a level of a factor covariate.
  Default `20`. `0` turns the check off.

- on_rescale:

  One of `"message"` (default), `"warning"` or `"stop"`. How to report
  items with no responses in their lowest category within a terminal
  node. psychotree rescales such items per node without saying so, which
  puts that node's item parameters on a different metric. The MH and
  partial gamma effect sizes are computed on the raw responses and are
  not affected. Only the item parameters shown by `plot(tree)` are.

- output:

  One of `"kable"` (default), `"dataframe"`, `"tree"`, `"plot"` or
  `"list"`. See Value. For full control of the plot, use
  `output = "tree"` and call
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on it with
  your own `tp_args`.

- ...:

  Further arguments passed to
  [`psychotree::raschtree()`](https://rdrr.io/pkg/psychotree/man/raschtree.html)
  or
  [`psychotree::pctree()`](https://rdrr.io/pkg/psychotree/man/pctree.html),
  for example `minsize`, or `alpha` for the test of parameter
  instability. That `alpha` is separate from the `alpha` of the
  classification above, and has to be passed through `...`.

## Value

By `output`:

- `"kable"`:

  A `knitr_kable` table with one row per split and item, grouped by
  split. The caption gives the model, the effect size, the purification
  and, if requested, the stability.

- `"dataframe"`:

  A data.frame with one row per split and item and the columns `NodeID`,
  `Split` (a readable description of the split), `Variable`,
  `Direction`, `Item`, `EffectSize`, `SE`, `Class` (A, B or C),
  `Flagged` (`TRUE` for B or C), `n_left` and `n_right`. `NodeID` is the
  inner node where the split happens, numbered as in the plot. The
  effect sizes compare that node's two branches. The terminal nodes in
  the plot are the subgroups that result.

- `"tree"`:

  The fitted partykit tree, with class `c("RMdifTree", ...)` and the
  effect sizes in `tree$info$effectsize`.

- `"plot"`:

  The partykit tree plotted, with item names on the x-axis of the
  terminal nodes.

- `"list"`:

  Both views from one fit and the analysis details: `table` (the
  `"dataframe"` result), `tree` (the `"tree"` result), `model` (`"RM"`
  or `"PCM"`), `effect_size` (`"MH"` or `"pgamma"`), `stability` (the
  stability summary as a data.frame, `NULL` unless `stability = TRUE`)
  and `rescaled_terminal_items` (a data.frame of `NodeID` and `Item` for
  items that psychotree rescaled within a terminal node, see
  `on_rescale`, `NULL` if none) and `membership` (a data.frame with one
  row per row of `data`: `Row`, `Node`, the terminal node the respondent
  ends in, and `Rule`, the splits that lead to it, e.g.
  `"age > 49 & age <= 62"` or, after splits on two covariates,
  `"age <= 30 & site = A"`; both `NA` for rows dropped for a missing
  covariate or item response). `membership$Node` or `membership$Rule`
  can be passed as `dif_var` to
  [`RMdifAnchor()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifAnchor.md)
  or
  [`RMdifImpact()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifImpact.md)
  to follow up a split, after setting the nodes not compared to `NA`
  when the tree has more than two terminal nodes.

The `"dataframe"`, `"kable"` and `"tree"` results also carry these
details as attributes (`model`, `effect_size`, `stability`,
`stability_kable`, `rescaled_terminal_items`), kept for compatibility.
Use `output = "list"` to get them without
[`attr()`](https://rdrr.io/r/base/attr.html).

## Details

Continuous covariates (for example age in years) and interactions
between covariates are handled by the recursive partitioning in partykit
and psychotree.

**Mantel-Haenszel on the ETS Delta scale.** The MH common odds ratio
\\\hat{\alpha}\_{MH}\\ is put on the ETS Delta scale as \\\Delta\_{MH} =
-2.35 \log \hat{\alpha}\_{MH}\\. The classes (Holland & Thayer, 1986,
Zwick, 2012) are:

- **A**: \\\|\Delta\_{MH}\| \< 1\\, or the test of \\\Delta\_{MH} = 0\\
  is not rejected at `alpha`.

- **C**: \\\|\Delta\_{MH}\| \ge 1.5\\, and the test of
  \\\|\Delta\_{MH}\| \le 1\\ is rejected at `alpha`.

- **B**: otherwise.

The sign follows `effecttree`: a positive \\\Delta\\ means the item is
more difficult for the second (reference) group.

**Partial gamma.**
[`iarm::partgam_DIF()`](https://rdrr.io/pkg/iarm/man/partgam_DIF.html)
gives the estimate and SE per item. The classes follow Bjorner et al.
(1998): A if \\\|\gamma\| \< 0.21\\ or the test of \\\gamma = 0\\ is not
rejected at `alpha`, C if \\\|\gamma\| \> 0.31\\ and the test of
\\\|\gamma\| \le 0.21\\ is rejected at `alpha`, and B otherwise.

**These boundaries are conventions.** The A, B and C boundaries (Delta
1.0 and 1.5, gamma 0.21 and 0.31) come from large-scale educational
testing and are not calibrated to the sample and items at hand, unlike
the simulation-based cutoffs elsewhere in this package. Read the classes
as a rough guide to size, not as a calibrated test. For a calibrated
partial gamma DIF test, use
[`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md)
with the result of
[`RMdifGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaCutoff.md).

**What the MH value measures.** When the data fit the Rasch model, no
other item has DIF and the matching score includes the studied item (as
here), the MH odds ratio estimates the difference in the item's location
between the groups (Holland & Thayer, 1986). When these conditions fail,
the MH value and related observed-score indices mix the DIF with the
item's discrimination, its location relative to the groups and the
difference between the groups' latent means, and the same shift in
location can give values that differ by up to an order of magnitude
between items (Camilli, 2026). Detection also weakens for items far from
the persons. In Camilli's simulations of dichotomous items, the indices
lost sensitivity quickly for items more than about 1.5 SD from the
midpoint of the two groups' latent means. Class A includes items whose
test is not rejected, so an off-target item in class A is weak evidence
that the item has no DIF.

**Continuous covariates and interactions.** The recursive partitioning
handles continuous covariates (the test of parameter instability
searches for the best cutpoint) and interactions (later splits are
conditional on earlier ones). To see how much the selected covariates
and cutpoints depend on the sample, set `stability = TRUE`.

**Stability.** With `stability = TRUE`, the same tree is fitted to
`stability_B` resamples of the data. For each covariate, the result
gives the share of resamples in which it was selected for a split, and
for continuous covariates the mean and SD of the resample cutpoints, one
row per cutpoint of the original tree (each resample cutpoint is
assigned to the nearest original cutpoint). Stability is separate from
the effect sizes. A stable split with a negligible effect is still
negligible, and a large effect on an unstable split needs care. It takes
about `stability_B` times as long as one fit.

**Real and artificial DIF.** The splits come from a joint test of all
item parameters. The effect sizes per node, however, condition on the
total score, so real DIF in one item can induce artificial DIF of the
opposite sign in the others (Hagquist & Andrich, 2017). An item can then
be classified B or C only because another item has DIF.
`purification = "iterative"` limits this by leaving items classified as
DIF out of the matching score (Bjorner et al., 1998).

**Performance.** In a simulation study of the Rasch tree, Asamoah et al.
(2025) found the best detection of DIF when it was balanced and large,
and lower accuracy when it was unbalanced and more items had DIF. Adding
an effect size reduced the detection of negligible DIF. Detection was
lowest in small samples.

**Acknowledgement.** The effect-size computations (MH and partial gamma
per node, iterative purification, the A, B and C classes) follow the
implementations by Henninger and Radek in the GitHub packages
raschtreeMH and effecttree, adapted here under the MIT licence (see the
header of the source file).

## References

Asamoah, N. A. B., Turner, R. C., Lo, W.-J., Crawford, B. L., &
Jozkowski, K. N. (2025). Impacts of DIF Item Balance and Effect Size
Incorporation With the Rasch Tree. *Educational and Psychological
Measurement*.
[doi:10.1177/00131644251370605](https://doi.org/10.1177/00131644251370605)

Bjorner, J. B., Kreiner, S., Ware, J. E., Damsgaard, M. T., & Bech, P.
(1998). Differential item functioning in the Danish translation of the
SF-36. *Journal of Clinical Epidemiology, 51*(11), 1189-1202.
[doi:10.1016/S0895-4356(98)00111-5](https://doi.org/10.1016/S0895-4356%2898%2900111-5)

Camilli, G. (2026). Composite indices of differential item functioning.
*Journal of Educational Measurement, 63*(4), e70074.
[doi:10.1111/jedm.70074](https://doi.org/10.1111/jedm.70074)

Hagquist, C., & Andrich, D. (2017). Recent advances in analysis of
differential item functioning in health research using the Rasch model.
*Health and Quality of Life Outcomes, 15*, 181.
[doi:10.1186/s12955-017-0755-0](https://doi.org/10.1186/s12955-017-0755-0)

Henninger, M., Debelak, R., & Strobl, C. (2023). A new stopping
criterion for Rasch trees based on the Mantel-Haenszel effect size
measure for DIF. *Educational and Psychological Measurement, 83*,
181-212.
[doi:10.1177/00131644221077135](https://doi.org/10.1177/00131644221077135)

Henninger, M., Radek, J., Sengewald, M.-A., & Strobl, C. (2025). Partial
credit trees meet the partial gamma coefficient for quantifying DIF and
DSF in polytomous items. *Behaviormetrika, 52*, 221-257.
[doi:10.1007/s41237-024-00252-3](https://doi.org/10.1007/s41237-024-00252-3)

Holland, P. W., & Thayer, D. T. (1986). Differential item performance
and the Mantel-Haenszel procedure. *ETS Research Report Series*(2).
[doi:10.1002/j.2330-8516.1986.tb00186.x](https://doi.org/10.1002/j.2330-8516.1986.tb00186.x)

Komboz, B., Strobl, C., & Zeileis, A. (2018). Tree-based global model
tests for polytomous Rasch models. *Educational and Psychological
Measurement, 78*(1), 128-166.
[doi:10.1177/0013164416664394](https://doi.org/10.1177/0013164416664394)

Philipp, M., Rusch, T., Hornik, K., & Strobl, C. (2018). Measuring the
stability of results from supervised statistical learning. *Journal of
Computational and Graphical Statistics, 27*, 685-700.
[doi:10.1080/10618600.2018.1473779](https://doi.org/10.1080/10618600.2018.1473779)

Strobl, C., Kopf, J., & Zeileis, A. (2015). Rasch trees: A new method
for detecting differential item functioning in the Rasch model.
*Psychometrika, 80*(2), 289-316.
[doi:10.1007/s11336-013-9388-3](https://doi.org/10.1007/s11336-013-9388-3)

Zwick, R. (2012). A review of ETS differential item functioning
assessment procedures: Flagging rules, minimum sample size requirements,
and criterion refinement. *ETS Research Report Series*(1).
[doi:10.1002/j.2333-8504.2012.tb02290.x](https://doi.org/10.1002/j.2333-8504.2012.tb02290.x)

## See also

[`RMdifLR()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifLR.md)
for a global test,
[`RMdifAnchor()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifAnchor.md)
for anchored tests of items,
[`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md),
[`RMdifImpact()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifImpact.md).

## Examples

``` r
# \donttest{
data("DIFSimPC", package = "psychotree")

items <- as.data.frame(as.matrix(DIFSimPC$resp))
covs  <- DIFSimPC[, c("age", "gender", "motivation")]

# Default: kable of per-split effect sizes
RMdifTree(items, covariates = covs)
#> 
#> 
#> **Node 1 -- gender: male vs female  (n left = 239, n right = 261)**
#> 
#> | Item | EffectSize | SE | Class | Flagged |
#> |:-----|-----------:|---:|:------|:--------|
#> |**I1** |**-0.249** |**0.091** |**B** |**yes** |
#> |**I2** |**0.833**  |**0.039** |**C** |**yes** |
#> |**I3** |**0.793**  |**0.046** |**C** |**yes** |
#> |I4     |0.032      |0.093     |A     |no      |
#> |**I5** |**-0.215** |**0.093** |**B** |**yes** |
#> |**I6** |**-0.554** |**0.076** |**C** |**yes** |
#> |**I7** |**-0.394** |**0.088** |**B** |**yes** |
#> |**I8** |**-0.333** |**0.089** |**B** |**yes** |
#> 
#> **Node 3 -- age <= 40  (n left = 95, n right = 166)**
#> 
#> | Item | EffectSize | SE | Class | Flagged |
#> |:-----|-----------:|---:|:------|:--------|
#> |I1     |-0.113     |0.136     |A     |no      |
#> |I2     |0.117      |0.128     |A     |no      |
#> |I3     |-0.103     |0.130     |A     |no      |
#> |**I4** |**-0.544** |**0.101** |**C** |**yes** |
#> |I5     |-0.288     |0.126     |A     |no      |
#> |I6     |0.194      |0.128     |A     |no      |
#> |I7     |-0.103     |0.135     |A     |no      |
#> |I8     |0.081      |0.139     |A     |no      |
#> 
#> 
#> : Partial Credit Tree (8 items). n = 500 respondents. Effect size: partial gamma (B/C thresholds = 0.21 / 0.31). alpha = 0.05. Iterative purification applied (Bjorner et al. 1998). p-values adjusted by Benjamini-Hochberg (false discovery rate). Flagged (Class B or C): 8 / 16 (item x split combinations). **Bold** rows are flagged.

# data.frame with one row per split and item
df <- RMdifTree(items, covariates = covs, output = "dataframe")
df[df$Flagged, ]
#>    NodeID                  Split Variable Direction Item EffectSize         SE
#> 1       1 gender: male vs female   gender    = male   I1 -0.2494321 0.09084790
#> 2       1 gender: male vs female   gender    = male   I2  0.8329027 0.03945099
#> 3       1 gender: male vs female   gender    = male   I3  0.7930736 0.04586312
#> 5       1 gender: male vs female   gender    = male   I5 -0.2152381 0.09252337
#> 6       1 gender: male vs female   gender    = male   I6 -0.5542857 0.07560387
#> 7       1 gender: male vs female   gender    = male   I7 -0.3936862 0.08763582
#> 8       1 gender: male vs female   gender    = male   I8 -0.3330202 0.08899585
#> 12      3              age <= 40      age     <= 40   I4 -0.5440415 0.10132493
#>    Class Flagged Rescaled n_left n_right
#> 1      B    TRUE    FALSE    239     261
#> 2      C    TRUE    FALSE    239     261
#> 3      C    TRUE    FALSE    239     261
#> 5      B    TRUE    FALSE    239     261
#> 6      C    TRUE    FALSE    239     261
#> 7      B    TRUE    FALSE    239     261
#> 8      B    TRUE    FALSE    239     261
#> 12     C    TRUE    FALSE     95     166

# Tree object (for plotting via partykit::plot)
tree <- RMdifTree(items, covariates = covs, output = "tree")
plot(tree)


# Follow up a split with anchored tests. With output = "list",
# `membership` gives each respondent's terminal node and its rule.
res <- RMdifTree(items, covariates = covs, output = "list")
memb <- res$membership
table(memb$Rule)  # respondents per terminal node
#> 
#> gender = female & age <= 40  gender = female & age > 40 
#>                          95                         166 
#>               gender = male 
#>                         239 

# Keep the two nodes to compare and set everyone else to NA
women <- ifelse(memb$Rule %in% c("gender = female & age <= 40",
                                  "gender = female & age > 40"),
                memb$Rule, NA)
RMdifAnchor(items, dif_var = women)
#> 239 row(s) with NA in `dif_var` dropped.
#> Inclusion in the forward anchor is between .4 and .6 for I1, I6. These items are in the anchor under about half of the tie-break orderings, so the anchor and some flags can depend on how ties are broken. Compare with anchor = "gini", or rerun with another `seed`.
#> 
#> 
#> Table: DIF in item locations, partial credit model, 'gender = female & age > 40' minus 'gender = female & age <= 40'. n = 261 of 500 respondents (gender = female & age <= 40: 95, gender = female & age > 40: 166), 8 items. Anchor: iterative forward method (MTT), items in at least half of 100 tie-break orderings: I2, I3, I6, I7, I8. Wald tests, single-step correction (max-|z|, family-wise error rate). Intervals are not corrected for multiple testing. **Bold** = padj < 0.05.
#> 
#> |Item |       DIF|        SE|     lower|     upper|        z|            p|       padj|Flagged |Anchor | Inclusion|
#> |:----|---------:|---------:|---------:|---------:|--------:|------------:|----------:|:-------|:------|---------:|
#> |I1   |     0.201|     0.215|    -0.222|     0.623|     0.93|       0.3516|     0.9572|no      |       |      0.44|
#> |I2   |    -0.029|     0.178|    -0.377|     0.319|    -0.16|       0.8699|     1.0000|no      |yes    |      0.74|
#> |I3   |     0.198|     0.179|    -0.152|     0.549|     1.11|       0.2675|     0.9002|no      |yes    |      0.71|
#> |I4   | **1.710**| **0.315**| **1.093**| **2.328**| **5.43**| **< 0.0001**| **0.0001**|**yes** |       |  **0.00**|
#> |I5   | **2.242**| **0.547**| **1.169**| **3.314**| **4.10**| **< 0.0001**| **0.0002**|**yes** |       |  **0.00**|
#> |I6   |    -0.206|     0.180|    -0.558|     0.146|    -1.15|       0.2508|     0.8819|no      |yes    |      0.56|
#> |I7   |     0.121|     0.182|    -0.235|     0.477|     0.66|       0.5067|     0.9933|no      |yes    |      0.79|
#> |I8   |    -0.084|     0.174|    -0.425|     0.258|    -0.48|       0.6315|     0.9990|no      |yes    |      0.76|
# }
# \donttest{
# Stability assessment refits the tree on B resamples
# (use 100 or more in real analyses)
res <- RMdifTree(items, covariates = covs,
                 stability = TRUE, stability_B = 25,
                 output = "list")
#> Warning: There were unidentified items (only one category used, 3).
#> Warning: There were unidentified items (only one category used, 3).
#> Warning: There were unidentified items (only one category used, 3).
#> Stability assessment notes (suppressed during fitting): 173 'minimum score not zero' rescaling warning(s); 11 'items with null categories' warning(s); 1 resample fit(s) errored out (rank-deficient score covariance in the M-fluctuation test); affected splits skipped. These reflect sparsity in some resamples and are normal sampling variability; selection-frequency and cutpoint summaries are based on resamples that completed successfully.
res$table     # effect sizes per split and item
#>    NodeID                  Split Variable Direction Item  EffectSize         SE
#> 1       1 gender: male vs female   gender    = male   I1 -0.24943208 0.09084790
#> 2       1 gender: male vs female   gender    = male   I2  0.83290267 0.03945099
#> 3       1 gender: male vs female   gender    = male   I3  0.79307359 0.04586312
#> 4       1 gender: male vs female   gender    = male   I4  0.03249097 0.09267657
#> 5       1 gender: male vs female   gender    = male   I5 -0.21523810 0.09252337
#> 6       1 gender: male vs female   gender    = male   I6 -0.55428571 0.07560387
#> 7       1 gender: male vs female   gender    = male   I7 -0.39368617 0.08763582
#> 8       1 gender: male vs female   gender    = male   I8 -0.33302020 0.08899585
#> 9       3              age <= 40      age     <= 40   I1 -0.11301860 0.13609934
#> 10      3              age <= 40      age     <= 40   I2  0.11677852 0.12752227
#> 11      3              age <= 40      age     <= 40   I3 -0.10326087 0.13029987
#> 12      3              age <= 40      age     <= 40   I4 -0.54404145 0.10132493
#> 13      3              age <= 40      age     <= 40   I5 -0.28849028 0.12627251
#> 14      3              age <= 40      age     <= 40   I6  0.19373219 0.12792562
#> 15      3              age <= 40      age     <= 40   I7 -0.10334789 0.13471952
#> 16      3              age <= 40      age     <= 40   I8  0.08099688 0.13850991
#>    Class Flagged Rescaled n_left n_right
#> 1      B    TRUE    FALSE    239     261
#> 2      C    TRUE    FALSE    239     261
#> 3      C    TRUE    FALSE    239     261
#> 4      A   FALSE    FALSE    239     261
#> 5      B    TRUE    FALSE    239     261
#> 6      C    TRUE    FALSE    239     261
#> 7      B    TRUE    FALSE    239     261
#> 8      B    TRUE    FALSE    239     261
#> 9      A   FALSE    FALSE     95     166
#> 10     A   FALSE    FALSE     95     166
#> 11     A   FALSE    FALSE     95     166
#> 12     C    TRUE    FALSE     95     166
#> 13     A   FALSE    FALSE     95     166
#> 14     A   FALSE    FALSE     95     166
#> 15     A   FALSE    FALSE     95     166
#> 16     A   FALSE    FALSE     95     166
res$stability # selection frequency per covariate
#>     Variable    Type Selected_orig Selection_freq_pct Cutpoint_orig
#> 1        age numeric          TRUE                100            40
#> 2     gender  factor          TRUE                100            NA
#> 3 motivation ordered         FALSE                  4            NA
#>   Cutpoint_mean Cutpoint_sd
#> 1      44.02632    9.134097
#> 2            NA          NA
#> 3            NA          NA
# }
```
