# Differential item functioning with easyRasch2

## Overview

An item shows differential item functioning (DIF) when respondents in
different groups with the same value on the latent variable have
different probabilities of responding in its categories. This vignette
goes through the DIF functions in easyRasch2 with the PHQ-9 data, and
with simulated data for the Rasch tree. The main vignette,
[`vignette("easyRasch2")`](https://pgmj.github.io/easyRasch2/dev/articles/easyRasch2.md),
places DIF in a full Rasch analysis.

| Question | Function |
|:---|:---|
| Is there DIF in any item? | [`RMdifLR()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifLR.md) |
| Which items differ, in location or in the spacing of their thresholds? | [`RMdifAnchor()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifAnchor.md) |
| Does the DIF matter for group comparisons and person scores? | [`RMdifImpact()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifImpact.md) |
| Which covariates show DIF, and at which cutpoints? | [`RMdifTree()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifTree.md) |
| Is an item associated with the group given the total score? (screening) | [`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md), [`RMitemICCPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemICCPlot.md) |
| How do the categories differ between groups? | [`RMitemCatFitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatFitPlot.md) |

The anchored tests in section 1 are the main method for deciding which
items have DIF and how large it is. Partial gamma and the item curves
condition on the total score, which includes the items with DIF, so DIF
in one item shifts the results for the others. They are used to screen
for DIF and to describe it (section 2).

The data are the nine PHQ-9 items, each with four response categories (0
= “Not at all” to 3 = “Nearly every day”), from 600 respondents. Gender
is missing for 31 respondents, and the functions drop these rows with a
message.

``` r

library(easyRasch2)
data(phq9)
items <- phq9[, 1:9]
options(mc.cores = 4)  # parallel simulations, see vignette("easyRasch2")
```

Before testing, check the responses in each group. A category with few
or no responses in one group makes the group’s item parameters hard to
estimate, and
[`RMdifAnchor()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifAnchor.md)
stops when a category is empty in one group.

``` r

RMplotTile(items, group = phq9$gender)
```

![\*\*Figure 1.\*\* \*Response distribution by
gender\*](figures/dif-tile-1.png)

**Figure 1.** *Response distribution by gender*

## 1. Anchored tests and the size of the DIF

### Any DIF

Andersen’s likelihood-ratio test ([Andersen
1973](#ref-andersen_goodness_1973)) fits the model in each group and
tests whether any item parameter differs.

``` r

RMdifLR(items, dif_var = phq9$gender)
```

| Chisq | df | p | Model | Items | Groups | N | N_excluded | N_incomplete | n_Female | n_Male |
|---:|---:|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| 63.744 | 26 | \< 0.0001 | PCM | 9 | 2 | 569 | 31 | 0 | 426 | 143 |

Andersen’s likelihood-ratio test of DIF, partial credit model fitted by
CML in each of 2 groups. n = 569 of 600 respondents (Female: 426, Male:
143), 9 items. A significant test means that some item parameters differ
between groups. RMdifAnchor() tests single items and thresholds.
{.table}

The test rejects, so some item parameters differ between women and men.
It does not say which items, and with large samples it rejects for DIF
of any size.

### Item locations

The scale of a Rasch model has no fixed origin, so two groups’ item
parameters can only be compared after their scales are linked. If each
group’s scale is centred on its own items, DIF in one item appears as
DIF in the opposite direction in the others ([Andrich and Hagquist
2012](#ref-andrich_real_2012)).
[`RMdifAnchor()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifAnchor.md)
links the scales through anchor items chosen from the data: the
iterative forward method ([Kopf et al. 2015](#ref-kopf_framework_2015))
by default, or the Gini anchor point ([Strobl et al.
2021](#ref-strobl_anchor_2021)) with `anchor = "gini"`. Each item’s
location (the mean of its thresholds) is then compared with a Wald test,
and the *p*-values are corrected for multiple testing. The method and
its defaults come from a [simulation
study](https://pgmj.github.io/rasch_book/chapters/dif-anchor-tests.html).

``` r

RMdifAnchor(items, dif_var = phq9$gender, output = "ggplot")
```

![\*\*Figure 2.\*\* \*Anchored item location differences by
gender\*](figures/dif-anchor-item-1.png)

**Figure 2.** *Anchored item location differences by gender*

The anchor items are q3, q6, q7 and q8. Item q9 (“Thoughts that you
would be better off dead, or of hurting yourself in some way”) is
flagged, with a location difference of -0.52 logits (Male minus Female,
95% CI -0.82 to -0.23, adjusted *p* = 0.004). The negative value means
the item is easier to endorse for men than for women with the same level
of depression. `output = "dataframe"` gives the table.

The anchor items are chosen from the data, so the results depend on that
choice. With `anchor = "gini"`, the groups are linked at the Gini anchor
point ([Strobl et al. 2021](#ref-strobl_anchor_2021)), the shift of the
scales at which most items agree. Here that is the location of a single
item:

``` r

gini <- RMdifAnchor(items, dif_var = phq9$gender, anchor = "gini",
                    output = "list")
gini$settings$Anchor_items
#> [1] "q1"
```

| Item | DIF_forward | SE_forward | padj_forward | DIF_gini | SE_gini | padj_gini |
|:-----|------------:|-----------:|-------------:|---------:|--------:|----------:|
| q1   |      -0.062 |      0.159 |        1.000 |       NA |      NA |        NA |
| q2   |      -0.332 |      0.165 |        0.316 |   -0.269 |   0.206 |     0.688 |
| q3   |      -0.052 |      0.122 |        1.000 |    0.010 |   0.201 |     1.000 |
| q4   |       0.514 |      0.196 |        0.073 |    0.576 |   0.231 |     0.078 |
| q5   |       0.363 |      0.146 |        0.111 |    0.425 |   0.193 |     0.157 |
| q6   |       0.131 |      0.118 |        0.924 |    0.193 |   0.196 |     0.902 |
| q7   |       0.144 |      0.116 |        0.867 |    0.206 |   0.195 |     0.859 |
| q8   |      -0.223 |      0.131 |        0.539 |   -0.160 |   0.209 |     0.974 |
| q9   |      -0.522 |      0.150 |        0.004 |   -0.460 |   0.198 |     0.117 |

Location differences (Male minus Female) with the forward anchor and the
Gini anchor point. The Gini anchor item is not tested (NA). {.table}

Linked through q1 alone, q9 has a location difference of -0.46 logits
(adjusted *p* = 0.117) and is not flagged. The estimates move little,
but with one anchor item the linking rests on one item’s estimate, and
every SE is larger (0.20 against 0.15 for q9). The anchor item itself is
not tested. `plot_type = "criterion"` shows how clear the choice is:

``` r

RMdifAnchor(items, dif_var = phq9$gender, anchor = "gini",
            plot_type = "criterion", output = "ggplot")
```

![\*\*Figure 3.\*\* \*Gini criterion over the alignment
points\*](figures/dif-anchor-criterion-1.png)

**Figure 3.** *Gini criterion over the alignment points*

The criterion is highest at q1 (0.412). The peaks at q6 (0.406) and q7
(0.403), about 0.19 logits away, are almost as high, so different sets
of items agree about equally well and the choice of anchor is not clear
in these data. Item q1 is also the item whose threshold spacing differs
between the groups (next section). Its location is about the same in
both groups, which is what the anchor uses, but its thresholds are not.
The forward method, the default, comes from the simulation study. The
Gini anchor point is a check of how much the results depend on the
anchor.

### Threshold spacing

DIF can also change the spacing of an item’s thresholds, which is called
differential step functioning (DSF, [Henninger et al.
2025](#ref-henninger_partial_2025)). Shifting a group’s scale moves all
its thresholds by the same amount, so the distances between them need no
anchor. With `level = "spacing"`, each item’s distances are tested
jointly (a Wald \chi^2 with one degree of freedom fewer than the item
has thresholds).

``` r

RMdifAnchor(items, dif_var = phq9$gender, level = "spacing")
```

| Item |     Chisq |    df |          p |       padj | Flagged | MaxSpacingDiff |
|:-----|----------:|------:|-----------:|-----------:|:--------|---------------:|
| q1   | **10.60** | **2** | **0.0050** | **0.0446** | **yes** |      **1.579** |
| q2   |      5.08 |     2 |     0.0789 |     0.5199 | no      |          0.569 |
| q3   |      1.25 |     2 |     0.5357 |     0.9991 | no      |          0.270 |
| q4   |      5.29 |     2 |     0.0711 |     0.4788 | no      |          1.180 |
| q5   |      6.09 |     2 |     0.0475 |     0.3507 | no      |          1.245 |
| q6   |      3.38 |     2 |     0.1843 |     0.8393 | no      |          0.439 |
| q7   |      4.17 |     2 |     0.1243 |     0.6957 | no      |          0.971 |
| q8   |      3.89 |     2 |     0.1433 |     0.7529 | no      |          0.615 |
| q9   |      3.22 |     2 |     0.1996 |     0.8652 | no      |          0.919 |

DIF in threshold spacing (distances between adjacent thresholds),
partial credit model, ‘Male’ minus ‘Female’. n = 569 of 600 respondents
(Female: 426, Male: 143), 9 items. No anchor is needed for spacing. Wald
chi-square per item, single-step correction (min-p, family-wise error
rate). **Bold** = padj \< 0.05. {.table}

The table gives one test per item. The distance between thresholds k and
k + 1 is the width of the latent range in which category k is the most
likely response, so the distances show which categories differ and in
which direction. The plot gives the difference in each distance, with
the item’s flag from the joint test in its panel label.

``` r

RMdifAnchor(items, dif_var = phq9$gender, level = "spacing",
            output = "ggplot")
```

![\*\*Figure 4.\*\* \*Differences in threshold distances, Male minus
Female\*](figures/dif-spacing-diff-1.png)

**Figure 4.** *Differences in threshold distances, Male minus Female*

The intervals are not corrected for multiple testing, and the flag does
not come from them. An item can be flagged with intervals that include
0, and an item that is not flagged can have an interval that does not,
as for the first distance of q5. `plot_type = "groups"` plots each
group’s own distances, which shows whether a difference is a narrower
category, a category that is never the most likely response in one
group, or both.

``` r

RMdifAnchor(items, dif_var = phq9$gender, level = "spacing",
            output = "ggplot", plot_type = "groups")
```

![\*\*Figure 5.\*\* \*Threshold distances by
gender\*](figures/dif-spacing-groups-1.png)

**Figure 5.** *Threshold distances by gender*

For q1 (“Little interest or pleasure in doing things”), category 1
(“Several days”) spans 2.94 logits for women and 1.36 for men, so men
move from “Several days” to “More than half the days” over a shorter
range of depression than women. The first distance is shorter for men in
all nine items, but only q1 is flagged. Category 2 (“More than half the
days”) spans at most 1.00 logits in either group. Its distance is below
0, so the second and third thresholds are disordered, for women in q9
and for men in q2 and q3. For q2 (“Feeling down, depressed, or
hopeless”) it is -0.15 for men. The spacing distances are available as a
table in the `distances` element of `output = "list"`.

### Single thresholds

With `level = "threshold"`, each threshold is compared between the
groups after linking, with the same anchor as for the item locations,
and the *p*-values are corrected across all thresholds.

``` r

RMdifAnchor(items, dif_var = phq9$gender, level = "threshold")
```

| Item | Threshold | DIF | SE | lower | upper | z | p | padj | Flagged | Anchor | Inclusion |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|:---|:---|---:|
| q1 | c1 | 0.888 | 0.382 | 0.140 | 1.637 | 2.33 | 0.0200 | 0.4052 | no |  | 0.44 |
| q1 | c2 | -0.691 | 0.285 | -1.249 | -0.132 | -2.42 | 0.0153 | 0.3284 | no |  | 0.44 |
| q1 | c3 | -0.384 | 0.293 | -0.959 | 0.191 | -1.31 | 0.1905 | 0.9953 | no |  | 0.44 |
| q2 | c1 | 0.229 | 0.421 | -0.595 | 1.054 | 0.55 | 0.5857 | 1.0000 | no |  | 0.00 |
| q2 | c2 | -0.340 | 0.310 | -0.947 | 0.267 | -1.10 | 0.2726 | 0.9996 | no |  | 0.00 |
| q2 | c3 | **-0.884** | **0.285** | **-1.443** | **-0.326** | **-3.10** | **0.0019** | **0.0460** | **yes** |  | **0.00** |
| q3 | c1 | 0.211 | 0.375 | -0.524 | 0.946 | 0.56 | 0.5739 | 1.0000 | no | yes | 0.56 |
| q3 | c2 | -0.049 | 0.310 | -0.656 | 0.558 | -0.16 | 0.8743 | 1.0000 | no | yes | 0.56 |
| q3 | c3 | -0.319 | 0.271 | -0.850 | 0.212 | -1.18 | 0.2385 | 0.9990 | no | yes | 0.56 |
| q4 | c1 | 1.361 | 0.535 | 0.313 | 2.409 | 2.54 | 0.0109 | 0.2481 | no |  | 0.00 |
| q4 | c2 | 0.181 | 0.326 | -0.457 | 0.819 | 0.56 | 0.5787 | 1.0000 | no |  | 0.00 |
| q4 | c3 | 0.001 | 0.269 | -0.526 | 0.527 | 0.00 | 0.9974 | 1.0000 | no |  | 0.00 |
| q5 | c1 | 1.083 | 0.357 | 0.384 | 1.783 | 3.03 | 0.0024 | 0.0572 | no |  | 0.00 |
| q5 | c2 | -0.161 | 0.308 | -0.765 | 0.443 | -0.52 | 0.6006 | 1.0000 | no |  | 0.00 |
| q5 | c3 | 0.168 | 0.286 | -0.392 | 0.727 | 0.59 | 0.5569 | 1.0000 | no |  | 0.00 |
| q6 | c1 | 0.546 | 0.356 | -0.151 | 1.244 | 1.54 | 0.1246 | 0.9665 | no | yes | 1.00 |
| q6 | c2 | 0.143 | 0.311 | -0.466 | 0.752 | 0.46 | 0.6455 | 1.0000 | no | yes | 1.00 |
| q6 | c3 | -0.296 | 0.272 | -0.829 | 0.237 | -1.09 | 0.2757 | 0.9996 | no | yes | 1.00 |
| q7 | c1 | 0.744 | 0.347 | 0.063 | 1.424 | 2.14 | 0.0321 | 0.5606 | no | yes | 1.00 |
| q7 | c2 | -0.227 | 0.302 | -0.818 | 0.364 | -0.75 | 0.4510 | 1.0000 | no | yes | 1.00 |
| q7 | c3 | -0.084 | 0.269 | -0.611 | 0.442 | -0.31 | 0.7530 | 1.0000 | no | yes | 1.00 |
| q8 | c1 | 0.288 | 0.268 | -0.237 | 0.814 | 1.08 | 0.2819 | 0.9999 | no | yes | 1.00 |
| q8 | c2 | -0.327 | 0.376 | -1.063 | 0.410 | -0.87 | 0.3851 | 1.0000 | no | yes | 1.00 |
| q8 | c3 | -0.629 | 0.424 | -1.460 | 0.201 | -1.49 | 0.1372 | 0.9766 | no | yes | 1.00 |
| q9 | c1 | -0.112 | 0.278 | -0.656 | 0.432 | -0.40 | 0.6864 | 1.0000 | no |  | 0.00 |
| q9 | c2 | -1.031 | 0.359 | -1.735 | -0.327 | -2.87 | 0.0041 | 0.0973 | no |  | 0.00 |
| q9 | c3 | -0.423 | 0.399 | -1.205 | 0.359 | -1.06 | 0.2890 | 0.9999 | no |  | 0.00 |

DIF in thresholds, partial credit model, ‘Male’ minus ‘Female’. n = 569
of 600 respondents (Female: 426, Male: 143), 9 items. Anchor: iterative
forward method (MTT), items in at least half of 100 tie-break orderings:
q3, q6, q7, q8. Wald tests, single-step correction (max-\|z\|,
family-wise error rate). Intervals are not corrected for multiple
testing. **Bold** = padj \< 0.05. {.table}

``` r

RMdifAnchor(items, dif_var = phq9$gender, level = "threshold",
            output = "ggplot")
```

![\*\*Figure 6.\*\* \*Anchored threshold differences by gender, Male
minus Female\*](figures/dif-threshold-plot-1.png)

**Figure 6.** *Anchored threshold differences by gender, Male minus
Female*

The test flags q2 c3, the threshold for the highest category of q2,
which is 0.88 logits lower for men (95% CI 0.33 to 1.44). Given the same
level of depression, men more often respond “Nearly every day” to q2.
This is also where q2’s second and third thresholds are disordered for
men. Threshold tests have more tests to correct for and less information
per test than the item locations, so a difference has to be larger to be
flagged. The q1 pattern from the spacing test is not flagged here: its
first threshold is higher and its second lower for men, and neither
difference is large enough on its own.

### Size of the DIF

A flagged item does not say whether the DIF matters for how the scale is
used ([Meade 2010](#ref-meade_taxonomy_2010)).
[`RMdifImpact()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifImpact.md)
compares two models. Under *keep*, the pooled model scores everyone with
the same item parameters. Under *split*, the DIF items get their own
location in the focal group, and the other items link the groups. The
difference between the two is the bias that keeping the items adds to a
comparison of the groups and to person scores. It is reported in several
units and without a cutoff. The method and its intervals come from a
[simulation
study](https://pgmj.github.io/rasch_book/chapters/dif-impact.html).

``` r

RMdifImpact(items, dif_var = phq9$gender, items = "q9")
```

| Estimator | Units | Delta_keep | Delta_split | SE_Delta | Impact | SE | lower | upper | Pct_of_Delta | SMD | Impact_in_SE |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Sum score | raw points | 0.240 | 0.033 | 0.663 | 0.206 | 0.092 | 0.026 | 0.387 | 618.2 | 0.030 | 0.31 |
| WLE mean | logits | 0.107 | 0.059 | 0.139 | 0.047 | 0.020 | 0.008 | 0.087 | 80.4 | 0.033 | 0.34 |

Impact of keeping the DIF items on the group difference (‘Male’ minus
‘Female’). Impact = Delta_keep - Delta_split, 95% CI by the delta
method. Pct_of_Delta: impact as a percentage of \|Delta_split\|. SMD:
impact / SD (square root of the average of the two group variances).
Impact_in_SE: impact / SE of Delta_split in these data. No threshold is
implied. Split: q9 (8 common items). n = 569 of 600 respondents (Female:
426, Male: 143). {.table}

Keeping q9 makes the mean WLE difference between men and women 0.05
logits larger (95% CI 0.01 to 0.09), which is 0.03 standard deviations
and 0.34 of the standard error of the group difference. For the sum
score the bias is 0.21 raw score points. The percentage of the group
difference is large only because the difference itself is close to zero,
which is one reason the impact is reported in several units. Add
`"latent"` to `estimators` for the latent mean, for analyses in a
latent-variable model.

The bias in a group mean can hide larger bias for persons in parts of
the scale. The local bias is how far a man lands from a woman with the
same latent value when both are scored with the women’s parameters.

``` r

RMdifImpact(items, dif_var = phq9$gender, items = "q9", output = "ggplot")
```

![\*\*Figure 7.\*\* \*Local bias from keeping
q9\*](figures/dif-impact-local-1.png)

**Figure 7.** *Local bias from keeping q9*

`table = "local"` gives the largest local bias in logits and in units of
the standard error of measurement. A cut-off adds classification rates.
At a sum score of 10, proposed for moderate depression by Kroenke et al.
([2001](#ref-kroenke_phq9_2001)), with q2 and q9 split:

``` r

RMdifImpact(items, dif_var = phq9$gender, items = c("q2", "q9"), cut = 10,
            cut_scale = "sum", table = "rates")
```

| Population | By      | Group  | Strategy     | Rate           | Estimate |    SE | lower | upper |
|:-----------|:--------|:-------|:-------------|:---------------|---------:|------:|------:|------:|
| sample     | dif_var | Female | keep         | at or above    |    0.770 | 0.017 | 0.736 | 0.804 |
| sample     | dif_var | Female | keep         | false negative |    0.044 | 0.002 | 0.040 | 0.048 |
| sample     | dif_var | Female | keep         | false positive |    0.032 | 0.002 | 0.029 | 0.035 |
| sample     | dif_var | Female | split        | at or above    |    0.770 | 0.017 | 0.736 | 0.804 |
| sample     | dif_var | Female | split        | false negative |    0.044 | 0.002 | 0.040 | 0.048 |
| sample     | dif_var | Female | split        | false positive |    0.032 | 0.002 | 0.029 | 0.035 |
| sample     | dif_var | Female | keep - split | at or above    |    0.000 | 0.000 | 0.000 | 0.000 |
| sample     | dif_var | Female | keep - split | false negative |    0.000 | 0.000 | 0.000 | 0.000 |
| sample     | dif_var | Female | keep - split | false positive |    0.000 | 0.000 | 0.000 | 0.000 |
| sample     | dif_var | Male   | keep         | at or above    |    0.768 | 0.030 | 0.710 | 0.826 |
| sample     | dif_var | Male   | keep         | false negative |    0.032 | 0.003 | 0.026 | 0.038 |
| sample     | dif_var | Male   | keep         | false positive |    0.040 | 0.004 | 0.032 | 0.048 |
| sample     | dif_var | Male   | split        | at or above    |    0.768 | 0.030 | 0.710 | 0.826 |
| sample     | dif_var | Male   | split        | false negative |    0.032 | 0.003 | 0.026 | 0.038 |
| sample     | dif_var | Male   | split        | false positive |    0.040 | 0.004 | 0.032 | 0.048 |
| sample     | dif_var | Male   | keep - split | at or above    |    0.000 | 0.000 | 0.000 | 0.000 |
| sample     | dif_var | Male   | keep - split | false negative |    0.000 | 0.000 | 0.000 | 0.000 |
| sample     | dif_var | Male   | keep - split | false positive |    0.000 | 0.000 | 0.000 | 0.000 |

Classification at a raw score of 10, as shares of each group, for the
rule these data give (lowest raw score classified at or above the cut,
per group and strategy, in the list output). 95% CI by the delta method.
Split: q2, q9 (7 common items). n = 569 of 600 respondents (Female: 426,
Male: 143). {.table style="width:100%;"}

Keep and split classify the same raw scores in both groups, so keeping
the two items changes no one’s classification at this cut-off in these
data. With several items, `table = "items"` gives the impact of each:

``` r

RMdifImpact(items, dif_var = phq9$gender, items = c("q2", "q9"),
            table = "items")
```

| Item | Estimator | Units      | Impact |    SE | lower | upper |
|:-----|:----------|:-----------|-------:|------:|------:|------:|
| q2   | Sum score | raw points |  0.290 | 0.082 | 0.130 | 0.450 |
| q2   | WLE mean  | logits     |  0.061 | 0.017 | 0.027 | 0.095 |
| q9   | Sum score | raw points |  0.265 | 0.083 | 0.102 | 0.429 |
| q9   | WLE mean  | logits     |  0.060 | 0.019 | 0.023 | 0.098 |

Impact of each item: change in the group difference (‘Male’ minus
‘Female’) when this item is kept and the other DIF items stay split, 95%
CI. Split: q2, q9 (7 common items). n = 569 of 600 respondents (Female:
426, Male: 143). {.table}

Both items make the difference between men and women larger, and
together the bias in the mean WLE difference is 0.11 logits (0.78 of its
standard error).

The DIF is by gender, but the scale may be used to compare other groups.
With `compare_var`, the DIF is still estimated between women and men,
and every person is scored with their gender’s parameters, but the
impact refers to the difference between the groups of `compare_var`.
Here, the comparison is respondents with and without a university
degree:

``` r

uni <- ifelse(phq9$edu == "University", "university", "other")
RMdifImpact(items, dif_var = phq9$gender, items = c("q2", "q9"),
            compare_var = uni)
```

| Estimator | Units | Delta_keep | Delta_split | SE_Delta | Impact | SE | lower | upper | Pct_of_Delta | SMD | Impact_in_SE |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Sum score | raw points | -2.407 | -2.383 | 0.560 | -0.024 | 0.012 | -0.048 | 0.000 | -1 | -0.004 | -0.04 |
| WLE mean | logits | -0.479 | -0.474 | 0.117 | -0.005 | 0.001 | -0.007 | -0.002 | -1 | -0.003 | -0.04 |

Impact of keeping the DIF items on the group difference (‘university’
minus ‘other’, the groups of compare_var). Impact = Delta_keep -
Delta_split, 95% CI by the delta method. Pct_of_Delta: impact as a
percentage of \|Delta_split\|. SMD: impact / SD (square root of the
average of the two group variances). Impact_in_SE: impact / SE of
Delta_split in these data. No threshold is implied. DIF is between
‘Male’ and ‘Female’ (dif_var), and the share of ‘Male’ is .28 in ‘other’
and .22 in ‘university’. The impact grows with the difference between
these shares. With equal shares it nearly cancels, but persons in the
two DIF groups are still shifted relative to each other (table =
“local”). Split: q2, q9 (7 common items). n = 569 of 600 respondents
(Female: 426, Male: 143; other: 264, university: 305). {.table
style="width:100%;"}

The share of men is 0.28 among respondents without a degree and 0.22
among those with one. The bias in a comparison of the two groups depends
on how much these shares differ, so here it is -0.00 logits. The local
bias and the classification rates are unchanged, since a man is still
scored differently from a woman with the same latent value, whatever
group they are compared in.

A study that uses the scale with other group sizes gets the same DIF,
but a different bias relative to its standard error. `target` projects
the results to such a study, here 2 000 women and 2 000 men:

``` r

RMdifImpact(items, dif_var = phq9$gender, items = c("q2", "q9"),
            target = list(n = c(2000, 2000)), table = "projection")
```

| Estimator | Units      | Impact |    SE | lower | upper | SE_Delta | Impact_in_SE |
|:----------|:-----------|-------:|------:|------:|------:|---------:|-------------:|
| Sum score | raw points |  0.496 | 0.111 | 0.278 | 0.714 |    0.218 |         2.27 |
| WLE mean  | logits     |  0.109 | 0.024 | 0.062 | 0.156 |    0.044 |         2.49 |

Projected impact on the group difference (‘Male’ minus ‘Female’) in a
target population of n = 2000 (‘Female’, latent mean 0.42, SD 1.28) and
2000 (‘Male’, latent mean 0.40, SD 1.38). SE_Delta: SE of the group
difference at that size. 95% CI from the present data. Split: q2, q9 (7
common items). n = 569 of 600 respondents (Female: 426, Male: 143).
{.table}

In a study of this size, keeping q2 and q9 biases the mean WLE
difference by 2.49 standard errors of that difference, which can change
whether a test of the group difference rejects.

[`RMdifImpact()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifImpact.md)
models DIF as a shift of all of an item’s thresholds in the focal group.
It does not model DSF, so for an item like q1, where the groups differ
in the spacing of the thresholds and not in their location, the impact
it reports covers only the location part.

## 2. Searching for DIF: Rasch trees and item curves

### Rasch trees

The tests above compare groups specified in advance. A Rasch tree
([Strobl et al. 2015](#ref-strobl_rasch_2015)) searches for DIF across
covariates. The model is fitted to the full sample, each covariate is
tested for parameter instability, and if instability is found, the
sample is split at the covariate value where it is largest. The
procedure repeats within each subgroup. Continuous covariates need no
categories chosen in advance, since the cutpoints are estimated, and
interactions appear as splits within earlier splits.
[`RMdifTree()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifTree.md)
adds an effect size for every item at every split ([Henninger et al.
2025](#ref-henninger_partial_2025)): the Mantel-Haenszel odds ratio on
the ETS Delta scale for dichotomous items, or the partial gamma
coefficient for polytomous items, classified as A (negligible), B
(slight to moderate) or C (moderate to large) ([Holland and Thayer
1986](#ref-holland_differential_1986); [Zwick
2012](#ref-zwick_review_2012)). These boundaries are conventions from
educational testing, not values calibrated to the sample and items, so
the classes are a rough guide to magnitude rather than a test.

In the PHQ-9 data, a tree with gender, age and education splits only on
gender. To show how a tree finds cutpoints on a continuous covariate,
the example below uses simulated data with known DIF by age. Responses
to the nine items are simulated from the partial credit model with the
item thresholds estimated from the PHQ-9 data, for 1500 respondents aged
18 to 80. Item q3 is 1 logit harder for respondents aged 30 or younger,
and item q4 is 1 logit easier for those older than 55. The latent mean
also decreases with age, which is a difference between age groups, not
DIF. A second covariate, `site`, has no DIF.

``` r

# Item thresholds from the PHQ-9 data, centred at zero.
pcm <- psychotools::pcmodel(as.matrix(items))
thr <- psychotools::threshpar(pcm, type = "mode")
thr <- lapply(thr, function(t) unname(t) - mean(unlist(thr)))

# Responses from the partial credit model.
sim_pcm <- function(theta, thr) {
  sapply(thr, function(t) {
    eta <- outer(theta, 0:length(t)) -
      matrix(c(0, cumsum(t)), length(theta), length(t) + 1, byrow = TRUE)
    p <- exp(eta - apply(eta, 1, max))
    p <- p / rowSums(p)
    rowSums(runif(length(theta)) > t(apply(p, 1, cumsum))[, -ncol(p)])
  })
}

set.seed(2026)
n <- 1500
covs <- data.frame(age = sample(18:80, n, replace = TRUE),
                   site = factor(sample(c("A", "B"), n, replace = TRUE)))
theta <- rnorm(n, mean = 0.5 - 0.01 * (covs$age - 50))

# DIF: q3 harder at age 30 or younger, q4 easier above age 55.
thr_young <- thr
thr_young$q3 <- thr$q3 + 1
thr_old <- thr
thr_old$q4 <- thr$q4 - 1
band <- cut(covs$age, c(0, 30, 55, Inf))
thr_by_band <- list(thr_young, thr, thr_old)

sim_items <- items[rep(1, n), ]
rownames(sim_items) <- NULL
for (b in 1:3) {
  rows <- as.integer(band) == b
  sim_items[rows, ] <- sim_pcm(theta[rows], thr_by_band[[b]])
}
```

``` r

RMdifTree(sim_items, covariates = covs)
```

**Node 1 – age \<= 30 (n left = 303, n right = 1197)**

| Item   | EffectSize |        SE | Class | Flagged |
|:-------|-----------:|----------:|:------|:--------|
| q1     |      0.087 |     0.059 | A     | no      |
| q2     |      0.033 |     0.061 | A     | no      |
| **q3** |  **0.614** | **0.042** | **C** | **yes** |
| **q4** |  **0.227** | **0.067** | **B** | **yes** |
| q5     |     -0.118 |     0.059 | A     | no      |
| q6     |      0.047 |     0.062 | A     | no      |
| q7     |      0.044 |     0.062 | A     | no      |
| q8     |     -0.064 |     0.061 | A     | no      |
| q9     |      0.020 |     0.061 | A     | no      |

**Node 3 – age \<= 55 (n left = 595, n right = 602)**

| Item   | EffectSize |        SE | Class | Flagged |
|:-------|-----------:|----------:|:------|:--------|
| q1     |     -0.057 |     0.055 | A     | no      |
| q2     |      0.060 |     0.055 | A     | no      |
| q3     |      0.098 |     0.056 | A     | no      |
| **q4** |  **0.466** | **0.053** | **C** | **yes** |
| q5     |      0.002 |     0.053 | A     | no      |
| q6     |     -0.019 |     0.055 | A     | no      |
| q7     |     -0.039 |     0.054 | A     | no      |
| q8     |     -0.003 |     0.058 | A     | no      |
| q9     |      0.006 |     0.056 | A     | no      |

Partial Credit Tree (9 items). n = 1500 respondents. Effect size:
partial gamma (B/C thresholds = 0.21 / 0.31). alpha = 0.05. Iterative
purification applied (Bjorner et al. 1998). p-values adjusted by
Benjamini-Hochberg (false discovery rate). Flagged (Class B or C): 3 /
18 (item x split combinations). **Bold** rows are flagged. {.table}

The tree splits twice on age (age \<= 30 and age \<= 55), close to the
cutpoints of 30 and 55 used in the simulation, and not on `site`. At
each split, the item with DIF in the subgroup that the split separates
has the largest effect size. An item can also have an effect size above
zero at a split where it has no DIF of its own, when a later split
separates the respondents who have it, as q4 at the first split. With
`output = "plot"`, the tree is drawn with the item thresholds in each
terminal node.

``` r

RMdifTree(sim_items, covariates = covs, output = "plot")
```

![\*\*Figure 8.\*\* \*Partial credit tree for the simulated
data\*](figures/dif-tree-plot-1.png)

**Figure 8.** *Partial credit tree for the simulated data*

A tree fitted to one sample can depend on that sample. With
`stability = TRUE`, the tree is refitted to 100 subsamples (by default),
and the result gives how often each covariate is selected.

``` r

stab <- RMdifTree(sim_items, covariates = covs, stability = TRUE,
                  output = "list")$stability
stab
#>   Variable    Type Selected_orig Selection_freq_pct Cutpoint_orig Cutpoint_mean
#> 1      age numeric          TRUE                100            30      30.51485
#> 2      age numeric          TRUE                100            55      54.08000
#> 3     site  factor         FALSE                  0            NA            NA
#>   Cutpoint_sd
#> 1   0.9446043
#> 2   2.8450915
#> 3          NA
```

Age was selected in 100% of the subsamples and site in 0%. With two
splits on age, the table has one row per cutpoint of the tree. Each
subsample cutpoint is assigned to the nearest of them, and the mean of
the assigned cutpoints is 30.51 (SD 0.94) for the cutpoint at 30 and
54.08 (SD 2.85) for the cutpoint at 55. In the real PHQ-9 data, gender
was selected in fewer than a third of the subsamples, so that split
depends more on the sample. The subsamples are smaller than the full
sample and have less power to detect DIF, so a low frequency does not
show that there is no DIF. With the simulated design, the tree found
both age cutpoints in 13 of 15 datasets simulated with different seeds,
and split on `site` in 2 of them.

### From a tree to anchored tests

A split shows that some item parameters differ, and the effect sizes
show which items. To test the items, thresholds or spacing between two
terminal nodes, or to estimate the impact of the DIF, use the nodes as
groups in
[`RMdifAnchor()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifAnchor.md)
or
[`RMdifImpact()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifImpact.md).
With `output = "list"`, `membership` gives each respondent’s terminal
node and the rule that defines it.

``` r

memb <- tree_res$membership
head(memb)
#>   Row Node           Rule
#> 1   1    4 30 < age <= 55
#> 2   2    5       age > 55
#> 3   3    4 30 < age <= 55
#> 4   4    4 30 < age <= 55
#> 5   5    5       age > 55
#> 6   6    5       age > 55
table(memb$Rule)
#> 
#> 30 < age <= 55      age <= 30       age > 55 
#>            595            303            602
```

[`RMdifAnchor()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifAnchor.md)
compares two groups, so with three terminal nodes the respondents in the
third are set to missing. Here the youngest group is compared with the
middle one:

``` r

young_mid <- ifelse(memb$Rule %in% c("age <= 30", "30 < age <= 55"),
                    memb$Rule, NA)
table(young_mid, useNA = "ifany")
#> young_mid
#> 30 < age <= 55      age <= 30           <NA> 
#>            595            303            602
RMdifAnchor(sim_items, dif_var = young_mid, reference = "30 < age <= 55")
```

| Item | DIF | SE | lower | upper | z | p | padj | Flagged | Anchor | Inclusion |
|:---|---:|---:|---:|---:|---:|---:|---:|:---|:---|---:|
| q1 | 0.209 | 0.112 | -0.011 | 0.429 | 1.86 | 0.0631 | 0.4161 | no | yes | 0.55 |
| q2 | -0.036 | 0.146 | -0.321 | 0.249 | -0.25 | 0.8054 | 1.0000 | no |  | 0.00 |
| q3 | **1.042** | **0.111** | **0.824** | **1.260** | **9.36** | **\< 0.0001** | **0.0001** | **yes** |  | **0.00** |
| q4 | -0.263 | 0.185 | -0.626 | 0.100 | -1.42 | 0.1562 | 0.7532 | no | yes | 1.00 |
| q5 | -0.211 | 0.125 | -0.455 | 0.034 | -1.69 | 0.0912 | 0.5450 | no |  | 0.45 |
| q6 | -0.049 | 0.115 | -0.275 | 0.177 | -0.42 | 0.6716 | 0.9997 | no | yes | 1.00 |
| q7 | 0.012 | 0.108 | -0.200 | 0.224 | 0.11 | 0.9145 | 1.0000 | no | yes | 1.00 |
| q8 | -0.012 | 0.100 | -0.208 | 0.183 | -0.12 | 0.9010 | 1.0000 | no | yes | 1.00 |
| q9 | 0.104 | 0.096 | -0.084 | 0.292 | 1.08 | 0.2796 | 0.9329 | no | yes | 1.00 |

DIF in item locations, partial credit model, ‘age \<= 30’ minus ‘30 \<
age \<= 55’. n = 898 of 1500 respondents (30 \< age \<= 55: 595, age \<=
30: 303), 9 items. Anchor: iterative forward method (MTT), items in at
least half of 100 tie-break orderings: q1, q4, q6, q7, q8, q9. Wald
tests, single-step correction (max-\|z\|, family-wise error rate).
Intervals are not corrected for multiple testing. **Bold** = padj \<
0.05. {.table style="width:100%;"}

The test flags q3, which is 1.04 logits harder for respondents aged 30
or younger than for those aged 31 to 55 (simulated: 1 logit). The rows
outside the two nodes are dropped with a message, as for any missing
`dif_var`. The groups were chosen by the tree in the same data, at the
covariate values where the parameters differ most, so the *p*-values of
the follow-up test are too small. Use the follow-up to see which items
differ, in which direction, and by how much. For a test of the split,
grow the tree in one half of the sample and test the nodes in the other.

### Item curves and partial gamma: screening

[`RMitemICCPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemICCPlot.md)
with `dif_var` plots each group’s observed item mean within class
intervals of the total score, together with the expected curve, and
annotates each item with its partial gamma coefficient ([Kreiner
2007](#ref-kreiner_validity_2007); [Christensen et al.
2021](#ref-christensen_psychometric_2021)). Partial gamma is the
association between the item and the group within strata of the total
score, which includes the item and every other item.

``` r

RMitemICCPlot(items, dif_var = phq9$gender, error_band = TRUE)
```

![\*\*Figure 9.\*\* \*Conditional item characteristic curves by
gender\*](figures/dif-icc-1.png)

**Figure 9.** *Conditional item characteristic curves by gender*

For *p*-values,
[`RMdifGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaCutoff.md)
simulates datasets from the model without DIF and
[`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md)
compares the observed coefficients with them, with a correction across
items (the Westfall-Young step-down by default).

``` r

difpg <- RMdifGammaCutoff(items, dif_var = phq9$gender, iterations = 1000,
                          seed = 5)
RMdifGamma(items, cutoff = difpg, dif_var = phq9$gender, p_value = TRUE)
```

| Item | Partial gamma |    SE | Gamma low | Gamma high |      p | p (adj) | Flagged |
|:-----|--------------:|------:|----------:|-----------:|-------:|--------:|:--------|
| q1   |         0.251 | 0.104 |    -0.178 |      0.195 | 0.0080 |  0.0639 | FALSE   |
| q2   |         0.411 | 0.094 |    -0.179 |      0.175 | 0.0010 |  0.0010 | TRUE    |
| q3   |         0.064 | 0.103 |    -0.182 |      0.194 | 0.5135 |  0.7502 | FALSE   |
| q4   |        -0.092 | 0.114 |    -0.185 |      0.214 | 0.3556 |  0.7502 | FALSE   |
| q5   |        -0.286 | 0.092 |    -0.170 |      0.195 | 0.0020 |  0.0110 | TRUE    |
| q6   |        -0.155 | 0.105 |    -0.184 |      0.187 | 0.1069 |  0.4266 | FALSE   |
| q7   |        -0.075 | 0.102 |    -0.206 |      0.172 | 0.4496 |  0.7502 | FALSE   |
| q8   |        -0.112 | 0.102 |    -0.204 |      0.195 | 0.2797 |  0.7502 | FALSE   |
| q9   |         0.180 | 0.100 |    -0.207 |      0.199 | 0.0919 |  0.4266 | FALSE   |

Partial gamma DIF analysis. n = 569 of 600 respondents (complete cases).
Two-sided bootstrap p-values from 1000 iterations; multiplicity
correction: Westfall-Young step-down (FWER); flagged at padj \< 0.05.
p-values cannot be smaller than 1/(1000+1) = 0.001. The interval is
shown as description and is not the decision rule. Positive gamma
indicates higher scores in higher DIF group levels. {.table}

Partial gamma flags q2 and q5, while the anchored test flagged q9. The
difference comes from what each item is compared with. The total score
has no anchor and includes the items with DIF, so real DIF in one item
induces artificial DIF of the opposite sign in the others ([Andrich and
Hagquist 2012](#ref-andrich_real_2012)). The simulations behind the
*p*-values have no DIF in any item, so a flag shows that the data differ
from no DIF anywhere, not that the flagged item has DIF of its own. The
correction across items does not change this.

[`RMdifTree()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifTree.md)
reduces the problem with iterative purification ([Henninger et al.
2025](#ref-henninger_partial_2025)). Items classified as B or C are left
out of the total score, and the coefficients are computed again. A tree
with gender as the only covariate shows the effect:

``` r

pg_none <- RMdifTree(items, covariates = phq9["gender"],
                     purification = "none", output = "dataframe")
pg_iter <- RMdifTree(items, covariates = phq9["gender"],
                     output = "dataframe")
```

| Item | Gamma_none | Class_none | Gamma_iterative | Class_iterative |
|:-----|-----------:|:-----------|----------------:|:----------------|
| q1   |      0.251 | B          |           0.278 | B               |
| q2   |      0.411 | B          |           0.408 | B               |
| q3   |      0.064 | A          |           0.162 | A               |
| q4   |     -0.092 | A          |          -0.060 | A               |
| q5   |     -0.286 | B          |          -0.161 | A               |
| q6   |     -0.155 | A          |           0.030 | A               |
| q7   |     -0.075 | A          |           0.017 | A               |
| q8   |     -0.112 | A          |          -0.012 | A               |
| q9   |      0.180 | A          |           0.220 | A               |

Partial gamma at the gender split without and with iterative
purification. Both with the false discovery rate correction. {.table}

Without purification, q1, q2 and q5 are classified as B or C. With
purification, q1 and q2 are, and q5 moves to A. Leaving the DIF items
out of the total score shifts every other coefficient in the same
direction, which is the pattern artificial DIF gives. A screen can also
miss DIF: q9, which the anchored test flags, has a partial gamma of
0.220 (class A) and is not flagged by
[`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md).
Partial gamma and the item curves are useful to screen for DIF and to
show what differs, without fitting a model. To decide which items have
DIF and how large it is, use the anchored tests in section 1.

## 3. Category functioning by group

[`RMitemCatFitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatFitPlot.md)
with `dif_var` draws each group’s category curves against predictions
from one fit to all respondents. Under the Rasch model without DIF, an
item’s responses are independent of the group given the total score
([Kreiner and Christensen 2011](#ref-kreiner_item_2011)), whatever the
groups’ latent distributions. Curves that separate between groups
therefore point to DIF, and curves that depart from the model together
point to misfit of the item for everyone. Each curve gets a simultaneous
95% band from permutations of the group labels within total scores, and
points outside their band are ringed. The bands are not corrected across
curves, so some points fall outside by chance. The plots show where
items differ between groups and do not give *p*-values. They are three
views of the same data.

The calibration plot shows, for each step X \ge k (a response in
category k or higher), the observed probability of the step against the
probability the model predicts given the total score ([Dimitriadis et
al. 2021](#ref-dimitriadis2021); [Säilynoja et al.
2025](#ref-sailynoja2025)).

``` r

RMitemCatFitPlot(items, type = "calibration", dif_var = phq9$gender,
                 seed = 1)
```

![\*\*Figure 10.\*\* \*Calibration of the cumulative events by
gender\*](figures/dif-catfit-calibration-1.png)

**Figure 10.** *Calibration of the cumulative events by gender*

For q1, women are below the band at the step X \ge 2 in the middle of
the range, and men above it, so given the total score men more often
respond “More than half the days” or higher. This is the narrower
category 1 for men from the spacing test. For q2, men are above the band
at X \ge 3, the step whose threshold the anchored test flagged.

The adjacent-category plot shows, among respondents in either of two
adjacent categories, the share in the upper one at each total score.

``` r

RMitemCatFitPlot(items, type = "adjacent", dif_var = phq9$gender, seed = 1)
```

![\*\*Figure 11.\*\* \*Adjacent categories by
gender\*](figures/dif-catfit-adjacent-1.png)

**Figure 11.** *Adjacent categories by gender*

The residual plot shows, within groups of total scores, observed minus
expected counts in each category, standardized, for each group.

``` r

RMitemCatFitPlot(items, type = "residuals", dif_var = phq9$gender, seed = 1)
```

![\*\*Figure 12.\*\* \*Category residuals by
gender\*](figures/dif-catfit-residuals-1.png)

**Figure 12.** *Category residuals by gender*

In these data, few points in the adjacent-category and residual plots
fall outside their bands, and none for q1 or q2 at the steps described
above. `type = "restscore"` is not available with `dif_var`, and `fit`
from
[`RMitemCatFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatFit.md)
cannot be combined with it, since those simulations do not include
groups.

## When the methods disagree

The anchored test flags the location of q9, the spacing test q1, the
threshold test the highest threshold of q2, and partial gamma q2 and q5.
The methods measure DIF against different references. The anchored tests
compare each item with the anchor items, while partial gamma conditions
on the total score, which includes the items with DIF. A partial gamma
flag without an anchored flag, as for q5, may be artificial DIF.
Purification moved q5 to A, but its anchored difference of 0.36 logits
(unadjusted *p* = 0.013) is not flagged after the correction, so it may
also be real DIF too small to detect here. Partial gamma also responds
to differences in threshold spacing ([Henninger et al.
2025](#ref-henninger_partial_2025)), and a DIF pattern that changes the
spacing can leave the location unchanged, as for q1. The anchored tests
decide which items have DIF. Read them with the category plots to see
what differs, and with
[`RMdifImpact()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifImpact.md)
to judge whether it matters for how the scale is used. The anchored
results also depend on the anchor, which the Gini anchor point checks.

## References

Andersen, Erling B. 1973. “A Goodness of Fit Test for the Rasch Model.”
*Psychometrika* 38 (1): 123–40. <https://doi.org/10.1007/BF02291180>.

Andrich, David, and Curt Hagquist. 2012. “Real and Artificial
Differential Item Functioning.” *Journal of Educational and Behavioral
Statistics* 37 (3): 387–416. <https://doi.org/10.3102/1076998611411913>.

Christensen, Karl Bang, Jonathan D. Comins, Michael R. Krogsgaard, et
al. 2021. “Psychometric Validation of PROM Instruments.” *Scandinavian
Journal of Medicine & Science in Sports* 31 (6): 1225–38.
<https://doi.org/10.1111/sms.13908>.

Dimitriadis, Timo, Tilmann Gneiting, and Alexander I. Jordan. 2021.
“Stable Reliability Diagrams for Probabilistic Classifiers.”
*Proceedings of the National Academy of Sciences* 118 (8): e2016191118.
<https://doi.org/10.1073/pnas.2016191118>.

Henninger, Mirka, Jan Radek, Marie-Ann Sengewald, and Carolin Strobl.
2025. “Partial Credit Trees Meet the Partial Gamma Coefficient for
Quantifying DIF and DSF in Polytomous Items.” *Behaviormetrika* 52:
221–57. <https://doi.org/10.1007/s41237-024-00252-3>.

Holland, Paul W., and Dorothy T. Thayer. 1986. “Differential Item
Functioning and the Mantel-Haenszel Procedure.” *ETS Research Report
Series* 1986 (2): i–24.
<https://doi.org/10.1002/j.2330-8516.1986.tb00186.x>.

Kopf, Julia, Achim Zeileis, and Carolin Strobl. 2015. “A Framework for
Anchor Methods and an Iterative Forward Approach for DIF Detection.”
*Applied Psychological Measurement* 39 (2): 83–103.
<https://doi.org/10.1177/0146621614544195>.

Kreiner, Svend. 2007. “Validity and Objectivity: Reflections on the Role
and Nature of Rasch Models.” *Nordic Psychology* 59 (3): 268–98.
<https://doi.org/10.1027/1901-2276.59.3.268>.

Kreiner, Svend, and Karl Bang Christensen. 2011. “Item Screening in
Graphical Loglinear Rasch Models.” *Psychometrika* 76 (2): 228–56.
<https://doi.org/10.1007/s11336-011-9203-y>.

Kroenke, Kurt, Robert L. Spitzer, and Janet B. W. Williams. 2001. “The
PHQ-9: Validity of a Brief Depression Severity Measure.” *Journal of
General Internal Medicine* 16 (9): 606–13.
<https://doi.org/10.1046/j.1525-1497.2001.016009606.x>.

Meade, Adam W. 2010. “A Taxonomy of Effect Size Measures for the
Differential Functioning of Items and Scales.” *Journal of Applied
Psychology* 95 (4): 728–43. <https://doi.org/10.1037/a0018966>.

Säilynoja, Teemu, Andrew R. Johnson, Osvaldo A. Martin, and Aki Vehtari.
2025. *Recommendations for Visual Predictive Checks in Bayesian
Workflow*. arXiv preprint. <https://doi.org/10.48550/arXiv.2503.01509>.

Strobl, Carolin, Julia Kopf, Lucas Kohler, Timo von Oertzen, and Achim
Zeileis. 2021. “Anchor Point Selection: Scale Alignment Based on an
Inequality Criterion.” *Applied Psychological Measurement* 45 (3):
214–30. <https://doi.org/10.1177/0146621621990743>.

Strobl, Carolin, Julia Kopf, and Achim Zeileis. 2015. “Rasch Trees: A
New Method for Detecting Differential Item Functioning in the Rasch
Model.” *Psychometrika* 80 (2): 289–316.
<https://doi.org/10.1007/s11336-013-9388-3>.

Zwick, Rebecca. 2012. “A Review of ETS Differential Item Functioning
Assessment Procedures: Flagging Rules, Minimum Sample Size Requirements,
and Criterion Refinement.” *ETS Research Report Series* 2012 (1): i–30.
<https://doi.org/10.1002/j.2333-8504.2012.tb02290.x>.
