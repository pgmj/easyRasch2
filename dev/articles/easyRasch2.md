# A Rasch analysis workflow with easyRasch2

## Overview

This vignette walks through the steps of a Rasch analysis using data
from the nine-item Patient Health Questionnaire (PHQ-9; Kroenke et al.
([2001](#ref-kroenke_phq9_2001))). The example follows the four
psychometric criteria proposed by Christensen et al.
([2021](#ref-christensen_psychometric_2021)) for the validation of
patient-reported outcome measures (PROMs):

1.  **Unidimensionality** — the items measure a single latent construct.
2.  **Local independence** — after conditioning on the latent trait,
    item responses are independent of each other.
3.  **Ordered response category thresholds** (monotonicity) — moving up
    the latent trait increases the probability of higher categories.
4.  **Invariance / no DIF** — item parameters are the same across
    relevant external groups (e.g. gender).

We then move on to complementary descriptors that are commonly reported
alongside the four criteria above:

- Targeting — how well person and item locations overlap on the latent
  continuum.
- Reliability — how precisely the scale separates respondents, overall
  and at each point on the scale.
- Person fit — unexpected response patterns.
- Item and person parameters — estimates for reuse in scoring.

For a more extensive treatment of Rasch analysis in R, see
<https://pgmj.github.io/raschrvignette/RaschRvign.html>. For a Bayesian
sibling package, see <https://pgmj.github.io/easyRaschBayes/>.

> **NOTE:** use 1000 to 2000 iterations in the simulation-based
> functions for a final analysis. Bootstrap *p*-values are estimated
> from the simulations, so an item whose *p*-value is close to the alpha
> level can be flagged with one seed and not with another. How often
> this happens depends on how many items are near that boundary. When
> the data fit the model it is rare. In simulations with misfitting
> items, two analyses with different seeds disagreed about at least one
> item in about 10% of datasets at 400 iterations and 4% at 2000
> ([Johansson 2026](#ref-johansson_simulationbased_2026)). Setting
> `seed` makes an analysis reproducible; more iterations make its
> decisions depend less on the seed (see
> [`?"easyRasch2-reproducibility"`](https://pgmj.github.io/easyRasch2/dev/reference/easyRasch2-reproducibility.md)).
> Several functions default to fewer than 1000 iterations, so set
> `iterations` in each call, as this vignette does. A false discovery
> rate correction (`correction = "fdr_bh"` or `"fdr_by"`) needs far more
> iterations than the default family-wise one, because a bootstrap
> *p*-value can be no smaller than 1/(B+1). Under it, flags can also
> change with the seed when a *p*-value is not close to alpha.

The simulation functions run in parallel when the `mirai` package is
installed and `options(mc.cores)` is set. Replace `4` with the number of
high-performance CPU cores your computer has available. The results do
not depend on the number of cores, so a `seed` gives the same result in
parallel and sequentially.

``` r

options(mc.cores = 4)
```

## Data

The bundled `phq9` dataset is a 600-respondent subsample of the PHQ-9
module from the U.S. National Health and Nutrition Examination Survey
(NHANES, September 2024 release) with complete responses on all nine
items. Respondents with a sum score of zero were reduced to 8, so
symptom levels are much higher than in the NHANES population. NHANES
microdata are released to the public domain by the U.S. federal
government.

``` r

library(easyRasch2)
data(phq9)
items <- phq9[, 1:9]   # 9 item columns, scored 0..3

# add item information
item_desc <- c(
  "Little interest or pleasure in doing things",
  "Feeling down, depressed, or hopeless",
  "Trouble falling or staying asleep, or sleeping too much",
  "Feeling tired or having little energy",
  "Poor appetite or overeating",
  "Feeling bad about yourself - or that you are a failure or have let yourself or your family down",
  "Trouble concentrating on things, such as reading the newspaper or watching television",
  "Moving or speaking so slowly that other people could have noticed",
  "Thoughts that you would be better off dead or of hurting yourself in some way"
)

item_resp <- c("Not at all","Several days","More than \nhalf the days","Nearly every day")
```

``` r

str(items)
#> 'data.frame':    600 obs. of  9 variables:
#>  $ q1: int  3 0 1 2 3 3 1 3 2 1 ...
#>  $ q2: int  3 0 2 3 3 3 1 3 2 0 ...
#>  $ q3: int  3 1 3 0 3 1 0 3 2 0 ...
#>  $ q4: int  3 1 3 2 3 3 1 3 2 0 ...
#>  $ q5: int  3 0 3 2 3 2 0 1 2 0 ...
#>  $ q6: int  3 2 3 2 3 2 2 3 3 0 ...
#>  $ q7: int  3 3 3 2 3 2 2 3 3 0 ...
#>  $ q8: int  1 0 2 0 3 3 0 0 1 0 ...
#>  $ q9: int  3 0 0 2 3 1 2 0 0 0 ...
summary(rowSums(items))
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>    0.00   10.00   16.00   15.41   21.00   27.00
table(phq9$gender, useNA = "ifany")
#> 
#> Female   Male   <NA> 
#>    426    143     31
summary(phq9$age)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   15.00   26.00   33.00   36.06   44.00   85.00
```

### Descriptive plots

Before fitting any model it is worth eyeballing the response
distributions:

``` r

hist(rowSums(items), col = "lightblue", main = "", xlab = "Ordinal sum scores")
```

![\*\*Figure 1.\*\* \*Histogram of ordinal sum
scores\*](figures/rasch-hist-plot-1.png)

**Figure 1.** *Histogram of ordinal sum scores*

``` r

RMplotBar(items, ncol = 2)
```

![\*\*Figure 2.\*\* \*Faceted bar chart of response
distributions\*](figures/rasch-bar-plot-1.png)

**Figure 2.** *Faceted bar chart of response distributions*

``` r

RMplotStackedbar(items, show_percent = TRUE)
```

![\*\*Figure 3.\*\* \*Stacked-bar response
distribution\*](figures/rasch-stackedbar-plot-1.png)

**Figure 3.** *Stacked-bar response distribution*

## 1. Unidimensionality

`easyRasch2` provides several complementary unidimensionality
diagnostics that can be combined for a robust conclusion:

- item-level conditional infit MSQ statistics ([Müller
  2020](#ref-muller_item_2020))
- item-level item-restscore associations with Goodman-Kruskal’s \gamma
  (gamma) ([Kreiner 2011](#ref-kreiner_note_2011))
- confirmatory factor analysis (CFA) with WLSMV estimator for ordinal
  data
- principal components analysis (PCA) of the standardized residuals
  ([Chou and Wang 2010](#ref-chou_checking_2010))
- Martin-Löf test with Monte-Carlo *p*-values ([Christensen and Kreiner
  2007](#ref-christensenMonteCarloApproach2007))

### Conditional infit MSQ

It is important to note that the
[`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md)
function uses **conditional** infit, which is both robust to different
sample sizes and makes ZSTD unnecessary ([Müller
2020](#ref-muller_item_2020)). Müller also questions the usefulness of
outfit, and my simulation studies ([Johansson
2025](#ref-johansson_detecting_2025),
[2026](#ref-johansson_simulationbased_2026)) reached the same
conclusion. Thus, outfit is not reported.

Conditional item infit mean-square statistics flag items whose response
patterns deviate from the Rasch expectation. With
[`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md),
per-item highest-density intervals serve as the reference instead of
rule-of-thumb cutoffs ([Johansson 2025](#ref-johansson_detecting_2025)).
Passing the
[`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md)
object to RMitemInfit() flags items on a multiplicity-corrected
bootstrap *p*-value, with family-wise error rate (FWER; the default) or
false discovery rate (FDR) correction, and the interval is reported
alongside as a description of where a fitting item’s statistic is
expected to fall ([Johansson
2026](#ref-johansson_simulationbased_2026)).

> **NOTE:**
> [`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md),
> [`RMitemRestscore()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemrestscore.md),
> [`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md),
> [`RMlocdepGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md),
> [`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md)
> and
> [`RMitemInfitMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitMI.md)
> use the corrected *p*-value whenever the full cutoff object is
> supplied.
> [`RMdimCFA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFA.md)
> and
> [`RMdimResidualPCA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimResidualPCA.md)
> take `p_value = TRUE` as an opt-in.

``` r

infit_cut <- RMitemInfitCutoff(items, iterations = 1000,
                           seed = 3)
RMitemInfit(items, cutoff = infit_cut)
```

| Item | Infit MSQ | Infit low | Infit high |      p | p (adj) | Flagged  | Relative location |
|:-----|----------:|----------:|-----------:|-------:|--------:|:---------|------------------:|
| q1   |     0.946 |     0.910 |      1.090 | 0.2607 |  0.4496 |          |             -0.56 |
| q2   |     0.778 |     0.908 |      1.099 | 0.0010 |  0.0010 | overfit  |             -0.76 |
| q3   |     1.234 |     0.897 |      1.102 | 0.0010 |  0.0010 | underfit |             -0.83 |
| q4   |     0.835 |     0.907 |      1.104 | 0.0030 |  0.0110 | overfit  |             -1.48 |
| q5   |     1.069 |     0.902 |      1.100 | 0.1798 |  0.4496 |          |             -0.58 |
| q6   |     0.895 |     0.896 |      1.098 | 0.0440 |  0.1618 |          |             -0.76 |
| q7   |     0.986 |     0.901 |      1.103 | 0.7812 |  0.7812 |          |             -0.66 |
| q8   |     1.260 |     0.904 |      1.116 | 0.0010 |  0.0010 | underfit |              0.97 |
| q9   |     1.315 |     0.895 |      1.117 | 0.0010 |  0.0010 | underfit |              0.79 |

MSQ values based on conditional estimation. n = 600 respondents.
Two-sided bootstrap p-values from 1000 iterations, multiplicity
correction: Westfall-Young step-down (FWER). Flagged on the corrected
p-value at alpha = 0.05. p-values cannot be smaller than 1/(1000+1) =
0.001. Flagged: underfit (infit \> 1) / overfit (infit \< 1). {.table}

You can also get a plot summarizing simulated and observed item infit,
using
[`RMitemInfitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitPlot.md).
Since conditional infit needs complete data, sibling functions that
combine multiple imputation with conditional infit are useful when you
have partial missingness:
[`RMitemInfitMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitMI.md)
and
[`RMitemInfitCutoffMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoffMI.md).

Based on the table, items 3, 8 and 9 underfit the Rasch model, while
items 2 and 4 are overfit. Item 2 is “Feeling down, depressed, or
hopeless”, which is a very general item in terms of measuring
depression, so this is expected.

A low item fit value, often referred to as an item being “overfit” to
the Rasch model, indicates that responses may be too predictable. This
is often the case for items that are very general/broad in scope in
relation to the latent variable. You will often find overfitting items
to also have local dependence (residual correlations) issues with other
items. Overfit may be likened to having a much stronger factor loading
than other items in a confirmatory factor analysis or a higher level of
discrimination in an Item Response Theory model with two or more
parameters.

A high item fit value, often referred to as being “underfit” to the
Rasch model, can indicate several things. Often underfit is due to
multidimensionality or a question that is difficult to interpret and
thus has noisy response data. The latter could for instance be caused by
a question that asks about two things at the same time, or is ambiguous
for other reasons.

### Item-restscore

Item-restscore uses Goodman-Kruskal’s \gamma (gamma) and shows the
expected and observed correlation between an item and a score based on
the rest of the items ([Kreiner 2011](#ref-kreiner_note_2011)).
Similarly, but inverted, to item infit, a lower observed correlation
value than expected indicates underfit, that the item may not belong to
the dimension. A higher than expected observed value indicates an
overfitting and possibly redundant item. Overfitting items will often
also show issues with local dependency.

Without a cutoff,
[`RMitemRestscore()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemrestscore.md)
uses an asymptotic *p*-value that is miscalibrated under the Rasch
model: it flags too many items as overfit in small samples and too few
as underfit at any sample size ([simulation
study](https://pgmj.github.io/rasch_book/chapters/restscore-asymptotic-null.html)),
which is in line with the asymptotic test detecting underfit less often
than infit in an earlier simulation study ([Johansson
2025](#ref-johansson_detecting_2025)). As for infit, passing the full
[`RMitemRestscoreCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscoreCutoff.md)
object instead flags items on a multiplicity-corrected bootstrap
*p*-value, and in simulation this test was more sensitive than infit to
overfit and about equally sensitive to underfit.

``` r

rs_cut <- RMitemRestscoreCutoff(items, iterations = 1000,
                                seed = 8)
RMitemRestscore(items, cutoff = rs_cut)
```

| Item | Observed | Expected | Difference | Diff low | Diff high | p | p (adj) | Flagged | Rel. location |
|:---|---:|---:|---:|---:|---:|---:|---:|:---|---:|
| q1 | 0.66 | 0.62 | 0.041 | -0.037 | 0.040 | 0.0400 | 0.2557 |  | -0.56 |
| q2 | 0.72 | 0.62 | 0.102 | -0.038 | 0.041 | 0.0020 | 0.0020 | overfit | -0.76 |
| q3 | 0.57 | 0.63 | -0.059 | -0.033 | 0.044 | 0.0040 | 0.0420 | underfit | -0.83 |
| q4 | 0.71 | 0.62 | 0.097 | -0.041 | 0.051 | 0.0020 | 0.0020 | overfit | -1.48 |
| q5 | 0.62 | 0.62 | -0.001 | -0.040 | 0.041 | 0.8991 | 1.0000 |  | -0.58 |
| q6 | 0.69 | 0.63 | 0.065 | -0.038 | 0.040 | 0.0020 | 0.0100 | overfit | -0.76 |
| q7 | 0.64 | 0.62 | 0.020 | -0.048 | 0.037 | 0.3676 | 1.0000 |  | -0.66 |
| q8 | 0.55 | 0.63 | -0.083 | -0.047 | 0.039 | 0.0040 | 0.0080 | underfit | 0.97 |
| q9 | 0.59 | 0.64 | -0.046 | -0.041 | 0.040 | 0.0340 | 0.1958 |  | 0.79 |

Item-restscore associations. n = 600 respondents. Equal-tailed
parametric bootstrap p-values for the difference from 1000 iterations,
conditional DGP, multiplicity correction: Westfall-Young step-down
(FWER). p-values cannot be smaller than 2/(1000+1) = 0.002. Flagged
(adj. p \< 0.05): overfit = observed above expected
(over-discrimination, often local dependence); underfit = below
(under-discrimination, often multidimensionality/noise). {.table
style="width:100%;"}

[`RMitemRestscorePlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscorePlot.md)
shows the simulated and observed differences in a plot.

Item-restscore found items 2, 4 and 6 to be overfit and items 3 and 8 to
be underfit. It agrees with infit on items 2, 3, 4 and 8, adds item 6 as
overfit, and does not flag item 9 (adjusted *p* = 0.20), which infit
flags. The asymptotic test, `RMitemRestscore(items)` without a cutoff,
misses the underfit of item 3. The two methods are best used together.

### CFA-based cutoffs for CFI / RMSEA and item loadings

[`RMdimCFACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFACutoff.md)
simulates data from a unidimensional PCM and fits a unidimensional
ordinal CFA to each simulated dataset, building a parametric-bootstrap
reference distribution for the model fit indices (SRMR, CFI, RMSEA)
*and* for the per-item standardized factor loadings. It returns this
simulation object;
[`RMdimCFA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFA.md)
then fits the CFA to the observed data and tabulates the observed fit
indices and loadings against the simulated reference. Observed values
beyond the simulated cutoffs are implausible under a unidimensional
data-generating process.

``` r

cfa_cut <- RMdimCFACutoff(items, iterations = 1000,
                       seed = 2)
cfa_tbl <- RMdimCFA(items, cutoff = cfa_cut)
cfa_tbl$fit
```

| Index | Observed | Cutoff | Direction   | Flagged |
|:------|---------:|-------:|:------------|:--------|
| CFI   |   0.9623 | 0.9956 | \< 1st pct  | TRUE    |
| RMSEA |   0.1217 | 0.0368 | \> 99th pct | TRUE    |
| SRMR  |   0.0572 | 0.0272 | \> 99th pct | TRUE    |

Partial Credit Model posterior-predictive CFA fit-index check. Observed
CFA fit (one-factor, lavaan WLSMV, ordered = TRUE) vs simulated null
under PCM unidimensionality (1000 iterations at n = 600 simulees). n =
600 respondents. Cutoffs one-sided at the 99th percentile; flagged when
the observed value lies in the worst 1% of the null in the unfavourable
direction. {.table}

``` r

cfa_tbl$loadings
```

| Item | Observed | Expected low | Expected high | Flagged |
|:-----|---------:|-------------:|--------------:|:--------|
| q1   |    0.790 |        0.678 |         0.796 |         |
| q2   |    0.876 |        0.685 |         0.811 | above   |
| q3   |    0.693 |        0.695 |         0.820 | below   |
| q4   |    0.823 |        0.662 |         0.811 | above   |
| q5   |    0.737 |        0.688 |         0.815 |         |
| q6   |    0.797 |        0.700 |         0.821 |         |
| q7   |    0.753 |        0.692 |         0.816 |         |
| q8   |    0.670 |        0.692 |         0.820 | below   |
| q9   |    0.718 |        0.695 |         0.827 |         |

Standardized factor loadings (one-factor, lavaan WLSMV) vs the simulated
expected range under PCM unidimensionality (1000 iterations at n = 600
simulees). n = 600 respondents. Expected range is the two-sided central
99% interval of the simulated loadings; Flagged = below / above that
range. {.table}

`RMdimCFAPlot(cfa_cut, data = items)` returns a list of two figures:
`$loadings` (observed loadings against their simulated expected ranges)
and `$fit` (the simulated fit-index distributions with the observed
values overlaid).

The model fit is worse than expected under unidimensionality on CFI,
RMSEA and SRMR. Items 2 and 4 have higher standardized loadings than
expected (overfit), and items 3 and 8 lower loadings (underfit), where
infit flags items 2 and 4 as overfit and 3, 8 and 9 as underfit.

### Residual PCA

After fitting the Rasch model, the residuals should contain no further
systematic structure. The *largest eigenvalue* of the residual
correlation matrix can be considered the headline diagnostic; a value
clearly above the simulation-based cutoff suggests a secondary
dimension. However, an eigenvalue below the cutoff does not by itself
support unidimensionality.

``` r

pca_cut <- RMdimResidualPCACutoff(items, iterations = 1000,
                       seed = 1)
RMdimResidualPCA(items, cutoff = pca_cut)
```

| Component | Eigenvalue | Proportion of variance | Flagged |
|:----------|-----------:|-----------------------:|:--------|
| PC1       |      1.520 |                  0.200 | TRUE    |
| PC2       |      1.341 |                  0.176 | TRUE    |
| PC3       |      1.113 |                  0.146 | FALSE   |
| PC4       |      0.909 |                  0.119 | FALSE   |
| PC5       |      0.853 |                  0.112 | FALSE   |

Partial Credit Model (9 items), n = 600 respondents. Total observed
variance: 51.3% explained by measures, 48.7% unexplained. First-contrast
cutoff = 1.223 based on 1000 simulation iterations (99th percentile).
{.table}

Also of interest is the plot of item standardized loadings on the first
residual contrast and item locations. This figure can be helpful to
identify clusters in data, perhaps related to local dependency and/or
multidimensionality.

``` r

RMdimResidualPCA(items, output = "ggplot")
```

![\*\*Figure 4.\*\* \*Standardized loadings on the first residual
contrast\*](figures/rasch-pca-plot-1.png)

**Figure 4.** *Standardized loadings on the first residual contrast*

### Martin-Löf test

This is a likelihood-ratio test of unidimensionality against an a priori
specified multidimensional alternative. The *p*-value is obtained by
parametric-bootstrap (Monte Carlo) sampling under the unidimensional
null. A significant *p*-value constitutes strong evidence that items do
not all measure one common latent variable. However, while a
non-significant *p*-value indicates that data are consistent with one
common latent variable across the partition, it is not to be considered
proof of unidimensionality on its own.

In the use case demonstrated below, we have hypothesized that the five
psychosomatic symptoms are a separate subscale from the other items.
Looking at the PCA plot above, we can see tendencies of this clustering
based on the loadings on the first residual contrast factor, with items
3-5 most clearly deviating from 1, 2, 6, and 9. Using the PCA plot to
determine item partitioning for the M-L test is not recommended; see
[`?RMdimMartinLof`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLof.md)
for details and references.

``` r

mlof <- RMdimMartinLof(items, iterations = 1000,
                       partition = list(
                         c("q1","q2","q6","q9"),
                         c("q3","q4","q5","q7","q8")
                       ),
                       seed = 4
)

mlof$p_value
#> [1] 0.000999001
mlof$wle_correlation
#>   subscale_a subscale_b         r ci_lower  ci_upper      p_value   n
#> 1          1          2 0.7174163 0.676203 0.7541533 5.994126e-96 600
```

The *p*-value (0.001), the smallest attainable with 1000 iterations,
rejects unidimensionality across the partition, while the subscale WLE
correlation indicates the dimensions are strongly related. Note that the
Monte Carlo *p*-value’s resolution is limited by the number of
iterations: the attainable values are k/(B+1), so with B = 1000
iterations the smallest possible *p*-value is 1/1001 \approx 0.001
(returned as `mlof$p_value_floor`). A *p*-value *equal to* that floor
means that no simulated statistic reached the observed one, and the true
*p*-value may be much smaller. The M-L test results can be further
investigated using the diagnostic function
[`RMdimMartinLofResiduals()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLofResiduals.md).

## 2. Local independence

Local independence (LD) can be assessed with multiple methods. Yen’s Q_3
statistic ([Yen 1984](#ref-yen_scaling_1984)) is the correlation between
person-item standardized residuals for every item pair. There are two
ways to evaluate LD with Q_3, both generated with a run of
[`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md).
One is to determine a global simulation-based cutoff, where Q_3 values
in the residual correlation matrix above the cutoff flag LD
([Christensen et al. 2017](#ref-christensen2017)).

``` r

q3_cut <- RMlocdepQ3Cutoff(items, iterations = 1000,
                           seed = 4)
```

``` r

RMlocdepQ3Plot(simfit = q3_cut, data = items)$matrix
```

![\*\*Figure 5.\*\* \*\$Q_3\$ residual correlation matrix, with pairs
above the global cutoff marked\*](figures/rasch-plot_q3_matrix-1.png)

**Figure 5.** *Q_3 residual correlation matrix, with pairs above the
global cutoff marked*

For a more powerful Q_3 test, supply the same cutoffs object to
[`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md).
Each item pair is then judged against its own simulated null
distribution and flagged on a multiplicity-corrected bootstrap
*p*-value, which controls the family-wise error rate across all pairs
([Johansson 2026](#ref-johansson_simulationbased_2026)). This is the
default whenever the full cutoffs object is provided. The per-pair
expected range is reported alongside as a reference, and it can be
helpful to plot it against the observed value. We’ll limit the output to
the 6 item-pairs that deviate the most.

``` r

q3_plots <- RMlocdepQ3Plot(simfit = q3_cut, data = items, n_pairs = 6)
q3_plots$pairs
```

![\*\*Figure 6.\*\* \*Observed and expected \$Q_3\$
residuals\*](figures/rasch-plot_q3-1.png)

**Figure 6.** *Observed and expected Q_3 residuals*

The pair with the strongest LD is q1-q2 (Q_3 = 0.23, against an expected
range up to -0.04), which includes the overfit item 2. In all, the test
flags 7 pairs with higher residual correlations than expected: q1-q2,
q3-q5, q3-q4, q7-q8, q2-q9, q6-q9 and q2-q6. The plot shows only the six
pairs furthest from their expected values, so some flagged pairs are not
in it. For analysis of multidimensionality, it can also be interesting
to see which items have lower than expected residual correlations.

### Partial gamma LD

A second perspective on LD is the *partial gamma* coefficient ([Kreiner
and Christensen 2004](#ref-kreinerAnalysisLocalDependence2004); [Kreiner
2007](#ref-kreiner_validity_2007)) between observed item pairs,
conditional on the rest-score. Note that this function evaluates both
directions of LD, thus the output is two tables. We’ll restrict the
output to the 6 item-pairs with largest LD deviations.

``` r

RMlocdepGamma(items, n_pairs = 6)
```

| Item 1 | Item 2 | Partial gamma | Adj. p-value (BH) | p-value sign. | Gamma pair (max) |
|:-------|:-------|--------------:|------------------:|:--------------|-----------------:|
| q1     | q2     |         0.531 |             0.000 | \*\*\*        |            0.577 |
| q4     | q9     |        -0.381 |             0.000 | \*\*\*        |           -0.381 |
| q2     | q9     |         0.332 |             0.000 | \*\*\*        |            0.332 |
| q2     | q8     |        -0.323 |             0.000 | \*\*\*        |           -0.323 |
| q7     | q8     |         0.303 |             0.000 | \*\*\*        |            0.303 |
| q6     | q9     |         0.287 |             0.001 | \*\*\*        |            0.287 |

Partial gamma LD analysis. n = 600 respondents. Positive gamma indicates
positive local dependence between items. Showing top 6 of 36 pairs by
\|gamma\|. Direction 1: rest score = total - Item2. {.table}

| Item 1 | Item 2 | Partial gamma | Adj. p-value (BH) | p-value sign. | Gamma pair (max) |
|:-------|:-------|--------------:|------------------:|:--------------|-----------------:|
| q2     | q1     |         0.577 |             0.000 | \*\*\*        |            0.577 |
| q9     | q4     |        -0.453 |             0.000 | \*\*\*        |           -0.381 |
| q8     | q2     |        -0.415 |             0.000 | \*\*\*        |           -0.323 |
| q4     | q3     |         0.361 |             0.000 | \*\*\*        |            0.361 |
| q5     | q3     |         0.303 |             0.000 | \*\*\*        |            0.303 |
| q9     | q2     |         0.291 |             0.001 | \*\*\*        |            0.332 |

Partial gamma LD analysis. n = 600 respondents. Positive gamma indicates
positive local dependence between items. Showing top 6 of 36 pairs by
\|gamma\|. Direction 2: rest score = total - Item2 (item pairs shown in
the reverse order to direction 1). {.table}

The two tables condition on the rest score of one item of the pair at a
time. When the two directions differ clearly for a pair, this may
indicate response dependence in a particular direction: the response to
one item depends on the response to the other more than the other way
around.

You can also get simulation-based thresholds for partial gamma LD, using
[`RMlocdepGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaCutoff.md),
which can be used with
[`RMlocdepGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md)
and also to plot the results with
[`RMlocdepGammaPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaPlot.md).
Supplying the cutoff object switches the table from the asymptotic
*p*-values shown above to multiplicity-corrected bootstrap ones, and
adds a `gamma_pair` column: each pair is tested once, on the larger of
its two rest-score directions, so both tables carry the same result for
a pair.

Item pairs flagged by both Q_3 and partial gamma are the strongest
candidates for further inspection or possible item revision. Some argue
for combining a locally dependent pair into a single polytomous
super-item rather than eliminating one item in the pair. I suggest
looking closely at the item content before taking any action. Often, one
will see very similarly worded items, where one item in an LD pair is
clearly redundant. Another solution to LD can be the Graphical Loglinear
Rasch Model by Kreiner and Christensen ([Kreiner
2007](#ref-kreiner_validity_2007)), but that is beyond the scope of this
vignette.

## 3. Ordered response category thresholds

For a polytomous item to function as intended, the thresholds separating
adjacent response categories should be ordered: the threshold from “Not
at all” to “Several days” should sit below the one from “Several days”
to “More than half the days”, and so on.

A classical method to assess item response functions is to plot
probability of response curves for each item and response category.

``` r

RMitemCatProb(items, category_labels = item_resp)
```

![\*\*Figure 7.\*\* \*Item Probability Function
curves\*](figures/rasch-ipf_plot-1.png)

**Figure 7.** *Item Probability Function curves*

In the plot above, each category curve should be the most likely
response at some part of the latent continuum (x axis). Item category
thresholds are the points where two adjacent category lines cross each
other (where they are both equally probable). In the plot above, we can
see that the second highest category does not work well compared to
other categories. It is disordered for item 9 and, as is perhaps clearer
in the plot below, is the most likely response over only a narrow range
of the latent continuum in most items.

A targeting plot shows the item thresholds together with the person
locations, so it also shows where on the scale a category is used. The
top panel is a histogram of person locations and the middle one a
histogram of item threshold locations. The bottom panel draws each item
as a bar partitioned into its response categories, with the threshold
estimates and their confidence intervals below it. Each band spans the
locations at which its category is the most likely response.

``` r

RMtargeting(items)
```

![\*\*Figure 8.\*\* \*Person-item
targeting\*](figures/rasch-targeting-1.png)

**Figure 8.** *Person-item targeting*

In the bottom panel, the band for category 2 (“More than half the days”)
is narrow in most items. A category that is never the most likely
response at any location collapses to a red tick labelled with its
category number, and red arrows below the bar give the size of each
threshold disorder in logits, so ordered thresholds leave no red marks
at all. Item 9 has such a tick. For a dot-and-whisker display of the
item thresholds, pass `panel = "thresholds"`.
[`RMitemHierarchy()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemHierarchy.md)
gives a similar display, with items ordered by their overall location.

### Category fit given the total score

Threshold order describes the estimates, not the responses. Ordered
thresholds do not show that respondents use the categories as scored,
and what disordered thresholds mean is debated ([Andrich
2013](#ref-andrichExpandedDerivationThreshold2013); [Adams et al.
2012](#ref-adamsRaschRatingModel2012)).
[`RMitemCatFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatFit.md)
tests the responses. Under the partial credit model, the probability of
each response category given the total score depends on the item
parameters alone. For each item and step X \ge k (a response in category
k or higher), the test compares the observed share with this prediction,
using datasets simulated from the model given each respondent’s total
score, and corrects the item *p*-values across items. It detects
categories that respondents do not distinguish, categories used in the
wrong order, and steps that separate respondents more or less than the
scoring assumes, also when the thresholds are ordered. The method builds
on the calibration plot recommended for ordinal outcomes by Säilynoja et
al. ([2025](#ref-sailynoja2025)), with the miscalibration statistic of
Dimitriadis et al. ([2021](#ref-dimitriadis2021)) as the test. Its error
rates and power come from a [simulation
study](https://pgmj.github.io/rasch_book/chapters/category-fit.html).

With `output = "list"`, the simulations can be passed to
[`RMitemCatFitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatFitPlot.md)
as `fit`, and the plot shows each item’s adjusted *p*.

``` r

catfit <- RMitemCatFit(items, iterations = 1000, seed = 9,
                       output = "list")
RMitemCatFitPlot(items, type = "calibration", fit = catfit)
```

![\*\*Figure 9.\*\* \*Calibration of the cumulative events given the
total score\*](figures/rasch-catfit-calibration-1.png)

**Figure 9.** *Calibration of the cumulative events given the total
score*

Each panel plots the observed probability of an event, adjusted to be
non-decreasing, against the probability the model predicts given the
total score. A fitting item follows the dotted diagonal within the grey
band. Items 3 and 9 have adjusted *p*-values of 0.002 and 0.001. For
item 3, on sleep, the first step rises less steeply than the diagonal,
so reporting any sleep trouble is less related to the total score than
the scoring assumes. Item 9, the item with disordered thresholds,
departs at all three steps.

A flag is not specific to the categories. An item that discriminates
less than the others can be flagged even when its categories work as
scored, and a category problem often makes the item underfit as well.
Read a flag together with item fit. On an item that fits, a flag points
to the categories. On an underfitting item it can come from either. In
simulations, an item that discriminated too little usually departed in
two or more steps, mostly the middle ones, and a category problem
usually in one. Both items here underfit by conditional infit. Item 9
departs in all three steps, which points to the item as a whole. Item 3
departs in its first step only, which points to the lowest category.

The two functions give more views of the same test:

- [`RMitemCatFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatFit.md)
  with the default output is a table with each item’s adjusted *p*, and
  an uncorrected *p* for each step that shows where the item departs.
- `RMitemCatFitPlot(type = "adjacent")` shows, for each pair of adjacent
  categories, the share of respondents in the upper one at each total
  score, with the model’s expectation and a pointwise band. It shows the
  data with the least processing.
- `type = "residuals"` shows observed minus expected category counts,
  standardized, within groups of total scores. With `fit`, each residual
  gets the range it took in the datasets
  [`RMitemCatFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatFit.md)
  simulated. Fixed lines at ±1.96 would mislead, since the residuals
  vary less than a standard normal. When the model held, 5.2% of
  residuals fell outside their 95% range.
- `type = "restscore"` shows the rest-score mean and SD within each
  category, observed minus expected. An SD above its expectation in
  every category shows an item that discriminates less than the model
  expects, and a raised SD in one category points to that category. The
  ranges come from datasets simulated from the model, with the item
  parameters re-estimated in each. When the model held, each statistic
  fell outside its 95% range in 5.0% of datasets on average (2% to 9%
  per statistic, 100 datasets each).

The ranges in these plots are pointwise and give no *p*-values, so with
many cells some fall outside even when the model holds. They show where
an item departs, and
[`RMitemCatFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatFit.md)
is the test. The checks of the ranges are in the [simulation
study](https://pgmj.github.io/rasch_book/chapters/category-fit.html).

## 4. Invariance / no DIF

An item shows differential item functioning (DIF) when respondents in
different groups with the same level of the latent variable have
different probabilities of responding in its categories. This section
shows three of the DIF functions, with gender and age. The [DIF
vignette](https://pgmj.github.io/easyRasch2/dev/articles/dif.md)
([`vignette("dif", package = "easyRasch2")`](https://pgmj.github.io/easyRasch2/dev/articles/dif.md))
covers them in more detail, including differences in the spacing of
thresholds, the impact of DIF with
[`RMdifImpact()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifImpact.md),
uniform and non-uniform DIF in the item curves, and category curves by
group. Gender is missing for 31 respondents, and the functions drop
these rows with a message.

### Anchored tests

To compare items between two groups, their scales must first be linked.
[`RMdifAnchor()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifAnchor.md)
links them through anchor items chosen from the data, tests each item
location with a Wald test, and corrects the *p*-values for multiple
testing. The method and its defaults come from a [simulation
study](https://pgmj.github.io/rasch_book/chapters/dif-anchor-tests.html)
of anchors and corrections.

``` r

RMdifAnchor(items, dif_var = phq9$gender, output = "ggplot")
```

![\*\*Figure 10.\*\* \*Anchored item location differences by
gender\*](figures/rasch-dif-anchor-1.png)

**Figure 10.** *Anchored item location differences by gender*

Item q9 is flagged. It is easier to endorse for men than for women with
the same level of depression. Whether the DIF matters for how the scale
is used is a separate question, which
[`RMdifImpact()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifImpact.md)
answers (see the [DIF
vignette](https://pgmj.github.io/easyRasch2/dev/articles/dif.md)).

### Conditional item characteristic curves

This plot shows each group’s observed item mean within class intervals
of the total score, together with the expected curve, and annotates each
item with its partial gamma coefficient ([Kreiner
2007](#ref-kreiner_validity_2007); [Christensen et al.
2021](#ref-christensen_psychometric_2021)), the association between the
item and the group given the total score. A positive value means higher
item scores for men. The curves are also a visual check of the type of
DIF: group curves that run roughly parallel suggest uniform DIF, while
curves that converge or cross across the score range suggest non-uniform
DIF.

``` r

RMitemICCPlot(items, dif_var = phq9$gender, error_band = TRUE)
```

![\*\*Figure 11.\*\* \*Partial Gamma DIF Conditional Item Characteristic
Curves\*](figures/rasch-dif-cicc-1.png)

**Figure 11.** *Partial Gamma DIF Conditional Item Characteristic
Curves*

Partial gamma is largest for q2, where men have higher item scores than
women with the same total score. The total score includes the items with
DIF and has no anchor, so DIF in one item shifts the partial gamma of
the others, and an item can appear to have DIF only because another item
has it. Use the plot to screen for DIF and the anchored test to decide
which items have it. The [DIF
vignette](https://pgmj.github.io/easyRasch2/dev/articles/dif.md) shows
how to read them together.

### Rasch tree with a continuous covariate

A Rasch tree ([Strobl et al. 2015](#ref-strobl_rasch_2015)) searches for
DIF instead of testing groups chosen in advance. Each covariate is
tested for parameter instability, and the sample is split where the
instability is largest. A continuous covariate such as age needs no age
groups, since the tree estimates the cutpoint.

``` r

RMdifTree(items, covariates = phq9[, "age", drop = FALSE])
```

| Note                                              |
|:--------------------------------------------------|
| No splits – model is invariant across covariates. |

Partial Credit Tree (9 items). n = 600 respondents. Effect size: partial
gamma (B/C thresholds = 0.21 / 0.31). alpha = 0.05. Iterative
purification applied (Bjorner et al. 1998). p-values adjusted by
Benjamini-Hochberg (false discovery rate). {.table}

The tree finds no instability by age, so it does not split.
[`RMdifTree()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifTree.md)
takes several covariates at once and reports an effect size for each
item at each split ([Henninger et al.
2025](#ref-henninger_partial_2025)). The [DIF
vignette](https://pgmj.github.io/easyRasch2/dev/articles/dif.md) shows a
tree with gender, age and education.

## Next step

Since we found issues with item misfit, local dependence, and gender
DIF, these need to be addressed before the scale is used for
measurement. Item 2 recurs across all three criteria: it is overfit, has
the strongest local dependence (with item 1), and has the largest
partial gamma for gender, although the anchored test of item locations
flags item 9 and not item 2. That makes it the first candidate for
closer inspection. The recommended approach is iterative: remove a
single item (for instance, an underfit item, or one item from an LD pair
after reviewing item content), then re-run the full set of analyses,
since fit indications for the remaining items change with every removal.
Some of the flags above may be consequences of others: overfitting items
can push fitting items into the underfit range, and underfitting items,
especially from a second dimension, can make fitting items look overfit.
When the sample is large enough, it is good practice to set aside a
random holdout subsample before the analysis, so that the final item set
can be confirmed in data that played no part in the item-reduction
decisions.

The following sections are primarily of interest once an acceptable item
set has been established; here we continue with all nine items for
demonstration purposes.

## Targeting

The targeting plot in section 3 is a Wright-map style display of how
well the item thresholds match the distribution of person locations on
the latent scale. Its top two panels compare the histogram of person
locations with that of the item threshold locations, and the bottom
panel shows where along the scale each item’s categories are the most
likely response.

## Reliability

Reliability is reported two ways here: as summary coefficients for the
scale as a whole, and as a curve showing how precision varies along the
latent continuum.

### Summary coefficients

[`RMreliability()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliability.md)
reports four metrics, in the order they appear in the output. Cronbach’s
alpha, the person separation index (PSI), marginal reliability, and
Relative Measurement Uncertainty (RMU), the last derived from posterior
person-location uncertainty using plausible values. Marginal reliability
is the latent-density-weighted mean of the conditional reliability curve
shown below. Alpha, PSI and marginal can use a bootstrap for confidence
intervals. All four range from 0 to 1, with higher values indicating
better separation and precision.

``` r

RMreliability(items, seed = 6)
```

| Metric | Estimate | Lower (95% HDCI) | Upper (95% HDCI) | Notes |
|:---|---:|---:|---:|:---|
| Cronbach’s alpha | 0.886 | NA | NA | no bootstrap |
| PSI | 0.838 | NA | NA | no bootstrap |
| Marginal (curve mean) | 0.876 | NA | NA | no bootstrap |
| RMU (WLE) | 0.881 | 0.867 | 0.896 | 1000 PVs, 50 RMU iterations |

Reliability for 9 items, n = 600 respondents. PSI is the WLE-based
separation reliability and excludes min/max scoring respondents.
Marginal is the latent-density-weighted mean of the conditional
reliability curve, sigma^2 / (sigma^2 + SEM(theta)^2). {.table}

### Conditional reliability

A single coefficient implies that every respondent is measured with the
same precision, which is rarely the case. Test information is highest
where the item thresholds are concentrated and falls away towards the
extremes, so the same scale can separate respondents well in the middle
of its range and poorly at either end.
[`RMreliabilityCurve()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliabilityCurve.md)
shows that directly.

``` r

RMreliabilityCurve(items, statistic = "reliability", benchmark = 0.8)
```

![\*\*Figure 12.\*\* \*Conditional reliability across the latent
continuum\*](figures/rasch-relcurve-1.png)

**Figure 12.** *Conditional reliability across the latent continuum*

The `benchmark` argument shades the region where the scale reaches a
stated level and reports the share of respondents inside it, which is
usually the practical question behind the figure. The dashed line is the
marginal reliability from the table above, and the distribution behind
the curve is the same set of person locations as the targeting plot. The
default `statistic = "sem"` plots the conditional standard error in
logits instead, which is the quantity to use when reporting the
precision of an individual score. Test information is also available,
using `statistic = "information"`.

## Item and person parameters

Item (threshold) locations can be easily summarized in wide or long
format, with or without SEs.

``` r

RMitemParameters(items, format = "wide")
```

| item |     t1 |     t2 |     t3 | location | se_t1 | se_t2 | se_t3 |
|:-----|-------:|-------:|-------:|---------:|------:|------:|------:|
| q1   | -1.966 |  0.634 |  0.950 |   -0.127 | 0.165 | 0.115 | 0.124 |
| q2   | -1.793 |  0.300 |  0.503 |   -0.330 | 0.168 | 0.122 | 0.118 |
| q3   | -1.447 |  0.039 |  0.212 |   -0.399 | 0.166 | 0.130 | 0.116 |
| q4   | -2.578 | -0.506 | -0.085 |   -1.056 | 0.250 | 0.136 | 0.109 |
| q5   | -1.074 | -0.048 |  0.671 |   -0.150 | 0.153 | 0.125 | 0.115 |
| q6   | -1.259 | -0.051 |  0.318 |   -0.330 | 0.161 | 0.130 | 0.114 |
| q7   | -1.262 |  0.041 |  0.531 |   -0.230 | 0.157 | 0.125 | 0.115 |
| q8   |  0.912 |  1.572 |  1.723 |    1.402 | 0.110 | 0.151 | 0.180 |
| q9   |  0.749 |  1.605 |  1.307 |    1.221 | 0.110 | 0.153 | 0.172 |

Item thresholds via CML (Andrich thresholds, logit scale). SE shown. n =
600 respondents. {.table}

Person parameters are also sometimes referred to as thetas, latent
scores, or person locations. By default, Warm’s weighted likelihood
estimation (WLE) is used for minimal bias. The function exports one
value and SE for each individual, below reduced to only print the first
10 rows of the dataframe. Note that all table outputs in `easyRasch2`
can be output as dataframes instead, if so desired. The option
`output = "file"` makes it easy to export estimated latent scores for
each respondent to a CSV file.

``` r

ppar <- RMpersonParameters(items, output = "dataframe")
head(ppar, 10)
#>         theta       sem sum_score n_answered extreme
#> 1   2.2760818 0.6184838        25          9   FALSE
#> 2  -0.9997531 0.4658741         7          9   FALSE
#> 3   1.1406643 0.4262412        20          9   FALSE
#> 4   0.3379335 0.3959994        15          9   FALSE
#> 5   3.6996335 1.3248428        27          9    TRUE
#> 6   1.1406643 0.4262412        20          9   FALSE
#> 7  -0.6129841 0.4288279         9          9   FALSE
#> 8   0.9701100 0.4155331        19          9   FALSE
#> 9   0.6465516 0.4019393        17          9   FALSE
#> 10 -3.2339486 0.9216600         1          9   FALSE
```

## Ordinal-to-interval transformation

For converting ordinal sum-scores to interval-scaled person-location
estimates with associated standard errors, use
[`RMscoreSE()`](https://pgmj.github.io/easyRasch2/dev/reference/RMscoreSE.md).

``` r

RMscoreSE(items, output = "ggplot")
```

![\*\*Figure 13.\*\* \*Sum-score to WLE conversion with 95%
CIs\*](figures/rasch-scoreSE-1.png)

**Figure 13.** *Sum-score to WLE conversion with 95% CIs*

``` r

RMscoreSE(items)
```

| Ordinal sum score | Logit score | Logit std.error |
|------------------:|------------:|----------------:|
|                 0 |      -4.469 |           1.536 |
|                 1 |      -3.234 |           0.922 |
|                 2 |      -2.594 |           0.737 |
|                 3 |      -2.138 |           0.638 |
|                 4 |      -1.779 |           0.574 |
|                 5 |      -1.480 |           0.528 |
|                 6 |      -1.224 |           0.493 |
|                 7 |      -1.000 |           0.466 |
|                 8 |      -0.798 |           0.445 |
|                 9 |      -0.613 |           0.429 |
|                10 |      -0.440 |           0.417 |
|                11 |      -0.277 |           0.408 |
|                12 |      -0.119 |           0.401 |
|                13 |       0.034 |           0.397 |
|                14 |       0.186 |           0.396 |
|                15 |       0.338 |           0.396 |
|                16 |       0.491 |           0.398 |
|                17 |       0.647 |           0.402 |
|                18 |       0.806 |           0.408 |
|                19 |       0.970 |           0.416 |
|                20 |       1.141 |           0.426 |
|                21 |       1.320 |           0.441 |
|                22 |       1.512 |           0.462 |
|                23 |       1.723 |           0.492 |
|                24 |       1.968 |           0.539 |
|                25 |       2.276 |           0.618 |
|                26 |       2.724 |           0.778 |
|                27 |       3.700 |           1.325 |

Person locations via Warm’s WLE (CML item parameters). n = 600
respondents. {.table}

[`RMscoreSE()`](https://pgmj.github.io/easyRasch2/dev/reference/RMscoreSE.md)
also has an option for EAP scores (expected a posteriori).

## Person fit

Conditional person infit/outfit MSQ and the \ell_z statistic are
implemented, with Monte-Carlo resampling for *p*-values.

``` r

pfit <- RMpersonFit(items, iterations = 1000, output = "ggplot", seed = 7)
pfit$lz
```

![\*\*Figure 14.\*\* \*Person fit with the lz
statistic\*](figures/rasch-personfit-1.png)

**Figure 14.** *Person fit with the lz statistic*

## Where to next

- Each `RM*()` function is documented with its own `?function` reference
  page including a worked example.
- The [DIF
  vignette](https://pgmj.github.io/easyRasch2/dev/articles/dif.md)
  ([`vignette("dif", package = "easyRasch2")`](https://pgmj.github.io/easyRasch2/dev/articles/dif.md))
  goes through all DIF functions.
- The simulation-based cutoffs used above (`RM*Cutoff()`) can be
  parallelised on multiple CPU cores via the `mirai` package; see the
  relevant help pages.
  - For a progress bar on time-consuming simulations, add
    `verbose = TRUE` to the function call. This should not be used when
    rendering Quarto/Rmd files.

## References

Adams, Raymond J., Margaret L. Wu, and Mark Wilson. 2012. “The Rasch
Rating Model and the Disordered Threshold Controversy.” *Educational and
Psychological Measurement* 72 (4): 547–73.
<https://doi.org/10.1177/0013164411432166>.

Andrich, David. 2013. “An Expanded Derivation of the Threshold Structure
of the Polytomous Rasch Model That Dispels Any ‘Threshold Disorder
Controversy’.” *Educational and Psychological Measurement* 73 (1):
78–124. <https://doi.org/10.1177/0013164412450877>.

Chou, Yeh-Tai, and Wen-Chung Wang. 2010. “Checking Dimensionality in
Item Response Models With Principal Component Analysis on Standardized
Residuals.” *Educational and Psychological Measurement* 70 (5): 717–31.
<https://doi.org/10.1177/0013164410379322>.

Christensen, Karl Bang, Jonathan D. Comins, Michael R. Krogsgaard, et
al. 2021. “Psychometric Validation of PROM Instruments.” *Scandinavian
Journal of Medicine & Science in Sports* 31 (6): 1225–38.
<https://doi.org/10.1111/sms.13908>.

Christensen, Karl Bang, and Svend Kreiner. 2007. “A Monte Carlo Approach
to Unidimensionality Testing in Polytomous Rasch Models.” *Applied
Psychological Measurement* 31 (1): 20–30.
<https://doi.org/10.1177/0146621605286204>.

Christensen, Karl Bang, Guido Makransky, and Mike Horton. 2017.
“Critical Values for Yen’s Q3: Identification of Local Dependence in the
Rasch Model Using Residual Correlations.” *Applied Psychological
Measurement* 41 (3): 178–94. <https://doi.org/10.1177/0146621616677520>.

Dimitriadis, Timo, Tilmann Gneiting, and Alexander I. Jordan. 2021.
“Stable Reliability Diagrams for Probabilistic Classifiers.”
*Proceedings of the National Academy of Sciences* 118 (8): e2016191118.
<https://doi.org/10.1073/pnas.2016191118>.

Henninger, Mirka, Jan Radek, Marie-Ann Sengewald, and Carolin Strobl.
2025. “Partial Credit Trees Meet the Partial Gamma Coefficient for
Quantifying DIF and DSF in Polytomous Items.” *Behaviormetrika* 52:
221–57. <https://doi.org/10.1007/s41237-024-00252-3>.

Johansson, Magnus. 2025. “Detecting Item Misfit in Rasch Models.”
*Educational Methods & Psychometrics* 3 (18).
<https://doi.org/10.61186/emp.2025.5>.

Johansson, Magnus. 2026. “Simulation-Based Cutoffs for Conditional Item
Fit in Rasch Models: Iterations, Multiplicity Correction, and Decision
Stability.” *PsyArXiv*, ahead of print.
<https://doi.org/10.31234/osf.io/7pqz4_v2>.

Kreiner, Svend. 2007. “Validity and Objectivity: Reflections on the Role
and Nature of Rasch Models.” *Nordic Psychology* 59 (3): 268–98.
<https://doi.org/10.1027/1901-2276.59.3.268>.

Kreiner, Svend. 2011. “A Note on Item–Restscore Association in Rasch
Models.” *Applied Psychological Measurement* 35 (7): 557–61.
<https://doi.org/10.1177/0146621611410227>.

Kreiner, Svend, and Karl Bang Christensen. 2004. “Analysis of Local
Dependence and Multidimensionality in Graphical Loglinear Rasch Models.”
*Communications in Statistics - Theory and Methods* 33 (6): 1239–76.
<https://doi.org/10.1081/STA-120030148>.

Kroenke, Kurt, Robert L. Spitzer, and Janet B. W. Williams. 2001. “The
PHQ-9: Validity of a Brief Depression Severity Measure.” *Journal of
General Internal Medicine* 16 (9): 606–13.
<https://doi.org/10.1046/j.1525-1497.2001.016009606.x>.

Müller, Marianne. 2020. “Item Fit Statistics for Rasch Analysis: Can We
Trust Them?” *Journal of Statistical Distributions and Applications* 7
(1): 5. <https://doi.org/10.1186/s40488-020-00108-7>.

Säilynoja, Teemu, Andrew R. Johnson, Osvaldo A. Martin, and Aki Vehtari.
2025. *Recommendations for Visual Predictive Checks in Bayesian
Workflow*. arXiv preprint. <https://doi.org/10.48550/arXiv.2503.01509>.

Strobl, Carolin, Julia Kopf, and Achim Zeileis. 2015. “Rasch Trees: A
New Method for Detecting Differential Item Functioning in the Rasch
Model.” *Psychometrika* 80 (2): 289–316.
<https://doi.org/10.1007/s11336-013-9388-3>.

Yen, Wendy M. 1984. “Effects of Local Item Dependence on the Fit and
Equating Performance of the Three-Parameter Logistic Model.” *Applied
Psychological Measurement* 8 (2): 125–45.
<https://doi.org/10.1177/014662168400800201>.
