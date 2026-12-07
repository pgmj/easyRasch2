# Single-subject change between two occasions

Tests, for each respondent, whether their person location moved between
two occasions by more than measurement error allows. The statistic is a
Rasch version of the reliable change index (Jacobson & Truax, 1991),
\\RCI = (\hat\theta_2 - \hat\theta_1)/SE\_{diff}\\, referred by default
to its exact null distribution rather than a normal one.

## Usage

``` r
RMpersonChange(
  data_t1,
  data_t2,
  id = NULL,
  anchor = "stack",
  item_params = NULL,
  method = "WLE",
  estimator = "CML",
  null = "measurement",
  retest_sd = NULL,
  critical = "exact",
  alpha = 0.05,
  direction = "two.sided",
  crit_scope = "respondent",
  sim_iter = 1000,
  parallel = TRUE,
  n_cores = NULL,
  seed = NULL,
  theta_range = c(-10, 10),
  verbose = FALSE,
  output = "dataframe",
  conditional_crit = NULL
)
```

## Arguments

- data_t1, data_t2:

  Data.frames or matrices of item responses at the two occasions. Same
  items, in the same order, one row per respondent, with row `i` of each
  being the same person. Items must be scored from 0.

- id:

  Optional vector of respondent identifiers, length `nrow(data_t1)`.
  Defaults to row numbers.

- anchor:

  Character. Where the item calibration comes from: `"stack"` (default,
  both occasions calibrated together), `"t1"`, or `"t2"`. Ignored when
  `item_params` is supplied.

- item_params:

  Optional pre-specified item parameters, either a named list of
  Andrich-threshold vectors or the long-format data.frame from
  [`RMitemParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemParameters.md),
  as in
  [`RMpersonParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonParameters.md).
  **Required for a single respondent**, since item parameters cannot be
  estimated from one person. Supplied thresholds are used as given and
  are not re-centred.

- method:

  Character. Person-location estimator, `"WLE"` (default) or `"EAP"`.
  Weighted likelihood estimates are finite for extreme scores and less
  biased than maximum likelihood estimates elsewhere (Warm, 1989;
  Kreiner, 2025).

- estimator:

  Character. How item parameters are estimated when `item_params` is
  `NULL`: `"CML"` (default) or `"MML"`.

- null:

  Character. Which null hypothesis is tested. `"measurement"` (default)
  treats the response process as the only source of variation.
  `"retest"` additionally treats occasion-to-occasion fluctuation as
  noise and requires `retest_sd`. See Details, and note that the two
  answer different questions.

- retest_sd:

  Numeric, or `NULL` (default). The **per-occasion** SD, in logits, of a
  respondent's occasion-specific deviation. Required when
  `null = "retest"` and not accepted otherwise. Estimate it with
  [`RMretestSD()`](https://pgmj.github.io/easyRasch2/dev/reference/RMretestSD.md).

- critical:

  How the critical values are obtained. `"exact"` (default) enumerates
  the null distribution, `"simulate"` estimates it by Monte Carlo,
  `"conditional"` uses the exact test conditional on the respondent's
  total score over both occasions, with mid-P p-values, and a positive
  number is used as a symmetric cutoff on the RCI referred to a normal
  null (for example `1.96`). `"conditional"` requires
  `null = "measurement"`. See "The test conditional on the total" in
  Details.

- alpha:

  Numeric in (0, 1). Error rate for a single respondent. Default `0.05`.
  Must be below 0.5 with `critical = "conditional"`.

- direction:

  Character. `"two.sided"` (default), or `"increase"` / `"decrease"` for
  a one-sided test. These name the direction of \\\theta\\. Whether an
  increase is an improvement depends on how the scale is oriented.

- crit_scope:

  Character. `"respondent"` (default) computes the critical values
  separately for each respondent at their own location (enumerated or
  simulated, per `critical`). `"pooled"` gives one pair pooled across
  the sample. Ignored when `critical` is numeric (recorded as `NA`) or
  `"conditional"`. The per-respondent values control the error rate at
  each location, the pooled ones only on average over the sample. See
  "Pooled or per-respondent critical values" in Details.

- sim_iter:

  Integer. Simulation iterations when `critical = "simulate"`. Default
  `1000`.

- parallel:

  Logical. Run the simulation in parallel via mirai when it is
  installed. Default `TRUE`. Only used when `critical = "simulate"`.

- n_cores:

  Integer or `NULL`. Number of parallel workers. When `NULL`,
  `getOption("mc.cores")` is used. If that is unset too, the simulation
  runs sequentially. Only used when `critical = "simulate"`.

- seed:

  Integer or `NULL`. Random seed. See
  [easyRasch2-reproducibility](https://pgmj.github.io/easyRasch2/dev/reference/easyRasch2-reproducibility.md).
  Only used when `critical = "simulate"`.

- theta_range:

  Numeric length 2. Search range for the WLE root and bounds for the EAP
  grid. Default `c(-10, 10)`.

- verbose:

  Logical. Print a progress bar for the simulation. Default `FALSE`.
  Only used when `critical = "simulate"`.

- output:

  Character. `"dataframe"` (default), `"kable"`, `"ggplot"`, or `"list"`
  for the per-respondent table, the analysis settings and the kable.

- conditional_crit:

  Deprecated. The former name of `crit_scope`: `TRUE` is `"respondent"`
  and `FALSE` is `"pooled"`.

## Value

- If `output = "dataframe"`: one row per respondent, with columns `id`,
  `sum_t1`, `sum_t2`, `theta_t1`, `se_t1`, `theta_t2`, `se_t2`,
  `extreme_t1`, `extreme_t2`, `change`, `se_diff`, `rci`, `p_value`,
  `crit_lower`, `crit_upper`, `change_class`, and `retest_sd_tip`.
  Attributes `null`, `retest_sd`, `anchor`, `alpha`, `direction`,
  `critical`, `sim_iter` (`NA` unless simulated), `method` and
  `crit_scope` record the analysis. They are kept for compatibility.
  `output = "list"` gives them as a table. With
  `critical = "conditional"`, `crit_lower` and `crit_upper` are the most
  extreme RCI values not flagged at that respondent's total, and are
  `-Inf` and `Inf` when no change can be flagged at it.

- If `output = "kable"`: the same content as a `knitr_kable`.

- If `output = "ggplot"`: occasion 1 against occasion 2, with the
  no-change band and points coloured by `change_class`.

- If `output = "list"`: a list with `persons` (the data.frame above),
  `settings`, a one-row data.frame with `null`, `retest_sd` (0 with
  `null = "measurement"`), `anchor`, `method`, `estimator`, `alpha`,
  `direction`, `critical` (the method used), `crit_scope` (`NA` when
  `critical` is numeric), `sim_iter` (`NA` unless simulated) and
  `n_persons`, and `kable`, the table from `output = "kable"`.

## Details

**Which null is tested.** Following Zumbo (2026), the estimand is fixed
by what counts as systematic and what counts as residual, and that
choice has to be made before an estimator is picked. Two are available
here:

- `null = "measurement"`, the default. The respondent's \\\theta\\ is
  fixed and identical at both occasions and only the response process is
  random, so \\SE\_{diff}^2 = SE_1^2 + SE_2^2\\. This asks whether the
  two estimates differ by more than responding alone would produce.

- `null = "retest"`. Occasion-to-occasion fluctuation that is not change
  in the construct (state, mood, recall, practice) also counts as noise,
  so \\SE\_{diff}^2 = SE_1^2 + SE_2^2 + 2\sigma^2\_{retest}\\. The
  factor of 2 is there because `retest_sd` is a per-occasion SD and both
  occasions carry one.

The default is the narrower of the two, so it flags more change than a
retest-based null would. It is the only one computable from two response
vectors alone, which is why it is the default, but a significant result
under it is a necessary condition for change rather than evidence of it.
`retest_sd_tip` reports, for each flagged respondent, how large
\\\sigma\_{retest}\\ would have to be to overturn their result.

Caronni et al. (2026) compute \\1.96\sqrt{SE_A^2 + SE_B^2}\\ from the
Rasch score-to-measure map and call it a minimal detectable change. That
is the `null = "measurement"` quantity, whereas the classical MDC is
built from a test-retest ICC and is the `null = "retest"` quantity. The
two are not interchangeable, which is why the null in force is named in
every caption here.

Regression to the mean is present under both nulls and is addressed by
neither. A regression-based reliable change index (Maassen, 2004) is out
of scope for a single-subject function, since it needs population
parameters the individual case does not supply.

**Why 1.96 is the wrong cutoff.** The main reason is that the standard
errors overstate how much the estimates vary. Away from the centre of
the scale, information is low and \\SE(\hat\theta)\\ is large, while the
estimates are bounded by those of the extreme scores, so under the null
the RCI has a standard deviation below 1 (about 0.90 on six items with
four response categories). A second, smaller effect matters on short
scales: \\SE(\hat\theta)\\ is a function of the same scores as the
numerator, so a move toward an extreme score brings a large change and a
large standard error together and the ratio is damped. Both push the
critical value below 1.96, and the shortfall grows as the scale
shortens. Discreteness, the third feature, can push the other way near
the centre of a short scale.

Enumerated values, for items located evenly between -1.2 and 1.2 logits
and respondents from \\N(0, 1.4^2)\\, with four response categories:
1.64 at four items, 1.73 at six, 1.81 at ten, 1.87 at twenty and 1.92 at
forty. Response categories matter much less than item count, and almost
all of their effect is the step from dichotomous to polytomous: at six
items the value moves from 1.60 with two categories to 1.72 with three
and 1.78 with seven, while reliability over the same range climbs from
about .65 to about .91.

On average over a sample, 1.96 therefore flags fewer unchanged
respondents than `alpha` (3.1 percent on six items). The shortfall is
not spread evenly. On six items, 1.96 flags 5.3 percent of unchanged
respondents at the centre of the items, 3.4 percent one logit from it
and 0.4 percent two logits from it. What it costs is missed change.
Against a true change of one logit, the exact pooled critical value
flags 21.8 percent of respondents and 1.96 flags 17.6 percent, averaged
over the sample. For respondents one logit from the centre the figures
are 20.9 and 10.4 percent. The exact null and its critical values are
reported at
<https://pgmj.github.io/rasch_book/chapters/rci-exact-null.html>.

**How the null is obtained.** `critical = "exact"` enumerates it.
Because the score is sufficient, \\\hat\theta(r)\\ and \\SE(r)\\ are
deterministic lookups and \\P(r \mid \theta)\\ follows from the
Lord-Wingersky recursion, so the null is a discrete distribution over
score pairs with no Monte Carlo error. Respondents are grouped by their
pair of answered-item sets, so incomplete data is enumerated within each
pattern. Under `null = "retest"` the occasion deviations are integrated
out by quadrature. `critical = "simulate"` estimates the same
distribution by drawing response vectors instead, which is slower and
noisier but makes no use of sufficiency. On one simulated sample of 200
respondents and six items, the two gave the same critical values and the
same classification for every respondent, with p-values differing by at
most 0.0013. On one core the enumeration took 0.16 seconds and 4,000
simulation iterations took 56 seconds.

Quantiles are taken from the **signed** RCI, so `crit_lower` and
`crit_upper` are reported separately. Under the null the two occasions
are exchangeable, which makes the RCI symmetric about zero however
skewed \\\hat\theta\\ itself is, and the two bounds then agree in
magnitude. They part company when exchangeability fails, most commonly
when the occasions differ in which items were answered.

**Pooled or per-respondent critical values.** Both start from each
respondent's location under the null, estimated as the
precision-weighted mean of their two estimates. By default
(`crit_scope = "respondent"`) each respondent's critical values come
from the null at that location. With `crit_scope = "pooled"` the nulls
of all respondents are pooled and one pair of quantiles is taken from
the mixture. A pooled test controls the Type I error rate on average
over the sample, not for each respondent. On six items with four
response categories and a sample from \\N(0, 1.4^2)\\, the pooled
critical value flags 5.4 percent of unchanged respondents at the centre
of the items, 2.4 percent two logits from it and 0.2 percent three
logits from it. On twelve items it flags 6.7 percent at the centre.

On four to twenty items with four categories, the Type I error rate of
the per-respondent test is at most 5.2 percent at any location (4.4
percent at the centre of six items). It has less power than the pooled
test, partly because the pooled test exceeds `alpha` near the centre,
and more than 1.96. Against a true change of one logit on six items it
flags 18.7 percent of respondents averaged over the sample, against 21.8
percent for the pooled value and 17.6 percent for 1.96. Use the
per-respondent critical values for decisions about individual
respondents. Use the pooled ones for summaries over a group, such as the
proportion of respondents with a flagged change. When groups are
compared, such as the arms of a trial, analyse them together in one
call, so that one item calibration and one pooled critical value apply
to everyone. Separate calls give each group its own critical value,
which depends on that group's follow-up data, so the groups would be
flagged by different rules. With `critical = "simulate"`, per-respondent
critical values rest on `sim_iter` draws for each respondent, about 25
in each tail at the default, so use `critical = "exact"` or raise
`sim_iter` considerably. A message says so when fewer than 100 draws
fall in a tail.

**The test conditional on the total.** The tests above need the
respondent's location under the null and plug in an estimate of it.
`critical = "conditional"` needs none. Under the Rasch model the total
score over both occasions is sufficient for a common location, so given
that total the distribution of the two scores does not depend on the
location (Klauer, 1991; Fischer, 2003). The test compares the observed
split of the total with the other possible splits, ordered by the RCI.
With so few possible splits, a p-value that counts the whole probability
of the observed split holds the Type I error rate far below `alpha`. The
mid-P value used here counts half of it. Gittler and Fischer (2011)
randomise instead, which holds the rate at `alpha` but can give two
respondents with the same responses different verdicts.

On four to twenty items with four response categories, the mid-P test
flags at most 5.3 percent of unchanged respondents at any location (at
the centre of six items) and at most 4.8 percent on four, twelve and
twenty items. Against a true change of one logit on six items it flags
20.3 percent of respondents averaged over \\N(0, 1.4^2)\\, against 18.7
percent for per-respondent critical values and 12.6 percent with the
whole probability of the observed split counted. On twelve and twenty
items the mid-P test and the per-respondent critical values are level
(38.1 and 38.4 percent, 58.0 and 58.4 percent). Two limits apply. It
tests only `null = "measurement"`, since the total is not sufficient
when the location also varies between occasions. And a respondent whose
total is at or near either end of its range cannot be flagged, because
too few splits are possible. Their `crit_lower` and `crit_upper` are
`-Inf` and `Inf`, and the caption counts them.

The pooled critical value is a property of the sample as well as the
items, because it averages over where the respondents are. Targeting
matters more than the shape of the distribution. On six items, a
right-skewed sample (skewness 1) with the same mean and SD as \\N(0,
1.4^2)\\ gives the same value, 1.73. Moving the sample to \\N(-2,
1.4^2)\\, where 31 percent of respondents have an extreme score on at
least one occasion, lowers it to 1.55. Computing the value for the
sample at hand keeps the Type I error rate between 4.4 and 5.0 percent
in all these cases. Carrying the \\N(0, 1.4^2)\\ value over to the
\\N(-2, 1.4^2)\\ sample gives 2.7 percent, so a critical value published
for another sample is no substitute.

**Estimated item parameters.** The null treats the item parameters as
known. When they are estimated from the same data, as with the default
`anchor = "stack"`, the Type I error rate varies from sample to sample.
In 1,000 simulated samples per condition, with six, twelve or twenty
items with four categories and 100, 200 or 500 respondents from \\N(0,
1.4^2)\\, the pooled critical value gave an average rate between 4.7 and
5.0 percent. Its 95th percentile was 5.8 percent with six items and 100
respondents, and at most 5.2 percent with 500 respondents. The
per-respondent test averaged between 3.5 and 4.6 percent, and the test
conditional on the total between 3.9 and 4.5 percent, both with a 95th
percentile of at most 4.9 percent. Calibration samples of a few hundred
respondents, or external `item_params` from a larger sample, keep the
variation small.

**What the RCI measures, and what it does not.** The RCI answers whether
a change is distinguishable from the null. It is not a measure of how
much someone changed, and the two orderings differ. Its value mixes two
ingredients that it cannot separate: how far the respondent moved, and
how precisely each of their two positions was pinned down. On a scale of
six items with four response categories the standard error runs from
0.49 in the middle to 1.47 at the boundary, a factor of three within one
instrument. A respondent going from the minimum to the maximum score
moves 7.46 logits and scores RCI 3.59, while one going from 3 to 15
moves 3.21 logits and scores 3.66. The first traversed the whole scale,
the second less than half of it, and the second has the larger
statistic. Both statements are correct about their own question.

In a group comparison every case shares one standard error, so ordering
by the test statistic matches ordering by effect. Here the scale factor
changes from respondent to respondent, and the output is read one person
at a time, which is where the misreading does damage. Read `change` for
magnitude, in logits, and `rci` only for the decision. Do not rank
respondents by `rci`, and do not compare RCIs across instruments or
across regions of one scale as though they were a common currency.

Replacing 1.96 fixes the reference distribution, not the estimand. An
exact or simulated critical value under `null = "measurement"` is a well
calibrated answer to the measurement-error question, not to the retest
question.

**Calibration and its precondition.** `anchor = "stack"` calibrates on
both occasions row-bound together. It uses all the data and puts both
occasions on one metric by construction, at the cost of assuming the
items behave the same way on both occasions. When they do not, the
compromise calibration pulls the occasions toward each other and shrinks
apparent change. Test that precondition first with the package's DIF
tools, using occasion as the grouping variable on the stacked data.
`anchor = "t1"` measures follow-up on the baseline metric and keeps
post-treatment data out of it, at the cost of halving the calibration
sample. `"t2"` is the mirror.

Note that stacking puts each respondent in the data twice, so the item
parameters' own standard errors are optimistic. That does not propagate
into the person standard errors, which treat the thresholds as fixed.

**Conditional independence between occasions.** Both nulls assume that,
given \\\theta\\, the two response vectors are independent. That is a
conditional statement, and it does not rule out the two estimates being
strongly correlated, which they are, since both measure the same person.
What it rules out is carry-over: a time-2 answer depending on the time-1
answer to the same item beyond what \\\theta\\ explains. Administering
the occasions separately does not deliver it.

Positive carry-over does not raise the Type I error rate. It shrinks the
spread of the RCI below what the null assumes, so fewer unchanged
respondents are flagged, and fewer changed ones too. The damage is in
the direction of the verdicts. Marais (2009) shifts the time-2 location
of a dichotomous item by \\(1 - 2x\_{j1})d\\, where \\x\_{j1}\\ is the
time-1 response. For an item with maximum score \\m_j\\, shifting every
threshold by \\(1 - 2x\_{j1}/m_j)d\\ generalises it. The observed change
then acquires an outward drift that is zero at the centre of the items,
positive above it and negative below it. The values below are exact, for
twenty items with four categories located between -2.5 and 2.5 logits
and a sample from \\N(0, 1.4^2)\\. With no true change, the expected
estimated change at \\\theta = 2.5\\ is +0.20 logits at \\d = 0.5\\ and
+0.35 at \\d = 1\\, with the mirror image at \\\theta = -2.5\\. The Type
I error rate falls from 5.0 percent to 2.8 and 1.6 percent, and among
respondents above the items 67 and 81 percent of the false positives are
increases. A uniform true improvement of 0.5 logits is estimated as 0.32
at \\\theta = -2\\ and 0.60 at \\\theta = 2\\ when \\d = 0.5\\, and as
0.17 and 0.65 when \\d = 1\\, which reads as a gradient in baseline
severity. The probability of flagging it falls from 18 percent to 12 and
7 percent. `null = "retest"` does not address this, since it adds
symmetric variance while the drift is a shift in the conditional mean.

Screen for it before relying on a change verdict. Bind the two occasions
side by side into one analysis of 2k items, then compare the k same-item
pairs against a simulated Q3 cutoff, centred on the other cross-occasion
pairs:


    rack <- cbind(data_t1, setNames(data_t2, paste0(names(data_t2), "_t2")))
    k    <- ncol(data_t1)
    ct   <- RMlocdepQ3Cutoff(rack)$suggested_cutoff
    q3   <- as.matrix(RMlocdepQ3(rack, output = "dataframe"))
    cr   <- q3[(k + 1):(2 * k), seq_len(k)]
    same <- q3[cbind(k + seq_len(k), seq_len(k))] -
              mean(cr[row(cr) != col(cr)], na.rm = TRUE)
    sum(same > as.numeric(ct))

Binding side by side rather than stacking is what makes the correlation
computable, since `anchor = "stack"` puts the two occasions in different
rows. In a small simulation check (25 runs per condition, `n = 500`,
twenty items) this flagged no pair when there was no carry-over and
caught \\d = 0.5\\ in every run. Its error rates and power have not been
studied beyond that check. Real change does not set it off: a uniform
shift is absorbed into the time-2 item locations, and change that varies
between respondents lifts the within-occasion pairs rather than the
same-item ones.

A flag means the change verdicts should not be trusted, and in
particular that any apparent relationship between baseline and change
may be an artifact. The package offers no correction for it.

**`retest_sd_tip`.** For a respondent whose change is flagged, this is
the per-occasion retest SD that would bring their RCI back to the
critical value, \\\sigma^2\_{tip} = (\mathrm{change}^2/c^2 - SE_1^2 -
SE_2^2)/2\\. It is `NA` for respondents not flagged, for whom the
question does not arise. The critical value is held fixed at the one in
force, which is exact when `critical` is numeric and an approximation
otherwise, since an exact or simulated critical value drifts toward
\\\pm 1.96\\ as the added normal component smooths the discreteness.

## References

Caronni, A., Picardi, M., Scarano, S., Rota, V., & Amadei, M. (2026).
Improving single-subject change assessment: Deriving the minimal
detectable change of questionnaires' ordinal scores from Rasch analysis
measures. *Disability and Rehabilitation, 48*(7), 2169-2186.
[doi:10.1080/09638288.2025.2547398](https://doi.org/10.1080/09638288.2025.2547398)

Fischer, G. H. (2003). The precision of gain scores under an item
response theory perspective: A comparison of asymptotic and exact
conditional inference about change. *Applied Psychological Measurement,
27*(1), 3-26.
[doi:10.1177/0146621602239474](https://doi.org/10.1177/0146621602239474)

Gittler, G., & Fischer, G. (2011). IRT-based measurement of short-term
changes of ability, with an application to assessing the "Mozart
effect". *Journal of Educational and Behavioral Statistics, 36*(1),
33-75.
[doi:10.3102/1076998610366260](https://doi.org/10.3102/1076998610366260)

Jacobson, N. S., & Truax, P. (1991). Clinical significance: A
statistical approach to defining meaningful change in psychotherapy
research. *Journal of Consulting and Clinical Psychology, 59*(1), 12-19.
[doi:10.1037/0022-006X.59.1.12](https://doi.org/10.1037/0022-006X.59.1.12)

Klauer, K. C. (1991). An exact and optimal standardized person test for
assessing consistency with the Rasch model. *Psychometrika, 56*(2),
213-228.

Kreiner, S. (2025). On specific objectivity and measurement by Rasch
models: A statistical viewpoint. *Educational Methods & Psychometrics,
3*, 20. [doi:10.61186/emp.2025.7](https://doi.org/10.61186/emp.2025.7)

Marais, I. (2009). Response dependence and the measurement of change.
*Journal of Applied Measurement, 10*(1), 17-29.

Maassen, G. H. (2004). The standard error in the Jacobson and Truax
Reliable Change Index. *Journal of Clinical and Experimental
Neuropsychology, 26*(5), 643-657.
[doi:10.1080/13803390409609791](https://doi.org/10.1080/13803390409609791)

Warm, T. A. (1989). Weighted likelihood estimation of ability in item
response theory. *Psychometrika, 54*(3), 427-450.
[doi:10.1007/BF02294627](https://doi.org/10.1007/BF02294627)

Zumbo, B. D. (2026). Conditional standard error of measurement as an
estimand of individual score precision. *Psychometrika*.
[doi:10.1017/psy.2026.10141](https://doi.org/10.1017/psy.2026.10141)

## See also

[`RMretestSD()`](https://pgmj.github.io/easyRasch2/dev/reference/RMretestSD.md),
[`RMpersonParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonParameters.md),
[`RMreliabilityCurve()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliabilityCurve.md),
[`RMscoreSE()`](https://pgmj.github.io/easyRasch2/dev/reference/RMscoreSE.md)

## Examples

``` r
# \donttest{
# Simulate partial credit responses: thr holds each item's thresholds
sim_pcm <- function(thr, theta) {
  sapply(thr, function(d) vapply(theta, function(t) {
    p <- exp(cumsum(c(0, t - d)))
    sample(seq_along(p) - 1L, 1L, prob = p)
  }, integer(1)))
}
set.seed(1)
thr <- lapply(seq(-1.2, 1.2, length.out = 6), function(b) b + c(-0.8, 0, 0.8))
theta <- rnorm(80, 0, 1.4)
t1 <- as.data.frame(sim_pcm(thr, theta))
t2 <- as.data.frame(sim_pcm(thr, theta + 0.8))
colnames(t1) <- colnames(t2) <- paste0("I", 1:6)

# Per-respondent critical values, for decisions about each respondent
RMpersonChange(t1, t2)
#>    id sum_t1 sum_t2    theta_t1     se_t1    theta_t2     se_t2 extreme_t1
#> 1   1      5      8 -1.05265787 0.5342416 -0.30246523 0.5039273      FALSE
#> 2   2      9     12 -0.05692244 0.5055699  0.72136345 0.5361040      FALSE
#> 3   3      6     10 -0.79407316 0.5164849  0.19368859 0.5113013      FALSE
#> 4   4     12     17  0.72136345 0.5361040  2.76643368 0.9204042      FALSE
#> 5   5     10     15  0.19368859 0.5113013  1.68336335 0.6470375      FALSE
#> 6   6      5     10 -1.05265787 0.5342416  0.19368859 0.5113013      FALSE
#> 7   7     12     14  0.72136345 0.5361040  1.32134359 0.5929126      FALSE
#> 8   8     15     13  1.68336335 0.6470375  1.00745673 0.5585944      FALSE
#> 9   9     12     14  0.72136345 0.5361040  1.32134359 0.5929126      FALSE
#> 10 10      6     10 -0.79407316 0.5164849  0.19368859 0.5113013      FALSE
#> 11 11     14     16  1.32134359 0.5929126  2.13324117 0.7384993      FALSE
#> 12 12     10     15  0.19368859 0.5113013  1.68336335 0.6470375      FALSE
#> 13 13      7      7 -0.54647281 0.5071109 -0.54647281 0.5071109      FALSE
#> 14 14      0      2 -3.76951909 1.4711205 -2.05231802 0.6992678       TRUE
#> 15 15     17     16  2.76643368 0.9204042  2.13324117 0.7384993      FALSE
#> 16 16      7     13 -0.54647281 0.5071109  1.00745673 0.5585944      FALSE
#> 17 17      8     14 -0.30246523 0.5039273  1.32134359 0.5929126      FALSE
#> 18 18     16     16  2.13324117 0.7384993  2.13324117 0.7384993      FALSE
#> 19 19     12     17  0.72136345 0.5361040  2.76643368 0.9204042      FALSE
#> 20 20      7     15 -0.54647281 0.5071109  1.68336335 0.6470375      FALSE
#> 21 21     15     17  1.68336335 0.6470375  2.76643368 0.9204042      FALSE
#> 22 22     17     15  2.76643368 0.9204042  1.68336335 0.6470375      FALSE
#> 23 23      9     10 -0.05692244 0.5055699  0.19368859 0.5113013      FALSE
#> 24 24      1      1 -2.61813570 0.8735700 -2.61813570 0.8735700      FALSE
#> 25 25     11     17  0.45204624 0.5211334  2.76643368 0.9204042      FALSE
#> 26 26     12     14  0.72136345 0.5361040  1.32134359 0.5929126      FALSE
#> 27 27      6     13 -0.79407316 0.5164849  1.00745673 0.5585944      FALSE
#> 28 28      3      3 -1.65451471 0.6135234 -1.65451471 0.6135234      FALSE
#> 29 29      7     14 -0.54647281 0.5071109  1.32134359 0.5929126      FALSE
#> 30 30     13     15  1.00745673 0.5585944  1.68336335 0.6470375      FALSE
#> 31 31     16     18  2.13324117 0.7384993  4.00101566 1.5358175      FALSE
#> 32 32      9     10 -0.05692244 0.5055699  0.19368859 0.5113013      FALSE
#> 33 33     12     14  0.72136345 0.5361040  1.32134359 0.5929126      FALSE
#> 34 34      7     12 -0.54647281 0.5071109  0.72136345 0.5361040      FALSE
#> 35 35      3      2 -1.65451471 0.6135234 -2.05231802 0.6992678      FALSE
#> 36 36      8     14 -0.30246523 0.5039273  1.32134359 0.5929126      FALSE
#> 37 37      5     11 -1.05265787 0.5342416  0.45204624 0.5211334      FALSE
#> 38 38      8     10 -0.30246523 0.5039273  0.19368859 0.5113013      FALSE
#> 39 39     16     16  2.13324117 0.7384993  2.13324117 0.7384993      FALSE
#> 40 40     12     16  0.72136345 0.5361040  2.13324117 0.7384993      FALSE
#> 41 41     11     10  0.45204624 0.5211334  0.19368859 0.5113013      FALSE
#> 42 42      8      8 -0.30246523 0.5039273 -0.30246523 0.5039273      FALSE
#> 43 43     13     15  1.00745673 0.5585944  1.68336335 0.6470375      FALSE
#> 44 44     16     15  2.13324117 0.7384993  1.68336335 0.6470375      FALSE
#> 45 45      4      8 -1.33332113 0.5641476 -0.30246523 0.5039273      FALSE
#> 46 46      6      8 -0.79407316 0.5164849 -0.30246523 0.5039273      FALSE
#> 47 47     11     15  0.45204624 0.5211334  1.68336335 0.6470375      FALSE
#> 48 48     14     16  1.32134359 0.5929126  2.13324117 0.7384993      FALSE
#> 49 49     13     12  1.00745673 0.5585944  0.72136345 0.5361040      FALSE
#> 50 50     14     15  1.32134359 0.5929126  1.68336335 0.6470375      FALSE
#> 51 51     11     11  0.45204624 0.5211334  0.45204624 0.5211334      FALSE
#> 52 52      3     11 -1.65451471 0.6135234  0.45204624 0.5211334      FALSE
#> 53 53      7     16 -0.54647281 0.5071109  2.13324117 0.7384993      FALSE
#> 54 54      3     12 -1.65451471 0.6135234  0.72136345 0.5361040      FALSE
#> 55 55     17     17  2.76643368 0.9204042  2.76643368 0.9204042      FALSE
#> 56 56     18     17  4.00101566 1.5358175  2.76643368 0.9204042       TRUE
#> 57 57      6      9 -0.79407316 0.5164849 -0.05692244 0.5055699      FALSE
#> 58 58      7      8 -0.54647281 0.5071109 -0.30246523 0.5039273      FALSE
#> 59 59     13     14  1.00745673 0.5585944  1.32134359 0.5929126      FALSE
#> 60 60      7     11 -0.54647281 0.5071109  0.45204624 0.5211334      FALSE
#> 61 61     17     18  2.76643368 0.9204042  4.00101566 1.5358175      FALSE
#> 62 62     10     12  0.19368859 0.5113013  0.72136345 0.5361040      FALSE
#> 63 63     13     18  1.00745673 0.5585944  4.00101566 1.5358175      FALSE
#> 64 64      9     16 -0.05692244 0.5055699  2.13324117 0.7384993      FALSE
#> 65 65      1      4 -2.61813570 0.8735700 -1.33332113 0.5641476      FALSE
#> 66 66      7     16 -0.54647281 0.5071109  2.13324117 0.7384993      FALSE
#> 67 67      1      1 -2.61813570 0.8735700 -2.61813570 0.8735700      FALSE
#> 68 68     16     18  2.13324117 0.7384993  4.00101566 1.5358175      FALSE
#> 69 69     11     13  0.45204624 0.5211334  1.00745673 0.5585944      FALSE
#> 70 70     16     18  2.13324117 0.7384993  4.00101566 1.5358175      FALSE
#> 71 71     17     17  2.76643368 0.9204042  2.76643368 0.9204042      FALSE
#> 72 72      6      7 -0.79407316 0.5164849 -0.54647281 0.5071109      FALSE
#> 73 73     12     14  0.72136345 0.5361040  1.32134359 0.5929126      FALSE
#> 74 74      4      9 -1.33332113 0.5641476 -0.05692244 0.5055699      FALSE
#> 75 75      1      5 -2.61813570 0.8735700 -1.05265787 0.5342416      FALSE
#> 76 76     11     15  0.45204624 0.5211334  1.68336335 0.6470375      FALSE
#> 77 77      9     12 -0.05692244 0.5055699  0.72136345 0.5361040      FALSE
#> 78 78      9     12 -0.05692244 0.5055699  0.72136345 0.5361040      FALSE
#> 79 79     10     14  0.19368859 0.5113013  1.32134359 0.5929126      FALSE
#> 80 80      6      7 -0.79407316 0.5164849 -0.54647281 0.5071109      FALSE
#>    extreme_t2     change   se_diff        rci     p_value crit_lower crit_upper
#> 1       FALSE  0.7501926 0.7344092  1.0214914 0.329116293  -1.743296   1.743296
#> 2       FALSE  0.7782859 0.7368910  1.0561750 0.298792822  -1.768831   1.768831
#> 3       FALSE  0.9877617 0.7267638  1.3591234 0.188335963  -1.741200   1.741200
#> 4       FALSE  2.0450702 1.0651532  1.9199775 0.030210732  -1.806381   1.806381
#> 5       FALSE  1.4896748 0.8246736  1.8063810 0.057761577  -1.806381   1.806381
#> 6       FALSE  1.2463465 0.7394885  1.6854171 0.094449045  -1.741200   1.741200
#> 7       FALSE  0.5999801 0.7993452  0.7505895 0.463089163  -1.806381   1.806381
#> 8       FALSE -0.6759066 0.8548013 -0.7907178 0.434575202  -1.806381   1.806381
#> 9       FALSE  0.5999801 0.7993452  0.7505895 0.463089163  -1.806381   1.806381
#> 10      FALSE  0.9877617 0.7267638  1.3591234 0.188335963  -1.741200   1.741200
#> 11      FALSE  0.8118976 0.9470620  0.8572803 0.391550472  -1.633752   1.633752
#> 12      FALSE  1.4896748 0.8246736  1.8063810 0.057761577  -1.806381   1.806381
#> 13      FALSE  0.0000000 0.7171631  0.0000000 1.000000000  -1.743296   1.743296
#> 14      FALSE  1.7172011 1.6288557  1.0542377 0.242112480  -1.326913   1.326913
#> 15      FALSE -0.6331925 1.1800530 -0.5365797 0.627624537  -1.390688   1.390688
#> 16      FALSE  1.5539295 0.7544463  2.0596955 0.033628004  -1.768831   1.768831
#> 17      FALSE  1.6238088 0.7781311  2.0868061 0.029489280  -1.768831   1.768831
#> 18      FALSE  0.0000000 1.0443957  0.0000000 1.000000000  -1.627701   1.627701
#> 19      FALSE  2.0450702 1.0651532  1.9199775 0.030210732  -1.806381   1.806381
#> 20      FALSE  2.2298362 0.8220821  2.7124251 0.003126585  -1.768831   1.768831
#> 21      FALSE  1.0830703 1.1250785  0.9626621 0.325322126  -1.627701   1.627701
#> 22      FALSE -1.0830703 1.1250785 -0.9626621 0.325322126  -1.627701   1.627701
#> 23      FALSE  0.2506110 0.7190480  0.3485317 0.760045603  -1.768831   1.768831
#> 24      FALSE  0.0000000 1.2354146  0.0000000 1.000000000  -1.326913   1.326913
#> 25      FALSE  2.3143874 1.0576975  2.1881373 0.012273821  -1.806381   1.806381
#> 26      FALSE  0.5999801 0.7993452  0.7505895 0.463089163  -1.806381   1.806381
#> 27      FALSE  1.8015299 0.7607788  2.3680076 0.013474309  -1.768831   1.768831
#> 28      FALSE  0.0000000 0.8676531  0.0000000 1.000000000  -1.546221   1.546221
#> 29      FALSE  1.8678164 0.7801966  2.3940329 0.011580556  -1.768831   1.768831
#> 30      FALSE  0.6759066 0.8548013  0.7907178 0.434575202  -1.806381   1.806381
#> 31       TRUE  1.8677745 1.7041469  1.0960173 0.220854906  -1.390688   1.390688
#> 32      FALSE  0.2506110 0.7190480  0.3485317 0.760045603  -1.768831   1.768831
#> 33      FALSE  0.5999801 0.7993452  0.7505895 0.463089163  -1.806381   1.806381
#> 34      FALSE  1.2678363 0.7379491  1.7180538 0.081723862  -1.768831   1.768831
#> 35      FALSE -0.3978033 0.9302615 -0.4276252 0.691967404  -1.546221   1.546221
#> 36      FALSE  1.6238088 0.7781311  2.0868061 0.029489280  -1.768831   1.768831
#> 37      FALSE  1.5047041 0.7463204  2.0161636 0.039551763  -1.741200   1.741200
#> 38      FALSE  0.4961538 0.7178940  0.6911241 0.511989203  -1.768831   1.768831
#> 39      FALSE  0.0000000 1.0443957  0.0000000 1.000000000  -1.627701   1.627701
#> 40      FALSE  1.4118777 0.9125725  1.5471403 0.101201563  -1.806381   1.806381
#> 41      FALSE -0.2583577 0.7300747 -0.3538784 0.755668383  -1.768831   1.768831
#> 42      FALSE  0.0000000 0.7126608  0.0000000 1.000000000  -1.741200   1.741200
#> 43      FALSE  0.6759066 0.8548013  0.7907178 0.434575202  -1.806381   1.806381
#> 44      FALSE -0.4498778 0.9818547 -0.4581918 0.679966902  -1.633752   1.633752
#> 45      FALSE  1.0308559 0.7564425  1.3627684 0.162955612  -1.743296   1.743296
#> 46      FALSE  0.4916079 0.7215950  0.6812796 0.590879670  -1.743296   1.743296
#> 47      FALSE  1.2313171 0.8308054  1.4820764 0.124112479  -1.806381   1.806381
#> 48      FALSE  0.8118976 0.9470620  0.8572803 0.391550472  -1.633752   1.633752
#> 49      FALSE -0.2860933 0.7742320 -0.3695188 0.741284189  -1.806381   1.806381
#> 50      FALSE  0.3620198 0.8776120  0.4125055 0.710011358  -1.633752   1.633752
#> 51      FALSE  0.0000000 0.7369940  0.0000000 1.000000000  -1.806381   1.806381
#> 52      FALSE  2.1065610 0.8049789  2.6169145 0.005734896  -1.741200   1.741200
#> 53      FALSE  2.6797140 0.8958474  2.9912616 0.001014049  -1.768831   1.768831
#> 54      FALSE  2.3758782 0.8147505  2.9160805 0.001760331  -1.741200   1.741200
#> 55      FALSE  0.0000000 1.3016482  0.0000000 1.000000000  -1.390688   1.390688
#> 56      FALSE -1.2345820 1.7904970 -0.6895192 0.508521297  -1.390688   1.390688
#> 57      FALSE  0.7371507 0.7227431  1.0199346 0.371693454  -1.741200   1.741200
#> 58      FALSE  0.2440076 0.7149155  0.3413097 0.858390088  -1.741200   1.741200
#> 59      FALSE  0.3138869 0.8145999  0.3853264 0.728898443  -1.806381   1.806381
#> 60      FALSE  0.9985191 0.7271461  1.3732027 0.171335134  -1.768831   1.768831
#> 61       TRUE  1.2345820 1.7904970  0.6895192 0.508521297  -1.390688   1.390688
#> 62      FALSE  0.5276749 0.7408350  0.7122704 0.495277291  -1.806381   1.806381
#> 63       TRUE  2.9935589 1.6342470  1.8317665 0.044260180  -1.806381   1.806381
#> 64      FALSE  2.1901636 0.8949760  2.4471757 0.006235966  -1.806381   1.806381
#> 65      FALSE  1.2848146 1.0398976  1.2355202 0.181562692  -1.546221   1.546221
#> 66      FALSE  2.6797140 0.8958474  2.9912616 0.001014049  -1.768831   1.768831
#> 67      FALSE  0.0000000 1.2354146  0.0000000 1.000000000  -1.326913   1.326913
#> 68       TRUE  1.8677745 1.7041469  1.0960173 0.220854906  -1.390688   1.390688
#> 69      FALSE  0.5554105 0.7639423  0.7270320 0.482205892  -1.806381   1.806381
#> 70       TRUE  1.8677745 1.7041469  1.0960173 0.220854906  -1.390688   1.390688
#> 71      FALSE  0.0000000 1.3016482  0.0000000 1.000000000  -1.390688   1.390688
#> 72      FALSE  0.2476003 0.7238218  0.3420736 0.796930338  -1.743296   1.743296
#> 73      FALSE  0.5999801 0.7993452  0.7505895 0.463089163  -1.806381   1.806381
#> 74      FALSE  1.2763987 0.7575378  1.6849307 0.103436352  -1.743296   1.743296
#> 75      FALSE  1.5654778 1.0239818  1.5288141 0.089585006  -1.735877   1.735877
#> 76      FALSE  1.2313171 0.8308054  1.4820764 0.124112479  -1.806381   1.806381
#> 77      FALSE  0.7782859 0.7368910  1.0561750 0.298792822  -1.768831   1.768831
#> 78      FALSE  0.7782859 0.7368910  1.0561750 0.298792822  -1.768831   1.768831
#> 79      FALSE  1.1276550 0.7829268  1.4403070 0.141609572  -1.806381   1.806381
#> 80      FALSE  0.2476003 0.7238218  0.3420736 0.796930338  -1.743296   1.743296
#>     change_class retest_sd_tip
#> 1  none detected            NA
#> 2  none detected            NA
#> 3  none detected            NA
#> 4       increase     0.2712767
#> 5  none detected            NA
#> 6  none detected            NA
#> 7  none detected            NA
#> 8  none detected            NA
#> 9  none detected            NA
#> 10 none detected            NA
#> 11 none detected            NA
#> 12 none detected            NA
#> 13 none detected            NA
#> 14 none detected            NA
#> 15 none detected            NA
#> 16      increase     0.3182643
#> 17      increase     0.3444260
#> 18 none detected            NA
#> 19      increase     0.2712767
#> 20      increase     0.6757815
#> 21 none detected            NA
#> 22 none detected            NA
#> 23 none detected            NA
#> 24 none detected            NA
#> 25      increase     0.5112843
#> 26 none detected            NA
#> 27      increase     0.4788160
#> 28 none detected            NA
#> 29      increase     0.5031632
#> 30 none detected            NA
#> 31 none detected            NA
#> 32 none detected            NA
#> 33 none detected            NA
#> 34 none detected            NA
#> 35 none detected            NA
#> 36      increase     0.3444260
#> 37      increase     0.3080643
#> 38 none detected            NA
#> 39 none detected            NA
#> 40 none detected            NA
#> 41 none detected            NA
#> 42 none detected            NA
#> 43 none detected            NA
#> 44 none detected            NA
#> 45 none detected            NA
#> 46 none detected            NA
#> 47 none detected            NA
#> 48 none detected            NA
#> 49 none detected            NA
#> 50 none detected            NA
#> 51 none detected            NA
#> 52      increase     0.6386334
#> 53      increase     0.8638781
#> 54      increase     0.7739702
#> 55 none detected            NA
#> 56 none detected            NA
#> 57 none detected            NA
#> 58 none detected            NA
#> 59 none detected            NA
#> 60 none detected            NA
#> 61 none detected            NA
#> 62 none detected            NA
#> 63      increase     0.1944137
#> 64      increase     0.5783925
#> 65 none detected            NA
#> 66      increase     0.8638781
#> 67 none detected            NA
#> 68 none detected            NA
#> 69 none detected            NA
#> 70 none detected            NA
#> 71 none detected            NA
#> 72 none detected            NA
#> 73 none detected            NA
#> 74 none detected            NA
#> 75 none detected            NA
#> 76 none detected            NA
#> 77 none detected            NA
#> 78 none detected            NA
#> 79 none detected            NA
#> 80 none detected            NA

# One pooled pair, for a group summary such as the share flagged
pooled <- RMpersonChange(t1, t2, crit_scope = "pooled")
mean(pooled$change_class != "none detected")
#> [1] 0.225

# The test conditional on each respondent's two-occasion total
RMpersonChange(t1, t2, critical = "conditional")
#>    id sum_t1 sum_t2    theta_t1     se_t1    theta_t2     se_t2 extreme_t1
#> 1   1      5      8 -1.05265787 0.5342416 -0.30246523 0.5039273      FALSE
#> 2   2      9     12 -0.05692244 0.5055699  0.72136345 0.5361040      FALSE
#> 3   3      6     10 -0.79407316 0.5164849  0.19368859 0.5113013      FALSE
#> 4   4     12     17  0.72136345 0.5361040  2.76643368 0.9204042      FALSE
#> 5   5     10     15  0.19368859 0.5113013  1.68336335 0.6470375      FALSE
#> 6   6      5     10 -1.05265787 0.5342416  0.19368859 0.5113013      FALSE
#> 7   7     12     14  0.72136345 0.5361040  1.32134359 0.5929126      FALSE
#> 8   8     15     13  1.68336335 0.6470375  1.00745673 0.5585944      FALSE
#> 9   9     12     14  0.72136345 0.5361040  1.32134359 0.5929126      FALSE
#> 10 10      6     10 -0.79407316 0.5164849  0.19368859 0.5113013      FALSE
#> 11 11     14     16  1.32134359 0.5929126  2.13324117 0.7384993      FALSE
#> 12 12     10     15  0.19368859 0.5113013  1.68336335 0.6470375      FALSE
#> 13 13      7      7 -0.54647281 0.5071109 -0.54647281 0.5071109      FALSE
#> 14 14      0      2 -3.76951909 1.4711205 -2.05231802 0.6992678       TRUE
#> 15 15     17     16  2.76643368 0.9204042  2.13324117 0.7384993      FALSE
#> 16 16      7     13 -0.54647281 0.5071109  1.00745673 0.5585944      FALSE
#> 17 17      8     14 -0.30246523 0.5039273  1.32134359 0.5929126      FALSE
#> 18 18     16     16  2.13324117 0.7384993  2.13324117 0.7384993      FALSE
#> 19 19     12     17  0.72136345 0.5361040  2.76643368 0.9204042      FALSE
#> 20 20      7     15 -0.54647281 0.5071109  1.68336335 0.6470375      FALSE
#> 21 21     15     17  1.68336335 0.6470375  2.76643368 0.9204042      FALSE
#> 22 22     17     15  2.76643368 0.9204042  1.68336335 0.6470375      FALSE
#> 23 23      9     10 -0.05692244 0.5055699  0.19368859 0.5113013      FALSE
#> 24 24      1      1 -2.61813570 0.8735700 -2.61813570 0.8735700      FALSE
#> 25 25     11     17  0.45204624 0.5211334  2.76643368 0.9204042      FALSE
#> 26 26     12     14  0.72136345 0.5361040  1.32134359 0.5929126      FALSE
#> 27 27      6     13 -0.79407316 0.5164849  1.00745673 0.5585944      FALSE
#> 28 28      3      3 -1.65451471 0.6135234 -1.65451471 0.6135234      FALSE
#> 29 29      7     14 -0.54647281 0.5071109  1.32134359 0.5929126      FALSE
#> 30 30     13     15  1.00745673 0.5585944  1.68336335 0.6470375      FALSE
#> 31 31     16     18  2.13324117 0.7384993  4.00101566 1.5358175      FALSE
#> 32 32      9     10 -0.05692244 0.5055699  0.19368859 0.5113013      FALSE
#> 33 33     12     14  0.72136345 0.5361040  1.32134359 0.5929126      FALSE
#> 34 34      7     12 -0.54647281 0.5071109  0.72136345 0.5361040      FALSE
#> 35 35      3      2 -1.65451471 0.6135234 -2.05231802 0.6992678      FALSE
#> 36 36      8     14 -0.30246523 0.5039273  1.32134359 0.5929126      FALSE
#> 37 37      5     11 -1.05265787 0.5342416  0.45204624 0.5211334      FALSE
#> 38 38      8     10 -0.30246523 0.5039273  0.19368859 0.5113013      FALSE
#> 39 39     16     16  2.13324117 0.7384993  2.13324117 0.7384993      FALSE
#> 40 40     12     16  0.72136345 0.5361040  2.13324117 0.7384993      FALSE
#> 41 41     11     10  0.45204624 0.5211334  0.19368859 0.5113013      FALSE
#> 42 42      8      8 -0.30246523 0.5039273 -0.30246523 0.5039273      FALSE
#> 43 43     13     15  1.00745673 0.5585944  1.68336335 0.6470375      FALSE
#> 44 44     16     15  2.13324117 0.7384993  1.68336335 0.6470375      FALSE
#> 45 45      4      8 -1.33332113 0.5641476 -0.30246523 0.5039273      FALSE
#> 46 46      6      8 -0.79407316 0.5164849 -0.30246523 0.5039273      FALSE
#> 47 47     11     15  0.45204624 0.5211334  1.68336335 0.6470375      FALSE
#> 48 48     14     16  1.32134359 0.5929126  2.13324117 0.7384993      FALSE
#> 49 49     13     12  1.00745673 0.5585944  0.72136345 0.5361040      FALSE
#> 50 50     14     15  1.32134359 0.5929126  1.68336335 0.6470375      FALSE
#> 51 51     11     11  0.45204624 0.5211334  0.45204624 0.5211334      FALSE
#> 52 52      3     11 -1.65451471 0.6135234  0.45204624 0.5211334      FALSE
#> 53 53      7     16 -0.54647281 0.5071109  2.13324117 0.7384993      FALSE
#> 54 54      3     12 -1.65451471 0.6135234  0.72136345 0.5361040      FALSE
#> 55 55     17     17  2.76643368 0.9204042  2.76643368 0.9204042      FALSE
#> 56 56     18     17  4.00101566 1.5358175  2.76643368 0.9204042       TRUE
#> 57 57      6      9 -0.79407316 0.5164849 -0.05692244 0.5055699      FALSE
#> 58 58      7      8 -0.54647281 0.5071109 -0.30246523 0.5039273      FALSE
#> 59 59     13     14  1.00745673 0.5585944  1.32134359 0.5929126      FALSE
#> 60 60      7     11 -0.54647281 0.5071109  0.45204624 0.5211334      FALSE
#> 61 61     17     18  2.76643368 0.9204042  4.00101566 1.5358175      FALSE
#> 62 62     10     12  0.19368859 0.5113013  0.72136345 0.5361040      FALSE
#> 63 63     13     18  1.00745673 0.5585944  4.00101566 1.5358175      FALSE
#> 64 64      9     16 -0.05692244 0.5055699  2.13324117 0.7384993      FALSE
#> 65 65      1      4 -2.61813570 0.8735700 -1.33332113 0.5641476      FALSE
#> 66 66      7     16 -0.54647281 0.5071109  2.13324117 0.7384993      FALSE
#> 67 67      1      1 -2.61813570 0.8735700 -2.61813570 0.8735700      FALSE
#> 68 68     16     18  2.13324117 0.7384993  4.00101566 1.5358175      FALSE
#> 69 69     11     13  0.45204624 0.5211334  1.00745673 0.5585944      FALSE
#> 70 70     16     18  2.13324117 0.7384993  4.00101566 1.5358175      FALSE
#> 71 71     17     17  2.76643368 0.9204042  2.76643368 0.9204042      FALSE
#> 72 72      6      7 -0.79407316 0.5164849 -0.54647281 0.5071109      FALSE
#> 73 73     12     14  0.72136345 0.5361040  1.32134359 0.5929126      FALSE
#> 74 74      4      9 -1.33332113 0.5641476 -0.05692244 0.5055699      FALSE
#> 75 75      1      5 -2.61813570 0.8735700 -1.05265787 0.5342416      FALSE
#> 76 76     11     15  0.45204624 0.5211334  1.68336335 0.6470375      FALSE
#> 77 77      9     12 -0.05692244 0.5055699  0.72136345 0.5361040      FALSE
#> 78 78      9     12 -0.05692244 0.5055699  0.72136345 0.5361040      FALSE
#> 79 79     10     14  0.19368859 0.5113013  1.32134359 0.5929126      FALSE
#> 80 80      6      7 -0.79407316 0.5164849 -0.54647281 0.5071109      FALSE
#>    extreme_t2     change   se_diff        rci     p_value crit_lower crit_upper
#> 1       FALSE  0.7501926 0.7344092  1.0214914 0.307673684 -1.6849307  1.6849307
#> 2       FALSE  0.7782859 0.7368910  1.0561750 0.298685812 -1.7411996  1.7411996
#> 3       FALSE  0.9877617 0.7267638  1.3591234 0.176279449 -1.3591234  1.3591234
#> 4       FALSE  2.0450702 1.0651532  1.9199775 0.036330113 -1.2157975  1.2157975
#> 5       FALSE  1.4896748 0.8246736  1.8063810 0.066553940 -1.8063810  1.8063810
#> 6       FALSE  1.2463465 0.7394885  1.6854171 0.090012406 -1.6854171  1.6854171
#> 7       FALSE  0.5999801 0.7993452  0.7505895 0.459550033 -1.4820764  1.4820764
#> 8       FALSE -0.6759066 0.8548013 -0.7907178 0.433990918 -1.5471403  1.5471403
#> 9       FALSE  0.5999801 0.7993452  0.7505895 0.459550033 -1.4820764  1.4820764
#> 10      FALSE  0.9877617 0.7267638  1.3591234 0.176279449 -1.3591234  1.3591234
#> 11      FALSE  0.8118976 0.9470620  0.8572803 0.393899999 -1.6337525  1.6337525
#> 12      FALSE  1.4896748 0.8246736  1.8063810 0.066553940 -1.8063810  1.8063810
#> 13      FALSE  0.0000000 0.7171631  0.0000000 0.859681233 -1.3537525  1.3537525
#> 14      FALSE  1.7172011 1.6288557  1.0542377 0.242830884       -Inf        Inf
#> 15      FALSE -0.6331925 1.1800530 -0.5365797 0.601836947       -Inf        Inf
#> 16      FALSE  1.5539295 0.7544463  2.0596955 0.037930468 -1.3915158  1.3915158
#> 17      FALSE  1.6238088 0.7781311  2.0868061 0.034494274 -1.4127464  1.4127464
#> 18      FALSE  0.0000000 1.0443957  0.0000000 0.790014274 -0.9626621  0.9626621
#> 19      FALSE  2.0450702 1.0651532  1.9199775 0.036330113 -1.2157975  1.2157975
#> 20      FALSE  2.2298362 0.8220821  2.7124251 0.004448475 -1.4127464  1.4127464
#> 21      FALSE  1.0830703 1.1250785  0.9626621 0.332478100 -0.9626621  0.9626621
#> 22      FALSE -1.0830703 1.1250785 -0.9626621 0.332478100 -0.9626621  0.9626621
#> 23      FALSE  0.2506110 0.7190480  0.3485317 0.733224878 -1.7180538  1.7180538
#> 24      FALSE  0.0000000 1.2354146  0.0000000 0.742830884       -Inf        Inf
#> 25      FALSE  2.3143874 1.0576975  2.1881373 0.014959066 -1.5471403  1.5471403
#> 26      FALSE  0.5999801 0.7993452  0.7505895 0.459550033 -1.4820764  1.4820764
#> 27      FALSE  1.8015299 0.7607788  2.3680076 0.015845837 -1.7180538  1.7180538
#> 28      FALSE  0.0000000 0.8676531  0.0000000 0.829162216 -1.5288141  1.5288141
#> 29      FALSE  1.8678164 0.7801966  2.3940329 0.014277688 -1.7411996  1.7411996
#> 30      FALSE  0.6759066 0.8548013  0.7907178 0.433990918 -1.5471403  1.5471403
#> 31       TRUE  1.8677745 1.7041469  1.0960173 0.232308484       -Inf        Inf
#> 32      FALSE  0.2506110 0.7190480  0.3485317 0.733224878 -1.7180538  1.7180538
#> 33      FALSE  0.5999801 0.7993452  0.7505895 0.459550033 -1.4820764  1.4820764
#> 34      FALSE  1.2678363 0.7379491  1.7180538 0.086580162 -1.7180538  1.7180538
#> 35      FALSE -0.3978033 0.9302615 -0.4276252 0.669460678 -1.2355202  1.2355202
#> 36      FALSE  1.6238088 0.7781311  2.0868061 0.034494274 -1.4127464  1.4127464
#> 37      FALSE  1.5047041 0.7463204  2.0161636 0.041328218 -1.3591234  1.3591234
#> 38      FALSE  0.4961538 0.7178940  0.6911241 0.497553240 -1.3732027  1.3732027
#> 39      FALSE  0.0000000 1.0443957  0.0000000 0.790014274 -0.9626621  0.9626621
#> 40      FALSE  1.4118777 0.9125725  1.5471403 0.113039456 -1.5471403  1.5471403
#> 41      FALSE -0.2583577 0.7300747 -0.3538784 0.729559712 -1.7411996  1.7411996
#> 42      FALSE  0.0000000 0.7126608  0.0000000 0.859919586 -1.3591234  1.3591234
#> 43      FALSE  0.6759066 0.8548013  0.7907178 0.433990918 -1.5471403  1.5471403
#> 44      FALSE -0.4498778 0.9818547 -0.4581918 0.653729697 -1.3199018  1.3199018
#> 45      FALSE  1.0308559 0.7564425  1.3627684 0.168468498 -1.3627684  1.3627684
#> 46      FALSE  0.4916079 0.7215950  0.6812796 0.499627716 -1.3537525  1.3537525
#> 47      FALSE  1.2313171 0.8308054  1.4820764 0.135814395 -1.4820764  1.4820764
#> 48      FALSE  0.8118976 0.9470620  0.8572803 0.393899999 -1.6337525  1.6337525
#> 49      FALSE -0.2860933 0.7742320 -0.3695188 0.717380770 -1.8063810  1.8063810
#> 50      FALSE  0.3620198 0.8776120  0.4125055 0.685423512 -1.2157975  1.2157975
#> 51      FALSE  0.0000000 0.7369940  0.0000000 0.854318346 -1.4127464  1.4127464
#> 52      FALSE  2.1065610 0.8049789  2.6169145 0.005780315 -1.3537525  1.3537525
#> 53      FALSE  2.6797140 0.8958474  2.9912616 0.001074007 -1.7688312  1.7688312
#> 54      FALSE  2.3758782 0.8147505  2.9160805 0.001888101 -1.6854171  1.6854171
#> 55      FALSE  0.0000000 1.3016482  0.0000000 0.732308484       -Inf        Inf
#> 56      FALSE -1.2345820 1.7904970 -0.6895192 0.500000000       -Inf        Inf
#> 57      FALSE  0.7371507 0.7227431  1.0199346 0.311566602 -1.6854171  1.6854171
#> 58      FALSE  0.2440076 0.7149155  0.3413097 0.736544514 -1.6854171  1.6854171
#> 59      FALSE  0.3138869 0.8145999  0.3853264 0.705277420 -1.8600189  1.8600189
#> 60      FALSE  0.9985191 0.7271461  1.3732027 0.173603693 -1.3732027  1.3732027
#> 61       TRUE  1.2345820 1.7904970  0.6895192 0.500000000       -Inf        Inf
#> 62      FALSE  0.5276749 0.7408350  0.7122704 0.485188163 -1.4127464  1.4127464
#> 63       TRUE  2.9935589 1.6342470  1.8317665 0.016840181 -1.3199018  1.3199018
#> 64      FALSE  2.1901636 0.8949760  2.4471757 0.009161029 -1.8063810  1.8063810
#> 65      FALSE  1.2848146 1.0398976  1.2355202 0.192289386 -1.2355202  1.2355202
#> 66      FALSE  2.6797140 0.8958474  2.9912616 0.001074007 -1.7688312  1.7688312
#> 67      FALSE  0.0000000 1.2354146  0.0000000 0.742830884       -Inf        Inf
#> 68       TRUE  1.8677745 1.7041469  1.0960173 0.232308484       -Inf        Inf
#> 69      FALSE  0.5554105 0.7639423  0.7270320 0.475263062 -1.4403070  1.4403070
#> 70       TRUE  1.8677745 1.7041469  1.0960173 0.232308484       -Inf        Inf
#> 71      FALSE  0.0000000 1.3016482  0.0000000 0.732308484       -Inf        Inf
#> 72      FALSE  0.2476003 0.7238218  0.3420736 0.734643853 -1.6849307  1.6849307
#> 73      FALSE  0.5999801 0.7993452  0.7505895 0.459550033 -1.4820764  1.4820764
#> 74      FALSE  1.2763987 0.7575378  1.6849307 0.087037071 -1.6849307  1.6849307
#> 75      FALSE  1.5654778 1.0239818  1.5288141 0.098188138 -1.5288141  1.5288141
#> 76      FALSE  1.2313171 0.8308054  1.4820764 0.135814395 -1.4820764  1.4820764
#> 77      FALSE  0.7782859 0.7368910  1.0561750 0.298685812 -1.7411996  1.7411996
#> 78      FALSE  0.7782859 0.7368910  1.0561750 0.298685812 -1.7411996  1.7411996
#> 79      FALSE  1.1276550 0.7829268  1.4403070 0.151082551 -1.4403070  1.4403070
#> 80      FALSE  0.2476003 0.7238218  0.3420736 0.734643853 -1.6849307  1.6849307
#>     change_class retest_sd_tip
#> 1  none detected            NA
#> 2  none detected            NA
#> 3  none detected            NA
#> 4       increase     0.9205558
#> 5  none detected            NA
#> 6  none detected            NA
#> 7  none detected            NA
#> 8  none detected            NA
#> 9  none detected            NA
#> 10 none detected            NA
#> 11 none detected            NA
#> 12 none detected            NA
#> 13 none detected            NA
#> 14 none detected            NA
#> 15 none detected            NA
#> 16      increase     0.5821804
#> 17      increase     0.5981761
#> 18 none detected            NA
#> 19      increase     0.9205558
#> 20      increase     0.9527413
#> 21 none detected            NA
#> 22 none detected            NA
#> 23 none detected            NA
#> 24 none detected            NA
#> 25      increase     0.7480080
#> 26 none detected            NA
#> 27      increase     0.5102703
#> 28 none detected            NA
#> 29      increase     0.5205850
#> 30 none detected            NA
#> 31 none detected            NA
#> 32 none detected            NA
#> 33 none detected            NA
#> 34 none detected            NA
#> 35 none detected            NA
#> 36      increase     0.5981761
#> 37      increase     0.5782329
#> 38 none detected            NA
#> 39 none detected            NA
#> 40 none detected            NA
#> 41 none detected            NA
#> 42 none detected            NA
#> 43 none detected            NA
#> 44 none detected            NA
#> 45 none detected            NA
#> 46 none detected            NA
#> 47 none detected            NA
#> 48 none detected            NA
#> 49 none detected            NA
#> 50 none detected            NA
#> 51 none detected            NA
#> 52      increase     0.9416543
#> 53      increase     0.8638781
#> 54      increase     0.8134325
#> 55 none detected            NA
#> 56 none detected            NA
#> 57 none detected            NA
#> 58 none detected            NA
#> 59 none detected            NA
#> 60 none detected            NA
#> 61 none detected            NA
#> 62 none detected            NA
#> 63      increase     1.1120107
#> 64      increase     0.5783925
#> 65 none detected            NA
#> 66      increase     0.8638781
#> 67 none detected            NA
#> 68 none detected            NA
#> 69 none detected            NA
#> 70 none detected            NA
#> 71 none detected            NA
#> 72 none detected            NA
#> 73 none detected            NA
#> 74 none detected            NA
#> 75 none detected            NA
#> 76 none detected            NA
#> 77 none detected            NA
#> 78 none detected            NA
#> 79 none detected            NA
#> 80 none detected            NA

# A single respondent needs an external calibration
names(thr) <- paste0("I", 1:6)
RMpersonChange(t1[1, ], t2[1, ], item_params = thr)
#>   id sum_t1 sum_t2   theta_t1     se_t1  theta_t2     se_t2 extreme_t1
#> 1  1      5      8 -0.9554345 0.5288866 -0.228083 0.4890212      FALSE
#>   extreme_t2    change   se_diff     rci   p_value crit_lower crit_upper
#> 1      FALSE 0.7273516 0.7203213 1.00976 0.3107644  -1.791785   1.791785
#>    change_class retest_sd_tip
#> 1 none detected            NA

# Monte Carlo alternative to the pooled exact values, for comparison
RMpersonChange(t1, t2, critical = "simulate", crit_scope = "pooled",
               sim_iter = 200, parallel = FALSE, seed = 1)
#>    id sum_t1 sum_t2    theta_t1     se_t1    theta_t2     se_t2 extreme_t1
#> 1   1      5      8 -1.05265787 0.5342416 -0.30246523 0.5039273      FALSE
#> 2   2      9     12 -0.05692244 0.5055699  0.72136345 0.5361040      FALSE
#> 3   3      6     10 -0.79407316 0.5164849  0.19368859 0.5113013      FALSE
#> 4   4     12     17  0.72136345 0.5361040  2.76643368 0.9204042      FALSE
#> 5   5     10     15  0.19368859 0.5113013  1.68336335 0.6470375      FALSE
#> 6   6      5     10 -1.05265787 0.5342416  0.19368859 0.5113013      FALSE
#> 7   7     12     14  0.72136345 0.5361040  1.32134359 0.5929126      FALSE
#> 8   8     15     13  1.68336335 0.6470375  1.00745673 0.5585944      FALSE
#> 9   9     12     14  0.72136345 0.5361040  1.32134359 0.5929126      FALSE
#> 10 10      6     10 -0.79407316 0.5164849  0.19368859 0.5113013      FALSE
#> 11 11     14     16  1.32134359 0.5929126  2.13324117 0.7384993      FALSE
#> 12 12     10     15  0.19368859 0.5113013  1.68336335 0.6470375      FALSE
#> 13 13      7      7 -0.54647281 0.5071109 -0.54647281 0.5071109      FALSE
#> 14 14      0      2 -3.76951909 1.4711205 -2.05231802 0.6992678       TRUE
#> 15 15     17     16  2.76643368 0.9204042  2.13324117 0.7384993      FALSE
#> 16 16      7     13 -0.54647281 0.5071109  1.00745673 0.5585944      FALSE
#> 17 17      8     14 -0.30246523 0.5039273  1.32134359 0.5929126      FALSE
#> 18 18     16     16  2.13324117 0.7384993  2.13324117 0.7384993      FALSE
#> 19 19     12     17  0.72136345 0.5361040  2.76643368 0.9204042      FALSE
#> 20 20      7     15 -0.54647281 0.5071109  1.68336335 0.6470375      FALSE
#> 21 21     15     17  1.68336335 0.6470375  2.76643368 0.9204042      FALSE
#> 22 22     17     15  2.76643368 0.9204042  1.68336335 0.6470375      FALSE
#> 23 23      9     10 -0.05692244 0.5055699  0.19368859 0.5113013      FALSE
#> 24 24      1      1 -2.61813570 0.8735700 -2.61813570 0.8735700      FALSE
#> 25 25     11     17  0.45204624 0.5211334  2.76643368 0.9204042      FALSE
#> 26 26     12     14  0.72136345 0.5361040  1.32134359 0.5929126      FALSE
#> 27 27      6     13 -0.79407316 0.5164849  1.00745673 0.5585944      FALSE
#> 28 28      3      3 -1.65451471 0.6135234 -1.65451471 0.6135234      FALSE
#> 29 29      7     14 -0.54647281 0.5071109  1.32134359 0.5929126      FALSE
#> 30 30     13     15  1.00745673 0.5585944  1.68336335 0.6470375      FALSE
#> 31 31     16     18  2.13324117 0.7384993  4.00101566 1.5358175      FALSE
#> 32 32      9     10 -0.05692244 0.5055699  0.19368859 0.5113013      FALSE
#> 33 33     12     14  0.72136345 0.5361040  1.32134359 0.5929126      FALSE
#> 34 34      7     12 -0.54647281 0.5071109  0.72136345 0.5361040      FALSE
#> 35 35      3      2 -1.65451471 0.6135234 -2.05231802 0.6992678      FALSE
#> 36 36      8     14 -0.30246523 0.5039273  1.32134359 0.5929126      FALSE
#> 37 37      5     11 -1.05265787 0.5342416  0.45204624 0.5211334      FALSE
#> 38 38      8     10 -0.30246523 0.5039273  0.19368859 0.5113013      FALSE
#> 39 39     16     16  2.13324117 0.7384993  2.13324117 0.7384993      FALSE
#> 40 40     12     16  0.72136345 0.5361040  2.13324117 0.7384993      FALSE
#> 41 41     11     10  0.45204624 0.5211334  0.19368859 0.5113013      FALSE
#> 42 42      8      8 -0.30246523 0.5039273 -0.30246523 0.5039273      FALSE
#> 43 43     13     15  1.00745673 0.5585944  1.68336335 0.6470375      FALSE
#> 44 44     16     15  2.13324117 0.7384993  1.68336335 0.6470375      FALSE
#> 45 45      4      8 -1.33332113 0.5641476 -0.30246523 0.5039273      FALSE
#> 46 46      6      8 -0.79407316 0.5164849 -0.30246523 0.5039273      FALSE
#> 47 47     11     15  0.45204624 0.5211334  1.68336335 0.6470375      FALSE
#> 48 48     14     16  1.32134359 0.5929126  2.13324117 0.7384993      FALSE
#> 49 49     13     12  1.00745673 0.5585944  0.72136345 0.5361040      FALSE
#> 50 50     14     15  1.32134359 0.5929126  1.68336335 0.6470375      FALSE
#> 51 51     11     11  0.45204624 0.5211334  0.45204624 0.5211334      FALSE
#> 52 52      3     11 -1.65451471 0.6135234  0.45204624 0.5211334      FALSE
#> 53 53      7     16 -0.54647281 0.5071109  2.13324117 0.7384993      FALSE
#> 54 54      3     12 -1.65451471 0.6135234  0.72136345 0.5361040      FALSE
#> 55 55     17     17  2.76643368 0.9204042  2.76643368 0.9204042      FALSE
#> 56 56     18     17  4.00101566 1.5358175  2.76643368 0.9204042       TRUE
#> 57 57      6      9 -0.79407316 0.5164849 -0.05692244 0.5055699      FALSE
#> 58 58      7      8 -0.54647281 0.5071109 -0.30246523 0.5039273      FALSE
#> 59 59     13     14  1.00745673 0.5585944  1.32134359 0.5929126      FALSE
#> 60 60      7     11 -0.54647281 0.5071109  0.45204624 0.5211334      FALSE
#> 61 61     17     18  2.76643368 0.9204042  4.00101566 1.5358175      FALSE
#> 62 62     10     12  0.19368859 0.5113013  0.72136345 0.5361040      FALSE
#> 63 63     13     18  1.00745673 0.5585944  4.00101566 1.5358175      FALSE
#> 64 64      9     16 -0.05692244 0.5055699  2.13324117 0.7384993      FALSE
#> 65 65      1      4 -2.61813570 0.8735700 -1.33332113 0.5641476      FALSE
#> 66 66      7     16 -0.54647281 0.5071109  2.13324117 0.7384993      FALSE
#> 67 67      1      1 -2.61813570 0.8735700 -2.61813570 0.8735700      FALSE
#> 68 68     16     18  2.13324117 0.7384993  4.00101566 1.5358175      FALSE
#> 69 69     11     13  0.45204624 0.5211334  1.00745673 0.5585944      FALSE
#> 70 70     16     18  2.13324117 0.7384993  4.00101566 1.5358175      FALSE
#> 71 71     17     17  2.76643368 0.9204042  2.76643368 0.9204042      FALSE
#> 72 72      6      7 -0.79407316 0.5164849 -0.54647281 0.5071109      FALSE
#> 73 73     12     14  0.72136345 0.5361040  1.32134359 0.5929126      FALSE
#> 74 74      4      9 -1.33332113 0.5641476 -0.05692244 0.5055699      FALSE
#> 75 75      1      5 -2.61813570 0.8735700 -1.05265787 0.5342416      FALSE
#> 76 76     11     15  0.45204624 0.5211334  1.68336335 0.6470375      FALSE
#> 77 77      9     12 -0.05692244 0.5055699  0.72136345 0.5361040      FALSE
#> 78 78      9     12 -0.05692244 0.5055699  0.72136345 0.5361040      FALSE
#> 79 79     10     14  0.19368859 0.5113013  1.32134359 0.5929126      FALSE
#> 80 80      6      7 -0.79407316 0.5164849 -0.54647281 0.5071109      FALSE
#>    extreme_t2     change   se_diff        rci      p_value crit_lower
#> 1       FALSE  0.7501926 0.7344092  1.0214914 0.3078557590    -1.7412
#> 2       FALSE  0.7782859 0.7368910  1.0561750 0.2647959503    -1.7412
#> 3       FALSE  0.9877617 0.7267638  1.3591234 0.1576776451    -1.7412
#> 4       FALSE  2.0450702 1.0651532  1.9199775 0.0318105118    -1.7412
#> 5       FALSE  1.4896748 0.8246736  1.8063810 0.0428098244    -1.7412
#> 6       FALSE  1.2463465 0.7394885  1.6854171 0.0682457346    -1.7412
#> 7       FALSE  0.5999801 0.7993452  0.7505895 0.4055371539    -1.7412
#> 8       FALSE -0.6759066 0.8548013 -0.7907178 0.3848509468    -1.7412
#> 9       FALSE  0.5999801 0.7993452  0.7505895 0.4055371539    -1.7412
#> 10      FALSE  0.9877617 0.7267638  1.3591234 0.1576776451    -1.7412
#> 11      FALSE  0.8118976 0.9470620  0.8572803 0.3611024311    -1.7412
#> 12      FALSE  1.4896748 0.8246736  1.8063810 0.0428098244    -1.7412
#> 13      FALSE  0.0000000 0.7171631  0.0000000 1.0000000000    -1.7412
#> 14      FALSE  1.7172011 1.6288557  1.0542377 0.2693581651    -1.7412
#> 15      FALSE -0.6331925 1.1800530 -0.5365797 0.5769014437    -1.7412
#> 16      FALSE  1.5539295 0.7544463  2.0596955 0.0205612149    -1.7412
#> 17      FALSE  1.6238088 0.7781311  2.0868061 0.0177488907    -1.7412
#> 18      FALSE  0.0000000 1.0443957  0.0000000 1.0000000000    -1.7412
#> 19      FALSE  2.0450702 1.0651532  1.9199775 0.0318105118    -1.7412
#> 20      FALSE  2.2298362 0.8220821  2.7124251 0.0019373789    -1.7412
#> 21      FALSE  1.0830703 1.1250785  0.9626621 0.3381663646    -1.7412
#> 22      FALSE -1.0830703 1.1250785 -0.9626621 0.3381663646    -1.7412
#> 23      FALSE  0.2506110 0.7190480  0.3485317 0.7727642022    -1.7412
#> 24      FALSE  0.0000000 1.2354146  0.0000000 1.0000000000    -1.7412
#> 25      FALSE  2.3143874 1.0576975  2.1881373 0.0108743204    -1.7412
#> 26      FALSE  0.5999801 0.7993452  0.7505895 0.4055371539    -1.7412
#> 27      FALSE  1.8015299 0.7607788  2.3680076 0.0069370664    -1.7412
#> 28      FALSE  0.0000000 0.8676531  0.0000000 1.0000000000    -1.7412
#> 29      FALSE  1.8678164 0.7801966  2.3940329 0.0060621211    -1.7412
#> 30      FALSE  0.6759066 0.8548013  0.7907178 0.3848509468    -1.7412
#> 31       TRUE  1.8677745 1.7041469  1.0960173 0.2341728642    -1.7412
#> 32      FALSE  0.2506110 0.7190480  0.3485317 0.7727642022    -1.7412
#> 33      FALSE  0.5999801 0.7993452  0.7505895 0.4055371539    -1.7412
#> 34      FALSE  1.2678363 0.7379491  1.7180538 0.0593712893    -1.7412
#> 35      FALSE -0.3978033 0.9302615 -0.4276252 0.6182738579    -1.7412
#> 36      FALSE  1.6238088 0.7781311  2.0868061 0.0177488907    -1.7412
#> 37      FALSE  1.5047041 0.7463204  2.0161636 0.0266858321    -1.7412
#> 38      FALSE  0.4961538 0.7178940  0.6911241 0.4925317168    -1.7412
#> 39      FALSE  0.0000000 1.0443957  0.0000000 1.0000000000    -1.7412
#> 40      FALSE  1.4118777 0.9125725  1.5471403 0.0863071058    -1.7412
#> 41      FALSE -0.2583577 0.7300747 -0.3538784 0.7506405850    -1.7412
#> 42      FALSE  0.0000000 0.7126608  0.0000000 1.0000000000    -1.7412
#> 43      FALSE  0.6759066 0.8548013  0.7907178 0.3848509468    -1.7412
#> 44      FALSE -0.4498778 0.9818547 -0.4581918 0.6089619399    -1.7412
#> 45      FALSE  1.0308559 0.7564425  1.3627684 0.1497406412    -1.7412
#> 46      FALSE  0.4916079 0.7215950  0.6812796 0.5455909006    -1.7412
#> 47      FALSE  1.2313171 0.8308054  1.4820764 0.0989938129    -1.7412
#> 48      FALSE  0.8118976 0.9470620  0.8572803 0.3611024311    -1.7412
#> 49      FALSE -0.2860933 0.7742320 -0.3695188 0.6975189051    -1.7412
#> 50      FALSE  0.3620198 0.8776120  0.4125055 0.6419598775    -1.7412
#> 51      FALSE  0.0000000 0.7369940  0.0000000 1.0000000000    -1.7412
#> 52      FALSE  2.1065610 0.8049789  2.6169145 0.0032497969    -1.7412
#> 53      FALSE  2.6797140 0.8958474  2.9912616 0.0005624648    -1.7412
#> 54      FALSE  2.3758782 0.8147505  2.9160805 0.0008124492    -1.7412
#> 55      FALSE  0.0000000 1.3016482  0.0000000 1.0000000000    -1.7412
#> 56      FALSE -1.2345820 1.7904970 -0.6895192 0.5097806387    -1.7412
#> 57      FALSE  0.7371507 0.7227431  1.0199346 0.3190425598    -1.7412
#> 58      FALSE  0.2440076 0.7149155  0.3413097 0.8304480970    -1.7412
#> 59      FALSE  0.3138869 0.8145999  0.3853264 0.6736453972    -1.7412
#> 60      FALSE  0.9985191 0.7271461  1.3732027 0.1453659146    -1.7412
#> 61       TRUE  1.2345820 1.7904970  0.6895192 0.5097806387    -1.7412
#> 62      FALSE  0.5276749 0.7408350  0.7122704 0.4515342791    -1.7412
#> 63       TRUE  2.9935589 1.6342470  1.8317665 0.0376226486    -1.7412
#> 64      FALSE  2.1901636 0.8949760  2.4471757 0.0039372539    -1.7412
#> 65      FALSE  1.2848146 1.0398976  1.2355202 0.1793012937    -1.7412
#> 66      FALSE  2.6797140 0.8958474  2.9912616 0.0005624648    -1.7412
#> 67      FALSE  0.0000000 1.2354146  0.0000000 1.0000000000    -1.7412
#> 68       TRUE  1.8677745 1.7041469  1.0960173 0.2341728642    -1.7412
#> 69      FALSE  0.5554105 0.7639423  0.7270320 0.4312855447    -1.7412
#> 70       TRUE  1.8677745 1.7041469  1.0960173 0.2341728642    -1.7412
#> 71      FALSE  0.0000000 1.3016482  0.0000000 1.0000000000    -1.7412
#> 72      FALSE  0.2476003 0.7238218  0.3420736 0.8125742141    -1.7412
#> 73      FALSE  0.5999801 0.7993452  0.7505895 0.4055371539    -1.7412
#> 74      FALSE  1.2763987 0.7575378  1.6849307 0.0716830198    -1.7412
#> 75      FALSE  1.5654778 1.0239818  1.5288141 0.0898693832    -1.7412
#> 76      FALSE  1.2313171 0.8308054  1.4820764 0.0989938129    -1.7412
#> 77      FALSE  0.7782859 0.7368910  1.0561750 0.2647959503    -1.7412
#> 78      FALSE  0.7782859 0.7368910  1.0561750 0.2647959503    -1.7412
#> 79      FALSE  1.1276550 0.7829268  1.4403070 0.1103056059    -1.7412
#> 80      FALSE  0.2476003 0.7238218  0.3420736 0.8125742141    -1.7412
#>    crit_upper  change_class retest_sd_tip
#> 1    1.743296 none detected            NA
#> 2    1.743296 none detected            NA
#> 3    1.743296 none detected            NA
#> 4    1.743296      increase     0.3475814
#> 5    1.743296      increase     0.1582903
#> 6    1.743296 none detected            NA
#> 7    1.743296 none detected            NA
#> 8    1.743296 none detected            NA
#> 9    1.743296 none detected            NA
#> 10   1.743296 none detected            NA
#> 11   1.743296 none detected            NA
#> 12   1.743296      increase     0.1582903
#> 13   1.743296 none detected            NA
#> 14   1.743296 none detected            NA
#> 15   1.743296 none detected            NA
#> 16   1.743296      increase     0.3356781
#> 17   1.743296      increase     0.3620277
#> 18   1.743296 none detected            NA
#> 19   1.743296      increase     0.3475814
#> 20   1.743296      increase     0.6929135
#> 21   1.743296 none detected            NA
#> 22   1.743296 none detected            NA
#> 23   1.743296 none detected            NA
#> 24   1.743296 none detected            NA
#> 25   1.743296      increase     0.5673533
#> 26   1.743296 none detected            NA
#> 27   1.743296      increase     0.4945406
#> 28   1.743296 none detected            NA
#> 29   1.743296      increase     0.5192552
#> 30   1.743296 none detected            NA
#> 31   1.743296 none detected            NA
#> 32   1.743296 none detected            NA
#> 33   1.743296 none detected            NA
#> 34   1.743296 none detected            NA
#> 35   1.743296 none detected            NA
#> 36   1.743296      increase     0.3620277
#> 37   1.743296      increase     0.3066043
#> 38   1.743296 none detected            NA
#> 39   1.743296 none detected            NA
#> 40   1.743296 none detected            NA
#> 41   1.743296 none detected            NA
#> 42   1.743296 none detected            NA
#> 43   1.743296 none detected            NA
#> 44   1.743296 none detected            NA
#> 45   1.743296 none detected            NA
#> 46   1.743296 none detected            NA
#> 47   1.743296 none detected            NA
#> 48   1.743296 none detected            NA
#> 49   1.743296 none detected            NA
#> 50   1.743296 none detected            NA
#> 51   1.743296 none detected            NA
#> 52   1.743296      increase     0.6372548
#> 53   1.743296      increase     0.8832610
#> 54   1.743296      increase     0.7725234
#> 55   1.743296 none detected            NA
#> 56   1.743296 none detected            NA
#> 57   1.743296 none detected            NA
#> 58   1.743296 none detected            NA
#> 59   1.743296 none detected            NA
#> 60   1.743296 none detected            NA
#> 61   1.743296 none detected            NA
#> 62   1.743296 none detected            NA
#> 63   1.743296      increase     0.3727979
#> 64   1.743296      increase     0.6234564
#> 65   1.743296 none detected            NA
#> 66   1.743296      increase     0.8832610
#> 67   1.743296 none detected            NA
#> 68   1.743296 none detected            NA
#> 69   1.743296 none detected            NA
#> 70   1.743296 none detected            NA
#> 71   1.743296 none detected            NA
#> 72   1.743296 none detected            NA
#> 73   1.743296 none detected            NA
#> 74   1.743296 none detected            NA
#> 75   1.743296 none detected            NA
#> 76   1.743296 none detected            NA
#> 77   1.743296 none detected            NA
#> 78   1.743296 none detected            NA
#> 79   1.743296 none detected            NA
#> 80   1.743296 none detected            NA
# }
```
