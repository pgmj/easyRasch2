# Random number generation and reproducibility in easyRasch2

The functions that simulate, bootstrap or resample take a `seed`
argument, and most also take `parallel`. This topic describes what
`seed` guarantees, what the default `seed = NULL` inherits from the
calling session, what a call does to that session's random number
generator, and the one situation in which the package overrides a
deliberate choice of generator.

## How seeding works

A single call proceeds in three steps.

1.  `set.seed(seed)` is applied once in the calling session.

2.  A vector of per-iteration seeds is drawn from that stream, one per
    Monte Carlo iteration, bootstrap replicate or respondent.

3.  Each iteration seeds itself from its own value before drawing
    anything.

Because each iteration carries its own seed, iterations are independent
of the order in which they finish. This is what makes `parallel = TRUE`
and `parallel = FALSE` return **identical** results for the same `seed`,
rather than merely equivalent ones, and what makes a result independent
of `n_cores`.

## The default `seed = NULL` inherits the session's stream

`seed` defaults to `NULL` everywhere, and a `NULL` seed sets nothing.
Step 2 above then draws the per-iteration seeds from whatever stream the
session is already on, so a
[`set.seed()`](https://rdrr.io/r/base/Random.html) earlier in the script
reproduces the call just as passing `seed` does. One
[`set.seed()`](https://rdrr.io/r/base/Random.html) at the top of an
analysis therefore covers every function listed below, and there is no
need to give each call a seed of its own.

The two routes differ in what they are robust to. An explicit `seed`
pins one call whatever runs before it. A session-level
[`set.seed()`](https://rdrr.io/r/base/Random.html) pins the script as a
sequence, so inserting, removing or reordering an earlier call that
draws random numbers changes every result after it. Use an explicit
`seed` where a single result has to be reproducible on its own, such as
a published cutoff.

## The generator is pinned inside iterations

Parallel iterations run in `mirai` daemons, and a daemon starts under
`RNGkind("L'Ecuyer-CMRG")` while an ordinary R session uses the
`"Mersenne-Twister"` default. Seeding alone is therefore not enough: the
same integer seed produces a different stream in a daemon than in the
calling session. Each iteration consequently pins the generator as well
as the seed, with the equivalent of

    set.seed(seed, kind = "Mersenne-Twister",
             normal.kind = "Inversion", sample.kind = "Rejection")

which are R's defaults since 3.6.0.

Two consequences worth knowing:

- If you have deliberately selected a non-default generator with
  [`RNGkind()`](https://rdrr.io/r/base/Random.html), the simulation
  inside these functions still uses the defaults above. Your choice is
  not honoured there.

- After such a call the session is left on the default generator. Wrap
  the call in
  [`withr::with_preserve_seed()`](https://withr.r-lib.org/reference/with_seed.html)
  or save and restore [`RNGkind()`](https://rdrr.io/r/base/Random.html)
  yourself if you need your setting back.

This is a deliberate trade. Pinning the generator is what allows the
parallel and sequential paths to agree exactly, and a non-default
generator is an unusual thing to want inside a bootstrap whose purpose
is to be reproducible.

## The session's random state is advanced

These functions consume random numbers from the calling session and do
not restore `.Random.seed` afterwards, so code that runs after a call
will not see the stream it would have seen without one. Use
[`withr::with_preserve_seed()`](https://withr.r-lib.org/reference/with_seed.html)
if that matters.

## Which results can change with the seed

A bootstrap p-value is the share of `B` simulated datasets with a
statistic at least as extreme as the observed one, so it is subject to
Monte Carlo error. Given the data, the number of such datasets is
binomial (Dufour, 2006, Section 3), so the p-value has a standard error
of about `sqrt(p * (1 - p) / B)`. A p-value from a single run typically
differs by about that amount from the value an unlimited number of
iterations would give. A flag can therefore change with the seed only
when the observed p-value lies within about two of its own standard
errors of the alpha level. A p-value at the floor `1 / (B + 1)`, or far
above alpha, is very unlikely to give a different decision under another
seed. More iterations narrow the range of p-values in which a decision
can change. At alpha = .05:

|  |  |  |
|----|----|----|
| Iterations | Standard error at p = .05 | Observed p-values whose flag can change |
| 100 | .022 | about .021 to .113 |
| 400 | .011 | about .032 to .077 |
| 1000 | .007 | about .038 to .066 |
| 2000 | .005 | about .041 to .061 |

The ranges are not symmetric around .05 because the standard error grows
with p.

The flag is on the corrected p-value (the uncorrected one under
`correction = "none"`). The table holds for uncorrected p-values and,
approximately, for Westfall-Young adjusted p-values
(`correction = "fwer"`), which are also shares of the simulated datasets
(of the maximum statistic). It does not hold for the false discovery
rate corrections (`"fdr_bh"`, `"fdr_by"`). Their adjusted p-values
combine the Monte Carlo p-values of all comparisons, so a flag can
change with the seed even when the p-value is not close to alpha, and
they need far more iterations to flag anything at all.

The equal-tailed p-values of
[`RMitemRestscoreBoot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscoreBoot.md)
and
[`RMitemRestscoreCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscoreCutoff.md)
are twice the smaller tail share. Their floor is `2 / (B + 1)` and their
standard error about 1.4 times the one above, so the range is wider:
about .027 to .092 at 400 iterations and .034 to .074 at 1000.

The more items a scale has, the more likely it is that at least one of
them has a p-value in this range. In the conditional infit simulations
of Johansson (2026), flags on the Westfall-Young p-value changed with
the seed for 0.2% of items at 400 iterations when the data fitted the
model. At the paper's anchored level of misfit, 3.3% of items had a flag
that changed with the seed at 400 iterations and 1.0% at 2000, and two
analysts using different seeds disagreed about at least one item in 23%
of datasets at 100 iterations, 10% at 400, 6% at 1000 and 4% at 2000.
These rates were estimated from 25 seeds per dataset, so they are lower
bounds, and they depend on how many items have a p-value near the alpha
level: a scale with several such items will see more disagreement. This
is why 400 iterations is the recommended minimum and 1000 to 2000 is
advised for a final analysis.

## Functions this applies to

[`RMdifGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaCutoff.md),
[`RMdimCFACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFACutoff.md),
[`RMdimMartinLof()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLof.md),
[`RMdimResidualPCACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimResidualPCACutoff.md),
[`RMitemCatFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatFit.md),
[`RMitemCatFitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatFitPlot.md),
[`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md),
[`RMitemInfitCutoffMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoffMI.md),
[`RMitemRestscoreBoot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscoreBoot.md),
[`RMitemRestscoreCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscoreCutoff.md),
[`RMitemSX2()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemSX2.md),
[`RMlocdepGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaCutoff.md),
[`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md),
[`RMpersonChange()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonChange.md)
(with `critical = "simulate"`),
[`RMpersonFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonFit.md),
[`RMreliability()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliability.md),
[`RMreliabilityCurve()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliabilityCurve.md)
and
[`RMretestSD()`](https://pgmj.github.io/easyRasch2/dev/reference/RMretestSD.md).

Functions that involve no simulation take no `seed` and are unaffected.

[`RMdifAnchor()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifAnchor.md)
is the one exception to the default. Its random draws only break ties in
the anchor search and approximate the single-step correction, so a test
result should not change from one call to the next. It therefore
defaults to a fixed `seed = 20260113`, pins the generator to the
defaults above, and restores both the caller's `.Random.seed` and
[`RNGkind()`](https://rdrr.io/r/base/Random.html) on exit. `seed = NULL`
uses the session's stream instead, as elsewhere.

[`RMUreliability()`](https://pgmj.github.io/easyRasch2/dev/reference/RMUreliability.md)
is the one resampling function without a `seed`. It splits the draw
columns at random, and reproduces from the session's stream in the way
described above.
[`RMreliability()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliability.md)
calls it unseeded on purpose, so that each of the `rmu_iter` repetitions
it averages uses a different split.

## A note on other sources of non-determinism

A reproducible `seed` does not make every downstream number identical
across machines. Model fitting can converge to marginally different
optima under different BLAS implementations, and `mirt`-based routines
advance their own internal state. Where a function needs to defend
against that it re-seeds explicitly, as the plausible-value block in
[`RMreliability()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliability.md)
does.

## References

Dufour, J.-M. (2006). Monte Carlo tests with nuisance parameters: A
general approach to finite-sample inference and nonstandard asymptotics.
*Journal of Econometrics, 133*(2), 443–477.
[doi:10.1016/j.jeconom.2005.06.007](https://doi.org/10.1016/j.jeconom.2005.06.007)

Johansson, M. (2026). Simulation-based cutoffs for conditional item fit
in Rasch models: Iterations, multiplicity correction, and decision
stability. *PsyArXiv*.
[doi:10.31234/osf.io/7pqz4_v2](https://doi.org/10.31234/osf.io/7pqz4_v2)

## See also

[`set.seed()`](https://rdrr.io/r/base/Random.html),
[`withr::with_preserve_seed()`](https://withr.r-lib.org/reference/with_seed.html)
