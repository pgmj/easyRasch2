# Package index

## Item Fit

Conditional item fit statistics with simulation-based cutoffs

- [`RMitemInfit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMiteminfit.md)
  : Conditional item infit MSQ
- [`RMitemInfitCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoff.md)
  : Simulation-based infit MSQ cutoffs
- [`RMitemInfitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitPlot.md)
  [`RMitemInfitCutoffPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitPlot.md)
  : Plot the simulated infit and outfit MSQ values
- [`RMitemInfitMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitMI.md)
  : Conditional item infit MSQ for multiply imputed data
- [`RMitemInfitCutoffMI()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemInfitCutoffMI.md)
  : Simulation-based infit MSQ null for multiply imputed data
- [`RMitemSX2()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemSX2.md)
  : S-X2 item fit given the total score
- [`RMitemICCPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemICCPlot.md)
  : Conditional item characteristic curves
- [`RMitemCatProb()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatProb.md)
  : Item category probability curves
- [`RMitemCatFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatFit.md)
  : Category fit test given the total score
- [`RMitemCatFitPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatFitPlot.md)
  : Category functioning given the total score

## Item Restscore

Item-restscore correlation analysis

- [`RMitemRestscore()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemrestscore.md)
  : Item-restscore association
- [`RMitemRestscoreCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscoreCutoff.md)
  : Simulation-based item-restscore cutoffs
- [`RMitemRestscorePlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscorePlot.md)
  : Plot the simulated item-restscore differences
- [`RMitemRestscoreBoot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemRestscoreBoot.md)
  : Bootstrap flag rates of the asymptotic item-restscore test

## Local Dependence (LD)

Q3 residual correlations & partial gammal LD with simulation-based
cutoffs

- [`RMlocdepQ3()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3.md)
  : Yen's Q3 residual correlations
- [`RMlocdepQ3Cutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3cutoff.md)
  : Simulation-based Q3 cutoffs
- [`RMlocdepQ3Plot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepQ3plot.md)
  : Plot the simulated Q3 residual correlations
- [`RMlocdepGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md)
  [`print(`*`<RMlocdepGamma>`*`)`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md)
  [`knit_print(`*`<RMlocdepGamma>`*`)`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGamma.md)
  : Partial gamma local dependence
- [`RMlocdepGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaCutoff.md)
  : Simulation-based partial gamma local dependence cutoffs
- [`RMlocdepGammaPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaPlot.md)
  : Plot the simulated partial gamma local dependence values
- [`RMlocdepGammaSlope()`](https://pgmj.github.io/easyRasch2/dev/reference/RMlocdepGammaSlope.md)
  : Does local dependence vary across the score range? (experimental)

## Differential Item Functioning (DIF)

DIF assessment functions

- [`RMdifLR()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifLR.md)
  : DIF analysis via Andersen's likelihood-ratio test
- [`RMdifAnchor()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifAnchor.md)
  : Anchored DIF tests for items and thresholds (two groups)
- [`RMdifImpact()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifImpact.md)
  : Practical impact of DIF on group comparisons and person scores
- [`RMdifTree()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifTree.md)
  : Tree-based DIF analysis with effect-size classification
- [`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md)
  : Partial gamma DIF
- [`RMdifGammaCutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaCutoff.md)
  : Simulation-based partial gamma DIF cutoffs
- [`RMdifGammaPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGammaPlot.md)
  : Plot the simulated partial gamma DIF values

## Global tests of model fit

PCA of residuals, and more to come

- [`RMdimCFACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFACutoff.md)
  : Simulated reference for one-factor CFA fit and loadings
- [`RMdimCFA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFA.md)
  : One-factor CFA fit and loadings against a simulated reference
- [`RMdimCFAPlot()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimCFAPlot.md)
  : Plot one-factor CFA fit and loadings against the simulations
- [`RMdimResidualPCA()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimResidualPCA.md)
  : PCA of standardized Rasch residuals
- [`RMdimResidualPCACutoff()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimResidualPCACutoff.md)
  : Simulation-based bound for the first-contrast eigenvalue
- [`RMdimMartinLof()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLof.md)
  : Martin-Löf test of unidimensionality
- [`RMdimMartinLofResiduals()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdimMartinLofResiduals.md)
  : Residuals of the joint subscore table for the Martin-Löf test

## Item & person parameters

Item difficulty/threshold and person-location estimation

- [`RMitemParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemParameters.md)
  : Item parameters for a Rasch or partial credit model
- [`RMpersonParameters()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonParameters.md)
  : Person locations for a Rasch or partial credit model

## Person fit

Per-respondent fit statistics with resampling-based p-values

- [`RMpersonFit()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonFit.md)
  : Person fit for a Rasch or partial credit model

## Individual change

Single-subject change across two occasions

- [`RMpersonChange()`](https://pgmj.github.io/easyRasch2/dev/reference/RMpersonChange.md)
  : Single-subject change between two occasions
- [`RMretestSD()`](https://pgmj.github.io/easyRasch2/dev/reference/RMretestSD.md)
  : Occasion-to-occasion SD from a test-retest study

## Descriptive functions

Targeting and other plots/tables

- [`RMplotTile()`](https://pgmj.github.io/easyRasch2/dev/reference/RMplotTile.md)
  : Tile plot of item response distributions
- [`RMplotStackedbar()`](https://pgmj.github.io/easyRasch2/dev/reference/RMplotStackedbar.md)
  : Stacked bar chart of item response distributions
- [`RMplotBar()`](https://pgmj.github.io/easyRasch2/dev/reference/RMplotBar.md)
  : Bar chart of item response distributions
- [`RMtargeting()`](https://pgmj.github.io/easyRasch2/dev/reference/RMtargeting.md)
  : Person-item targeting plot (Wright map)
- [`RMitemHierarchy()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemHierarchy.md)
  : Item and threshold hierarchy plot
- [`RMscoreSE()`](https://pgmj.github.io/easyRasch2/dev/reference/RMscoreSE.md)
  : Raw score to logit score table
- [`RMreliability()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliability.md)
  : Reliability coefficients for a Rasch model
- [`RMreliabilityCurve()`](https://pgmj.github.io/easyRasch2/dev/reference/RMreliabilityCurve.md)
  : Conditional measurement precision across the latent scale
- [`RMUreliability()`](https://pgmj.github.io/easyRasch2/dev/reference/RMUreliability.md)
  : Relative measurement uncertainty (RMU)

## Datasets

Package builtin data

- [`phq9`](https://pgmj.github.io/easyRasch2/dev/reference/phq9.md) :
  PHQ-9 depression screener (NHANES subsample)
