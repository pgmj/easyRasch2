# easyRasch2 1.5.0
## Submission

This release adds six functions. `RMitemCatFit()` and `RMitemCatFitPlot()`
test and show whether each item's response categories work as the partial
credit model predicts. `RMitemSX2()` gives S-X2 item fit with
simulation-based p-values. `RMdifAnchor()` gives anchored Wald tests of DIF,
and `RMdifImpact()` estimates the practical size of DIF.
`RMlocdepGammaSlope()` is marked experimental in its help page and output.

It also fixes bootstrap p-values that were too small when simulated values
were missing, and makes the simulation cutoff functions stop with an error
instead of returning cutoffs from a few successful simulations. Details are
in NEWS.md.

Some changes alter documented output. Among them, the flag column is now
named `Flagged` in all functions, `RMdifLR()` reports only Andersen's LR
test, and `RMpersonChange()`, `RMitemInfitMI()` and `RMdifTree()` have new
defaults. Every change that alters results is marked in bold in NEWS.md,
and the minor version is bumped for this reason.

There are no CRAN reverse dependencies.

## Test environments

* Local: macOS v26.7.3, R v4.6.2
* GitHub Actions (R CMD check): macos-latest, windows-latest, ubuntu-latest
* check_win_devel()

## R CMD check results

0 errors | 0 warnings | 1 note

* Number of updates in past 6 months: 7

  I am aware that this package has had frequent updates. It is ten weeks
  since 1.4.0.

* Possibly invalid URL: https://pgmj.github.io/easyRasch2/articles/dif.html

  This is the new DIF article. The package website builds the release
  version only for release versions, so this URL will work once 1.5.0 is
  accepted and published. Until then the article is available at
  https://pgmj.github.io/easyRasch2/dev/articles/dif.html
