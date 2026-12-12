# Code review: @examplesIf conversion (uncommitted)

Run 2026-12-11, `/code-review medium`, on the uncommitted diff (62 files, 1.4.0.9017 -> 1.4.0.9018). The diff touches roxygen examples only: inline `if (requireNamespace(...)) { ... }` guards become `@examplesIf` blocks, some split per optional package, plus the regenerated `man/*.Rd`. No function code changed.

Checked: each `@examplesIf` condition against the `requireNamespace()` calls inside the functions its block runs; objects reused across blocks (`sim`, `items`, `raw_df`, `cutoff_res`, `dat`, `sim_data`) are always created under a guard at least as strict (`withAutoprint` evaluates in the calling environment, so they carry over); regenerated `.Rd` match the sources (44 `@examplesIf` tags).

## Findings

| # | Where | Finding | Status | Reaches users? |
|---|---|---|---|---|
| EX1 | cfa_cutoff.R:122, 1091 | The second `RMdimCFACutoff()` example block and the `RMdimCFAPlot()` block guard on lavaan + ggplot2 only, but `RMdimCFAPlot()` stops without ggdist (cfa_cutoff.R:1112). With lavaan and ggplot2 but no ggdist, `--run-donttest` / `example()` errors. Pre-existing: the old inline guard had the same gap | fixed | check environments without ggdist |

## Status

Fixed 2026-12-11 (uncommitted): both guards add `&& requireNamespace("ggdist", quietly = TRUE)`, matching the other `*Plot` examples. `roxygen2::roxygenise()` rewrote only `RMdimCFACutoff.Rd` and `RMdimCFAPlot.Rd`; `tools::checkRd()` clean on both.
