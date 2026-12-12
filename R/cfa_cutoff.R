#' Simulated reference for one-factor CFA fit and loadings
#'
#' Simulates datasets from the Rasch or partial credit model fitted to your
#' data, fits a one-factor CFA for ordinal items to each with
#' `lavaan::cfa()` (Rosseel, 2012), and records the fit indices (CFI,
#' RMSEA, SRMR) and the standardized loading of each item. The simulated
#' data are unidimensional by construction, so the result shows what a
#' unidimensional scale gives at this sample size and with these items.
#' Pass it to [RMdimCFA()] for the tables and to [RMdimCFAPlot()] for the
#' figures.
#'
#' @param data A data.frame or matrix of item responses, items scored from
#'   0. One column per item, one row per person. Only complete cases are
#'   used. At least 4 items: with 3, the one-factor model has no degrees of
#'   freedom and the fit indices are perfect by construction.
#' @param iterations Integer. Number of simulated datasets. Default `250`.
#'   For p-values in [RMdimCFA()], use at least 1000.
#' @param percentile Numeric in (50, 100). How strict the cutoffs are.
#'   Default `99`. The fit indices get a one-sided cutoff in the
#'   unfavourable direction (CFI from below, RMSEA and SRMR from above).
#'   The loadings get a two-sided central interval covering `percentile`%
#'   of the simulated values, so an item is flagged when its observed
#'   loading falls in the outer `100 - percentile`%, split between the two
#'   tails.
#' @param output Character. Only `"list"` (default) is supported, and the
#'   function always returns the simulations. `"kable"` gives an error that
#'   points to [RMdimCFA()], where the tables now come from.
#' @param parallel Logical. Run the simulations in parallel via \pkg{mirai}
#'   when it is installed. Default `TRUE`.
#' @param n_cores Integer or `NULL`. Number of parallel workers. When
#'   `NULL`, `getOption("mc.cores")` is used. If that is unset too, a
#'   warning is given and the simulations run sequentially.
#' @param verbose Logical. Show a progress bar. Default `FALSE`.
#' @param seed Integer or `NULL`. Random seed for reproducibility. See
#'   [easyRasch2-reproducibility] for what this guarantees and how it
#'   interacts with `parallel`.
#' @param estimator Character. The lavaan estimator: `"WLSMV"` (default),
#'   `"ULSMV"`, `"WLSM"`, `"ULSM"`, `"WLSMVS"` or `"ULSMVS"`. CFI and RMSEA
#'   are always the scaled versions, so only estimators with a scaled test
#'   statistic are accepted.
#'
#' @return A list with:
#' \describe{
#'   \item{`simulated`}{data.frame with one row per simulated dataset and
#'     the columns `iteration`, `cfi`, `rmsea` and `srmr`.}
#'   \item{`simulated_loadings`}{data.frame with one row per simulated
#'     dataset, an `iteration` column and one column per item with its
#'     standardized loading.}
#'   \item{`percentile`}{The strictness setting.}
#'   \item{`cutoffs`}{Named numeric vector (`cfi`, `rmsea`, `srmr`) of the
#'     one-sided cutoffs.}
#'   \item{`loading_cutoffs`}{data.frame with `Item`, `low` and `high`, the
#'     two-sided interval of the loadings per item.}
#'   \item{`actual_iterations`}{Number of simulated datasets that could be
#'     used.}
#'   \item{`sample_n`}{Number of complete cases used.}
#'   \item{`sample_n_total`}{Number of respondents in `data`, before the
#'     complete-case filter.}
#'   \item{`sample_has_na`}{Logical. Whether `data` contained missing
#'     values.}
#'   \item{`n_items`}{Number of items.}
#'   \item{`item_names`}{Item names.}
#'   \item{`is_polytomous`}{Logical. Whether a PCM (rather than the Rasch
#'     model) generated the data.}
#'   \item{`estimator`}{The lavaan estimator.}
#' }
#'
#' @details
#' \strong{Generating model.} Each dataset is simulated from the partial
#' credit model (or Rasch model, for dichotomous items) fitted to the
#' observed data, with person locations drawn with replacement from the
#' estimated ones. The simulated data therefore satisfy unidimensionality.
#'
#' \strong{Estimation model.} Each simulated dataset is fitted with a
#' one-factor model with all items as ordinal indicators
#' (`F1 =~ I1 + I2 + ...`), by `WLSMV` unless `estimator` says otherwise.
#' CFI and RMSEA are the scaled versions (`cfi.scaled`, `rmsea.scaled`) for
#' the observed and the simulated data alike. SRMR is used as it is. A
#' simulated dataset for which lavaan cannot compute a scaled index gets
#' `NA` for it and is left out of that index's cutoff and p-value, with a
#' message giving the count. The standardized loadings are `est.std` of
#' the `=~` paths from `lavaan::standardizedSolution()`.
#'
#' \strong{Why simulate.} Data that are unidimensional under the partial
#' credit model will usually not give CFA fit indices at their ideal
#' values (CFI = 1, RMSEA = 0), nor equal loadings for all items. The PCM
#' is a logistic model, while WLSMV fits a probit model to the polychoric
#' correlations, and finite samples add sampling variability. The
#' simulations capture both, which gives a better reference than fixed
#' cutoffs derived for continuous data and ML estimation.
#'
#' \strong{Datasets that fail.} Some simulated datasets make the estimation
#' fail (a polychoric matrix that is not positive definite, thresholds on
#' the boundary, empty categories). They are left out, and
#' `actual_iterations` gives the number that remained, and [RMdimCFA()]
#' reports how many were left out in its caption. A category used only by
#' respondents with a zero or perfect total score stops the function before
#' it simulates, since CML cannot estimate its threshold.
#'
#' @references
#' Rosseel, Y. (2012). lavaan: An R Package for Structural Equation
#' Modeling. \emph{Journal of Statistical Software, 48}(2), 1-36.
#' \doi{10.18637/jss.v048.i02}
#'
#' @seealso [RMdimCFA()] for the tables, [RMdimCFAPlot()] for the figures,
#'   [RMdimResidualPCA()] and [RMdimMartinLof()] for other checks of
#'   unidimensionality.
#'
#' @examplesIf requireNamespace("lavaan", quietly = TRUE)
#' \donttest{
#' data(phq9)
#' items <- phq9[1:300, 1:5]  # 300 respondents, PHQ-9 items q1-q5 (0-3)
#'
#' # Few iterations for a fast example. Use 250 or more in real analyses.
#' sim <- RMdimCFACutoff(items, iterations = 50,
#'                       parallel = FALSE, seed = 1)
#'
#' # Observed-vs-expected tables
#' RMdimCFA(items, cutoff = sim)
#' }
#'
#' @examplesIf requireNamespace("lavaan", quietly = TRUE) && requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("ggdist", quietly = TRUE)
#' \donttest{
#' plots <- RMdimCFAPlot(sim, data = items)
#' plots$loadings
#' plots$fit
#' }
#'
#' @export
RMdimCFACutoff <- function(
  data,
  iterations = 250L,
  percentile = 99,
  output = c("list", "kable"),
  parallel = TRUE,
  n_cores = NULL,
  verbose = FALSE,
  seed = NULL,
  estimator = "WLSMV"
) {
  .check_iterations(iterations)
  output <- match.arg(output)
  if (output == "kable") {
    stop(
      "RMdimCFACutoff() now returns the simulation object only (a list).\n",
      "Use RMdimCFA(data, cutoff = <this object>) for the fit and loadings ",
      "tables, and RMdimCFAPlot(<this object>, data) for the figures.",
      call. = FALSE
    )
  }

  if (!requireNamespace("lavaan", quietly = TRUE)) {
    stop(
      "Package 'lavaan' is required for RMdimCFACutoff(). ",
      "Install with: install.packages(\"lavaan\")",
      call. = FALSE
    )
  }

  if (
    !is.numeric(percentile) ||
      length(percentile) != 1L ||
      !is.finite(percentile) ||
      percentile <= 50 ||
      percentile >= 100
  ) {
    stop(
      "`percentile` must be a single numeric in (50, 100). ",
      "Common choices: 95, 99, 99.5.",
      call. = FALSE
    )
  }

  estimator <- toupper(estimator[1L])
  scaled_estimators <- .cfa_scaled_estimators
  if (estimator %in% c("ML", "MLR", "MLM", "MLF")) {
    stop(
      "`estimator = \"",
      estimator,
      "\"` is not appropriate for ",
      "ordinal-CFA. Use a limited-information estimator such as ",
      "\"WLSMV\" or \"ULSMV\".",
      call. = FALSE
    )
  }
  if (!estimator %in% scaled_estimators) {
    stop(
      "`estimator = \"", estimator, "\"` gives no scaled test statistic. ",
      "The CFI and RMSEA here are the scaled versions, so that the observed ",
      "data and every simulated dataset use the same metric. Use one of: ",
      paste0("\"", scaled_estimators, "\"", collapse = ", "), ".",
      call. = FALSE
    )
  }

  validate_response_data(data)

  # rgl workaround
  old_rgl <- getOption("rgl.useNULL")
  options(rgl.useNULL = TRUE)
  on.exit(options(rgl.useNULL = old_rgl), add = TRUE)

  # Only complete cases. Record the raw total and whether anything was
  # dropped so callers (e.g. RMdimCFAPlot) can report the sample in the
  # standard `n = X of Y respondents` form.
  n_total <- nrow(as.data.frame(data))
  has_na <- anyNA(data)
  data <- stats::na.omit(as.data.frame(data))
  if (nrow(data) == 0L) {
    stop("No complete cases in `data`.", call. = FALSE)
  }
  if (ncol(data) < 4L) {
    stop(
      "RMdimCFACutoff() requires at least 4 items. With ", ncol(data),
      " the one-factor model has no degrees of freedom, so CFI, RMSEA and ",
      "SRMR fit perfectly by construction and cannot be tested.",
      call. = FALSE
    )
  }

  # Parallel setup -- mirrors RMdimResidualPCACutoff()
  use_parallel <- parallel && requireNamespace("mirai", quietly = TRUE)
  if (parallel && !use_parallel) {
    message(
      "Install 'mirai' for parallel processing: install.packages(\"mirai\")"
    )
    message("Running sequentially...")
  }
  if (use_parallel) {
    if (is.null(n_cores)) {
      n_cores <- getOption("mc.cores")
    }
    if (is.null(n_cores)) {
      warning(
        "For parallel processing, specify n_cores or set options(mc.cores = N).\n",
        "Falling back to sequential.",
        call. = FALSE
      )
      use_parallel <- FALSE
    } else {
      n_cores <- min(n_cores, iterations)
    }
  }

  if (!is.null(seed)) {
    set.seed(seed)
  }
  sim_seeds <- sample.int(.Machine$integer.max, iterations)

  data_mat <- as.matrix(data)
  sample_n <- nrow(data_mat)
  is_polytomous <- max(data_mat, na.rm = TRUE) > 1L
  item_names_vec <- colnames(data_mat)
  if (is.null(item_names_vec)) {
    item_names_vec <- paste0("V", seq_len(ncol(data_mat)))
  }

  # Generating Rasch model: CML item thresholds (psychotools) + WLE person
  # locations, consistent with the rest of the package. The DGP is unchanged
  # (thetas resampled with replacement; data simulated under the model). The
  # CFA itself is fitted by lavaan; `estimator` is the lavaan estimator.
  pool <- .wle_theta_pool(data_mat)
  thr_list <- pool$thr_list
  wle_thetas <- pool$thetas

  sim_data_list <- list(
    type = if (is_polytomous) "polytomous" else "dichotomous",
    thetas = wle_thetas,
    n_items = ncol(data_mat),
    sample_n = sample_n,
    item_names = item_names_vec,
    estimator = estimator
  )
  if (is_polytomous) {
    sim_data_list$deltaslist <- thr_list
  } else {
    sim_data_list$item_params <- unlist(thr_list, use.names = FALSE)
  }

  # Run the simulation
  if (use_parallel) {
    results_raw <- run_cfa_sim_parallel(
      iterations,
      sim_seeds,
      sim_data_list,
      n_cores,
      verbose
    )
  } else {
    results_raw <- run_cfa_sim_sequential(
      iterations,
      sim_seeds,
      sim_data_list,
      verbose
    )
  }

  ok <- vapply(results_raw, is.list, logical(1L))
  successful <- results_raw[ok]

  if (length(successful) == 0L) {
    failed_msgs <- unlist(results_raw[!ok])
    sample_msg <- if (length(failed_msgs) > 0L) {
      unique(failed_msgs)[1L]
    } else {
      "(no message captured)"
    }
    ec <- .extreme_only_categories(data_mat)
    stop(
      "All CFA simulation iterations failed. ",
      if (nrow(ec) > 0L) .extreme_only_message(ec) else
        paste0("Example: ", sample_msg),
      call. = FALSE
    )
  }

  actual_iterations <- length(successful)

  fit_mat <- do.call(rbind, lapply(successful, `[[`, "fit"))
  load_mat <- do.call(rbind, lapply(successful, `[[`, "loadings"))
  colnames(fit_mat) <- c("cfi", "rmsea", "srmr")
  colnames(load_mat) <- item_names_vec

  simulated_df <- data.frame(
    iteration = seq_len(actual_iterations),
    cfi = as.numeric(fit_mat[, "cfi"]),
    rmsea = as.numeric(fit_mat[, "rmsea"]),
    srmr = as.numeric(fit_mat[, "srmr"]),
    stringsAsFactors = FALSE
  )

  simulated_loadings <- data.frame(
    iteration = seq_len(actual_iterations),
    as.data.frame(load_mat, check.names = FALSE),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  # A scaled index lavaan could not compute is NA (extract_cfa_fit()). Those
  # datasets are left out of that index's cutoff and p-value, so say so.
  n_missing <- colSums(!is.finite(fit_mat))
  if (any(n_missing > 0L)) {
    message(
      paste0(
        n_missing[n_missing > 0L], " of ", actual_iterations,
        " simulated datasets had no ",
        c(cfi = "scaled CFI", rmsea = "scaled RMSEA", srmr = "SRMR")[
          names(n_missing)[n_missing > 0L]
        ],
        collapse = "; "
      ),
      ". Their cutoffs and p-values use the remaining datasets."
    )
  }

  cutoffs <- compute_cfa_cutoffs(simulated_df, percentile)
  loading_cutoffs <- compute_cfa_loading_cutoffs(
    simulated_loadings,
    item_names_vec,
    percentile
  )

  list(
    simulated = simulated_df,
    simulated_loadings = simulated_loadings,
    percentile = percentile,
    cutoffs = cutoffs,
    loading_cutoffs = loading_cutoffs,
    actual_iterations = actual_iterations,
    requested_iterations = iterations,
    sample_n = sample_n,
    sample_n_total = n_total,
    sample_has_na = has_na,
    n_items = ncol(data_mat),
    item_names = item_names_vec,
    is_polytomous = is_polytomous,
    estimator = estimator
  )
}

# ===========================================================================
# Internal: cutoff / flag helpers
# ===========================================================================

#' Compute one-sided CFA-fit cutoffs at the given percentile
#'
#' @keywords internal
#' @noRd
compute_cfa_cutoffs <- function(simulated_df, percentile) {
  pct <- percentile / 100
  # Filter to finite values -- lavaan can return Inf for RMSEA when
  # chi-square is exactly 0 (degenerate near-perfect fit on a
  # simulated dataset), which would otherwise propagate into the cutoff.
  cfi_v <- simulated_df$cfi[is.finite(simulated_df$cfi)]
  rmsea_v <- simulated_df$rmsea[is.finite(simulated_df$rmsea)]
  srmr_v <- simulated_df$srmr[is.finite(simulated_df$srmr)]
  c(
    cfi = as.numeric(stats::quantile(cfi_v, 1 - pct, na.rm = TRUE)),
    rmsea = as.numeric(stats::quantile(rmsea_v, pct, na.rm = TRUE)),
    srmr = as.numeric(stats::quantile(srmr_v, pct, na.rm = TRUE))
  )
}

#' Compute two-sided per-item expected loading intervals
#'
#' Central interval covering `percentile`% of each item's simulated
#' standardized loadings (tails of `(100 - percentile) / 2`% each).
#'
#' @keywords internal
#' @noRd
compute_cfa_loading_cutoffs <- function(
  simulated_loadings,
  item_names,
  percentile
) {
  tail <- (1 - percentile / 100) / 2
  do.call(
    rbind,
    lapply(item_names, function(it) {
      v <- simulated_loadings[[it]]
      v <- v[is.finite(v)]
      data.frame(
        Item = it,
        low = as.numeric(stats::quantile(v, tail, na.rm = TRUE)),
        high = as.numeric(stats::quantile(v, 1 - tail, na.rm = TRUE)),
        stringsAsFactors = FALSE,
        row.names = NULL
      )
    })
  )
}

#' Tiny ordinal-suffix helper for percentile labels (1st, 2nd, 3rd, 99th)
#'
#' @keywords internal
#' @noRd
ordinal_suffix <- function(n) {
  n_int <- as.integer(round(n))
  if (n_int %% 100 %in% c(11L, 12L, 13L)) {
    return("th")
  }
  switch(as.character(n_int %% 10), "1" = "st", "2" = "nd", "3" = "rd", "th")
}

#' lavaan estimators with a scaled test statistic
#'
#' Only these give `cfi.scaled` and `rmsea.scaled`, the indices the CFA
#' functions use for the observed data and every simulated dataset.
#'
#' @keywords internal
#' @noRd
.cfa_scaled_estimators <- c("WLSMV", "ULSMV", "WLSM", "ULSM", "WLSMVS", "ULSMVS")

#' Check a stored RMdimCFACutoff() object against the current rules
#'
#' A cutoff object saved with an earlier version can carry an estimator
#' without scaled indices (DWLS, ULS, WLS were accepted in 1.4.0) or come from
#' a 3-item scale, where the one-factor model has no degrees of freedom. Both
#' would give an empty fit test, so stop with the reason (UM14).
#'
#' @param cutoff The cutoff object, already checked for its required fields.
#' @param arg Name of the argument, for the message.
#' @keywords internal
#' @noRd
.check_cfa_cutoff_object <- function(cutoff, arg = "cutoff") {
  est <- toupper(as.character(cutoff$estimator)[1L])
  if (is.na(est) || !est %in% .cfa_scaled_estimators) {
    stop(
      "`", arg, "` was built with `estimator = \"", est, "\"`, which gives ",
      "no scaled CFI and RMSEA. Rerun RMdimCFACutoff() with one of: ",
      paste0("\"", .cfa_scaled_estimators, "\"", collapse = ", "), ".",
      call. = FALSE
    )
  }
  n_items <- length(cutoff$item_names)
  if (n_items < 4L) {
    stop(
      "`", arg, "` was built from ", n_items, " items. With fewer than 4 the ",
      "one-factor model has no degrees of freedom, so CFI, RMSEA and SRMR ",
      "fit perfectly by construction and cannot be tested.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Apply directional fit-index flagging given observed values + cutoffs
#'
#' @keywords internal
#' @noRd
compute_cfa_flagged <- function(observed, cutoffs) {
  c(
    cfi = !is.na(observed[["cfi"]]) && observed[["cfi"]] < cutoffs[["cfi"]],
    rmsea = !is.na(observed[["rmsea"]]) &&
      observed[["rmsea"]] > cutoffs[["rmsea"]],
    srmr = !is.na(observed[["srmr"]]) && observed[["srmr"]] > cutoffs[["srmr"]]
  )
}

#' Flag per-item loadings against the two-sided expected interval
#'
#' Returns a character vector aligned to `loading_cutoffs$Item`:
#' `"below"` (observed loading under the expected interval),
#' `"above"` (over it), or `""` (within).
#'
#' @keywords internal
#' @noRd
compute_cfa_loading_flagged <- function(observed_loadings, loading_cutoffs) {
  obs <- as.numeric(observed_loadings[loading_cutoffs$Item])
  ifelse(
    is.na(obs),
    "",
    ifelse(
      obs < loading_cutoffs$low,
      "below",
      ifelse(obs > loading_cutoffs$high, "above", "")
    )
  )
}

# ===========================================================================
# Observed-vs-expected tables
# ===========================================================================

#' One-factor CFA fit and loadings against a simulated reference
#'
#' Fits a one-factor CFA for ordinal items to `data` and compares its fit
#' indices and the standardized loading of each item with the simulations
#' from [RMdimCFACutoff()]. Returns two tables, fit indices and loadings,
#' each with the observed value, the simulated reference and a flag.
#'
#' @param data A data.frame or matrix of item responses, items scored from
#'   0, the same items as in the simulation. Only complete cases are used.
#' @param cutoff The result of [RMdimCFACutoff()]. Required, since the
#'   observed fit indices cannot be judged without it.
#' @param p_value Logical. Add bootstrap p-values from the simulations and
#'   flag on them instead of on the percentile cutoffs. The p-values are
#'   one-sided in the unfavourable direction for the fit indices (CFI low,
#'   RMSEA and SRMR high) and two-sided for the loadings. The fit indices
#'   and the loadings are corrected as two separate families. Default
#'   `FALSE`, which flags at the `percentile` cutoffs of [RMdimCFACutoff()]
#'   (99 by default). This differs from [RMitemInfit()], [RMitemRestscore()]
#'   and [RMlocdepQ3()], which use p-values whenever they get the full cutoff
#'   object. Here the percentile is chosen when the simulations are run,
#'   and the default keeps it as the decision rule.
#' @param correction Character. Correction of the p-values: `"fwer"`
#'   (default, Westfall-Young step-down), `"fdr_bh"` (Benjamini-Hochberg),
#'   `"fdr_by"` (Benjamini-Yekutieli) or `"none"`. Used only with
#'   `p_value = TRUE`.
#' @param alpha Numeric in (0, 1). A comparison is flagged when its
#'   corrected p-value is below `alpha`. Default `0.05`. Used only with
#'   `p_value = TRUE`.
#' @param output Character. `"kable"` (default) returns each table as a
#'   `knitr::kable()`, `"dataframe"` as a data.frame.
#'
#' @return A named list with `fit` and `loadings`, each a `knitr_kable` or
#'   a data.frame by `output`:
#' \describe{
#'   \item{`fit`}{CFI, RMSEA and SRMR with the columns `Index`, `Observed`,
#'     `Cutoff`, `Direction` and `Flagged` (one-sided, in the unfavourable
#'     direction). With `p_value = TRUE`, also `p` and `padj`, and
#'     `Flagged` marks `padj < alpha`. `Flagged` is logical. An index lavaan
#'     could not compute for `data` has `Observed = NA` and `Flagged = NA`
#'     (shown as "not tested" in the kable).}
#'   \item{`loadings`}{One row per item with the columns `Item`,
#'     `Observed`, `Expected_low`, `Expected_high` and `Flagged`
#'     (`"below"`, `"above"` or `""`). With `p_value = TRUE`, also
#'     `p_loading` and `padj_loading`, and `Flagged` marks
#'     `padj_loading < alpha`, with the direction from the deviation from
#'     the simulated mean.}
#' }
#'
#' @details
#' \strong{Bootstrap p-values.} The statistic for each comparison is the
#' deviation from the mean of the observed and simulated values together,
#' divided by their SD. The uncorrected p is `(1 + count) / (B + 1)` for B
#' simulated datasets, so it can be no smaller than `1 / (B + 1)`.
#' `correction = "fwer"` uses the Westfall-Young step-down on the
#' studentised maximum, which uses the dependence between the statistics
#' (Westfall & Young, 1993; Ferreira, 2024). It controls the family-wise
#' error rate at any number of iterations, but with few simulations a flag
#' whose corrected p-value is close to the alpha level may change with the
#' seed (see [easyRasch2-reproducibility]). Use 1000 to 2000 `iterations` in
#' [RMdimCFACutoff()] for a final analysis. Below 400 a message says so once
#' per session for each correction, and below 1000 the table captions note
#' it. The p-values
#' depend on the model and the sample size, and are reported with the
#' simulated ranges, not instead of them.
#'
#' @inheritSection RMitemInfit Multiple comparisons
#'
#' @references
#' Ferreira, J. A. (2024). Methods of testing a 'small' or 'moderate' number
#' of hypotheses simultaneously. *Journal of Statistical Theory and Practice,
#' 19*(1), 6. \doi{10.1007/s42519-024-00412-4}
#'
#' Westfall, P. H., & Young, S. S. (1993). *Resampling-Based Multiple Testing*.
#' Wiley.
#'
#' @seealso [RMdimCFACutoff()] for the simulations, [RMdimCFAPlot()] for
#'   the figures.
#'
#' @examplesIf requireNamespace("lavaan", quietly = TRUE)
#' \donttest{
#' data(phq9)
#' items <- phq9[1:300, 1:5]  # 300 respondents, PHQ-9 items q1-q5 (0-3)
#' sim <- RMdimCFACutoff(items, iterations = 50,
#'                       parallel = FALSE, seed = 1)
#' tabs <- RMdimCFA(items, cutoff = sim)
#' tabs$fit
#' tabs$loadings
#'
#' # Bootstrap p-values with family-wise (Westfall-Young) correction
#' # (use iterations >= 1000 in real analyses for stable p-values)
#' RMdimCFA(items, cutoff = sim, p_value = TRUE)
#' }
#'
#' @export
RMdimCFA <- function(
  data,
  cutoff,
  p_value = FALSE,
  correction = c("fwer", "fdr_bh", "fdr_by", "none"),
  alpha = 0.05,
  output = c("kable", "dataframe")
) {
  output <- match.arg(output)
  correction <- match.arg(correction)
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1) {
    stop("`alpha` must be a single number in (0, 1).", call. = FALSE)
  }

  if (missing(cutoff) || is.null(cutoff)) {
    stop(
      "`cutoff` is required: pass the object returned by RMdimCFACutoff(). ",
      "Observed CFA fit indices are not interpretable without the ",
      "simulated reference distribution.",
      call. = FALSE
    )
  }
  req <- c(
    "simulated",
    "simulated_loadings",
    "cutoffs",
    "loading_cutoffs",
    "percentile",
    "item_names",
    "estimator"
  )
  if (!is.list(cutoff) || !all(req %in% names(cutoff))) {
    stop(
      "`cutoff` must be the list returned by RMdimCFACutoff().",
      call. = FALSE
    )
  }
  .check_cfa_cutoff_object(cutoff)

  # --- p-value prerequisites --------------------------------------------------
  # The full cutoff object always carries $simulated / $simulated_loadings
  # (checked above), so only the iteration count needs a notice. Same tiers
  # as the other bootstrap functions: a console message below 400, a caption
  # note below 1000.
  if (
    p_value &&
      !is.null(cutoff$actual_iterations) &&
      cutoff$actual_iterations < 400L
  ) {
    .notify_low_iterations(
      cutoff$actual_iterations,
      cutoff$requested_iterations,
      fn = "RMdimCFACutoff()",
      id = "easyRasch2_low_iterations_cfa",
      correction = correction,
      unit = "fit indices and loadings"
    )
  }

  if (!requireNamespace("lavaan", quietly = TRUE)) {
    stop(
      "Package 'lavaan' is required for RMdimCFA(). ",
      "Install with: install.packages(\"lavaan\")",
      call. = FALSE
    )
  }
  if (output == "kable" && !requireNamespace("knitr", quietly = TRUE)) {
    stop("Package 'knitr' is required for output = \"kable\".", call. = FALSE)
  }

  validate_response_data(data)

  old_rgl <- getOption("rgl.useNULL")
  options(rgl.useNULL = TRUE)
  on.exit(options(rgl.useNULL = old_rgl), add = TRUE)

  data <- as.data.frame(data)
  n_total_cfa <- nrow(data)
  has_na_cfa <- anyNA(data)
  data <- stats::na.omit(data)
  if (nrow(data) == 0L) {
    stop("No complete cases in `data`.", call. = FALSE)
  }
  n_clause_cfa <- .n_caption(
    nrow(data),
    n_total_cfa,
    if (has_na_cfa) "complete cases" else character()
  )
  .check_cutoff_sample(cutoff$sample_n, nrow(data), "RMdimCFACutoff()")

  item_names <- cutoff$item_names
  if (!setequal(names(data), item_names)) {
    stop(
      "Item names in `data` do not match those used for the cutoff.\n",
      "  data   : ",
      paste(names(data), collapse = ", "),
      "\n",
      "  cutoff : ",
      paste(item_names, collapse = ", "),
      call. = FALSE
    )
  }
  data <- data[, item_names, drop = FALSE]

  # Observed CFA fit + standardized loadings (one lavaan fit)
  obs <- run_single_cfa_sim(
    seed = NA,
    data_list = list(item_names = item_names, estimator = cutoff$estimator),
    obs_data = data
  )
  if (!is.list(obs)) {
    stop("Observed CFA fit failed: ", obs, call. = FALSE)
  }
  observed_fit <- stats::setNames(obs$fit, c("cfi", "rmsea", "srmr"))
  observed_load <- obs$loadings

  flagged_fit <- compute_cfa_flagged(observed_fit, cutoff$cutoffs)
  loading_flagged <- compute_cfa_loading_flagged(
    observed_load,
    cutoff$loading_cutoffs
  )

  fit_df <- build_cfa_fit_df(
    observed_fit,
    cutoff$cutoffs,
    flagged_fit,
    cutoff$percentile
  )
  load_df <- build_cfa_loadings_df(
    observed_load,
    cutoff$loading_cutoffs,
    loading_flagged
  )

  # --- Bootstrap p-values (two separate families: fit indices, loadings) ------
  if (p_value) {
    # Fit indices: one-sided in the unfavourable direction. CFI is negated so
    # "large = bad" holds for all three. A scaled index lavaan could not
    # compute is already NA (extract_cfa_fit()); .bootstrap_pvalues() leaves
    # NA values out. The line below only guards against anything non-finite.
    sim_fit <- cbind(
      CFI = -cutoff$simulated$cfi,
      RMSEA = cutoff$simulated$rmsea,
      SRMR = cutoff$simulated$srmr
    )
    sim_fit[!is.finite(sim_fit)] <- NA_real_
    obs_fit_stat <- c(
      CFI = -observed_fit[["cfi"]],
      RMSEA = observed_fit[["rmsea"]],
      SRMR = observed_fit[["srmr"]]
    )
    pv_fit <- .bootstrap_pvalues(
      obs_fit_stat,
      sim_fit,
      correction = correction,
      tail = "upper"
    )
    fit_df$p <- pv_fit$p
    fit_df$padj <- pv_fit$padj
    fit_df$Flagged <- !is.na(fit_df$padj) & fit_df$padj < alpha
    fit_df <- fit_df[, c(
      "Index",
      "Observed",
      "Cutoff",
      "Direction",
      "p",
      "padj",
      "Flagged"
    )]

    # Loadings: two-sided per item; the flag direction comes from the sign of
    # the deviation from the simulated mean loading.
    sim_load <- as.matrix(cutoff$simulated_loadings[, item_names, drop = FALSE])
    sim_load[!is.finite(sim_load)] <- NA_real_
    obs_load_vec <- stats::setNames(
      as.numeric(observed_load[item_names]),
      item_names
    )
    pv_load <- .bootstrap_pvalues(
      obs_load_vec,
      sim_load,
      correction = correction,
      tail = "two.sided"
    )
    idx <- match(load_df$Item, pv_load$name)
    load_df$p_loading <- pv_load$p[idx]
    load_df$padj_loading <- pv_load$padj[idx]
    sim_mean <- colMeans(sim_load, na.rm = TRUE)[load_df$Item]
    sig <- !is.na(load_df$padj_loading) & load_df$padj_loading < alpha
    load_df$Flagged <- ifelse(
      sig,
      ifelse(load_df$Observed < sim_mean, "below", "above"),
      ""
    )
    load_df <- load_df[, c(
      "Item",
      "Observed",
      "Expected_low",
      "Expected_high",
      "p_loading",
      "padj_loading",
      "Flagged"
    )]
  }

  # An observed scaled index lavaan could not compute (NA) has nothing to
  # compare against the null, so its flag is NA (not tested) rather than
  # FALSE (UM13). The kable prints "not tested".
  not_tested <- is.na(fit_df$Observed)
  if (any(not_tested)) {
    fit_df$Flagged[not_tested] <- NA
    message(
      "lavaan could not compute the observed ",
      paste(fit_df$Index[not_tested], collapse = " and "),
      " for `data`, so ",
      if (sum(not_tested) == 1L) "it is" else "they are",
      " not tested."
    )
  }

  if (output == "dataframe") {
    return(list(fit = fit_df, loadings = load_df))
  }

  # Kable display rounding (the dataframe output above stays unrounded)
  fit_df <- .round_display(fit_df, c(Observed = 4, Cutoff = 4, p = 4, padj = 4))
  fit_df$Flagged <- ifelse(is.na(fit_df$Flagged), "not tested",
                           ifelse(fit_df$Flagged, "TRUE", ""))
  load_df <- .round_display(load_df, c(
    Observed = 3, Expected_low = 3, Expected_high = 3,
    p_loading = 4, padj_loading = 4
  ))

  list(
    fit = render_cfa_fit_kable(
      fit_df,
      cutoff,
      n_clause_cfa,
      p_value = p_value,
      correction = correction,
      alpha = alpha
    ),
    loadings = render_cfa_loadings_kable(
      load_df,
      cutoff,
      n_clause_cfa,
      p_value = p_value,
      correction = correction,
      alpha = alpha
    )
  )
}

#' Assemble the fit-index data.frame (Index/Observed/Cutoff/Direction/Flagged)
#'
#' @keywords internal
#' @noRd
build_cfa_fit_df <- function(observed, cutoffs, flagged, percentile) {
  cfi_pct_lbl <- 100 - percentile
  pct_suffix <- ordinal_suffix(percentile)
  cfi_suffix <- ordinal_suffix(cfi_pct_lbl)
  data.frame(
    Index = c("CFI", "RMSEA", "SRMR"),
    Observed = c(observed[["cfi"]], observed[["rmsea"]], observed[["srmr"]]),
    Cutoff = c(cutoffs[["cfi"]], cutoffs[["rmsea"]], cutoffs[["srmr"]]),
    Direction = c(
      paste0("< ", cfi_pct_lbl, cfi_suffix, " pct"),
      paste0("> ", percentile, pct_suffix, " pct"),
      paste0("> ", percentile, pct_suffix, " pct")
    ),
    Flagged = unname(flagged[c("cfi", "rmsea", "srmr")]),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

#' Assemble the loadings data.frame (Item/Observed/Expected_low/high/Flagged)
#'
#' @keywords internal
#' @noRd
build_cfa_loadings_df <- function(
  observed_loadings,
  loading_cutoffs,
  loading_flagged
) {
  data.frame(
    Item = loading_cutoffs$Item,
    Observed = as.numeric(observed_loadings[loading_cutoffs$Item]),
    Expected_low = loading_cutoffs$low,
    Expected_high = loading_cutoffs$high,
    Flagged = loading_flagged,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

#' @keywords internal
#' @noRd
render_cfa_fit_kable <- function(
  fit_df,
  cutoff,
  n_clause,
  p_value = FALSE,
  correction = "fwer",
  alpha = 0.05
) {
  pct_label <- cutoff$percentile
  caption <- paste0(
    if (cutoff$is_polytomous) "Partial Credit Model" else "Rasch Model",
    " posterior-predictive CFA fit-index check. ",
    "Observed CFA fit (one-factor, lavaan ",
    cutoff$estimator,
    ", ordered = TRUE) vs simulated null under ",
    if (cutoff$is_polytomous) "PCM" else "RM",
    " unidimensionality (",
    cutoff$actual_iterations,
    " iterations at n = ",
    cutoff$sample_n,
    " simulees). ",
    n_clause,
    if (p_value) {
      paste0(
        ". Cutoffs shown at the ",
        pct_label,
        "th percentile for reference. One-sided bootstrap p-values in the ",
        "unfavourable direction (CFI low; RMSEA/SRMR high); multiplicity ",
        "correction: ",
        .correction_label(correction),
        "; flagged at padj < ",
        alpha,
        ". p-values cannot be smaller than 1/(",
        cutoff$actual_iterations,
        "+1) = ",
        .fmt_small(1 / (cutoff$actual_iterations + 1)),
        ".",
        .iteration_note(cutoff$actual_iterations, correction,
                        unit = "fit indices")
      )
    } else {
      paste0(
        ". Cutoffs one-sided at the ",
        pct_label,
        "th percentile; flagged when the observed value lies in the worst ",
        100 - pct_label,
        "% of the null in the unfavourable direction."
      )
    },
    .attrition_clause(cutoff$actual_iterations, cutoff$requested_iterations)
  )
  knitr::kable(
    fit_df,
    format = "pipe",
    caption = caption,
    row.names = FALSE,
    col.names = if (p_value) {
      c("Index", "Observed", "Cutoff", "Direction", "p", "p (adj)", "Flagged")
    } else {
      names(fit_df)
    }
  )
}

#' @keywords internal
#' @noRd
render_cfa_loadings_kable <- function(
  load_df,
  cutoff,
  n_clause,
  p_value = FALSE,
  correction = "fwer",
  alpha = 0.05
) {
  pct_label <- cutoff$percentile
  caption <- paste0(
    "Standardized factor loadings (one-factor, lavaan ",
    cutoff$estimator,
    ") vs the simulated expected range under ",
    if (cutoff$is_polytomous) "PCM" else "RM",
    " unidimensionality (",
    cutoff$actual_iterations,
    " iterations at n = ",
    cutoff$sample_n,
    " simulees). ",
    n_clause,
    if (p_value) {
      paste0(
        ". Expected range shown for reference (two-sided central ",
        pct_label,
        "% interval). p/p (adj): two-sided bootstrap p-values; multiplicity ",
        "correction: ",
        .correction_label(correction),
        "; flagged at padj < ",
        alpha,
        " (below / above = direction of the deviation).",
        .iteration_note(cutoff$actual_iterations, correction,
                        unit = "loadings")
      )
    } else {
      paste0(
        ". Expected range is the two-sided central ",
        pct_label,
        "% interval of the simulated loadings; Flagged = below / above that range."
      )
    },
    .attrition_clause(cutoff$actual_iterations, cutoff$requested_iterations)
  )
  knitr::kable(
    load_df,
    format = "pipe",
    row.names = FALSE,
    col.names = if (p_value) {
      c(
        "Item",
        "Observed",
        "Expected low",
        "Expected high",
        "p",
        "p (adj)",
        "Flagged"
      )
    } else {
      c(
        "Item",
        "Observed",
        "Expected low",
        "Expected high",
        "Flagged"
      )
    },
    caption = caption
  )
}

# ===========================================================================
# Plot companion
# ===========================================================================

#' Plot one-factor CFA fit and loadings against the simulations
#'
#' Returns two figures comparing the observed one-factor CFA with the
#' simulations from [RMdimCFACutoff()]: the standardized loadings per item,
#' with each item's simulated values and the observed loading, in the style
#' of [RMitemInfitPlot()], and the simulated CFI, RMSEA and SRMR with the
#' observed values.
#'
#' @param simfit The result of [RMdimCFACutoff()].
#' @param data The item responses the simulations were made from. Required,
#'   since the observed values are computed from it.
#' @param percentile Numeric in (50, 100) or `NULL`. When given, the cutoffs
#'   and flags are recomputed at this percentile from the stored
#'   simulations, without simulating again. Default `NULL`, the percentile
#'   of the [RMdimCFACutoff()] call.
#'
#' @return A named list of two `ggplot` objects:
#' \describe{
#'   \item{`loadings`}{Standardized loadings per item: the simulated values
#'     (dots), black segments for their central 66% and the expected range
#'     at `percentile`, the median (black dot), and the observed loading as
#'     a diamond, filled when it is outside the expected range and open
#'     when it is inside.}
#'   \item{`fit`}{The simulated CFI, RMSEA and SRMR in panels, with the
#'     observed value and the cutoff.}
#' }
#'
#' @details
#' The outer segment in the loadings plot is the expected range that
#' [RMdimCFA()] flags against: the central interval of the simulated
#' loadings covering `percentile`%. The inner segment is the central 66%.
#' The ranges are per item and not corrected for testing several items.
#'
#' @seealso [RMdimCFACutoff()], [RMdimCFA()]
#'
#' @examplesIf requireNamespace("lavaan", quietly = TRUE) && requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("ggdist", quietly = TRUE)
#' \donttest{
#' data(phq9)
#' items <- phq9[1:300, 1:5]  # 300 respondents, PHQ-9 items q1-q5 (0-3)
#' sim <- RMdimCFACutoff(items, iterations = 50,
#'                       parallel = FALSE, seed = 1)
#' plots <- RMdimCFAPlot(sim, data = items)
#' plots$loadings
#' plots$fit
#' }
#'
#' @importFrom rlang .data
#' @export
RMdimCFAPlot <- function(simfit, data, percentile = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "Package 'ggplot2' is required for RMdimCFAPlot(). ",
      "Install with: install.packages(\"ggplot2\")",
      call. = FALSE
    )
  }
  if (!requireNamespace("ggdist", quietly = TRUE)) {
    stop(
      "Package 'ggdist' is required for RMdimCFAPlot(). ",
      "Install with: install.packages(\"ggdist\")",
      call. = FALSE
    )
  }

  req <- c(
    "simulated",
    "simulated_loadings",
    "cutoffs",
    "loading_cutoffs",
    "percentile",
    "item_names",
    "estimator"
  )
  if (!is.list(simfit) || !all(req %in% names(simfit))) {
    stop(
      "`simfit` must be the result returned by RMdimCFACutoff().",
      call. = FALSE
    )
  }
  .check_cfa_cutoff_object(simfit, "simfit")
  if (missing(data)) {
    stop(
      "`data` is required: the observed CFA fit and loadings are computed ",
      "from it for the overlay.",
      call. = FALSE
    )
  }

  # Resolve / override percentile
  if (is.null(percentile)) {
    percentile <- simfit$percentile
  } else if (
    !is.numeric(percentile) ||
      length(percentile) != 1L ||
      !is.finite(percentile) ||
      percentile <= 50 ||
      percentile >= 100
  ) {
    stop(
      "`percentile` must be a single numeric in (50, 100), or NULL.",
      call. = FALSE
    )
  }
  cutoffs <- compute_cfa_cutoffs(simfit$simulated, percentile)
  loading_cutoffs <- compute_cfa_loading_cutoffs(
    simfit$simulated_loadings,
    simfit$item_names,
    percentile
  )

  # Observed fit + loadings from the data
  validate_response_data(data)
  data <- stats::na.omit(as.data.frame(data))
  .check_cutoff_sample(simfit$sample_n, nrow(data), "RMdimCFACutoff()")
  if (!setequal(names(data), simfit$item_names)) {
    stop(
      "Item names in `data` do not match those used for the cutoff.",
      call. = FALSE
    )
  }
  data <- data[, simfit$item_names, drop = FALSE]

  old_rgl <- getOption("rgl.useNULL")
  options(rgl.useNULL = TRUE)
  on.exit(options(rgl.useNULL = old_rgl), add = TRUE)

  obs <- run_single_cfa_sim(
    seed = NA,
    data_list = list(
      item_names = simfit$item_names,
      estimator = simfit$estimator
    ),
    obs_data = data
  )
  if (!is.list(obs)) {
    stop("Observed CFA fit failed: ", obs, call. = FALSE)
  }
  observed_fit <- stats::setNames(obs$fit, c("cfi", "rmsea", "srmr"))
  observed_load <- obs$loadings

  list(
    loadings = cfa_loadings_plot(
      simfit,
      observed_load,
      loading_cutoffs,
      percentile
    ),
    fit = cfa_fit_plot(simfit, observed_fit, cutoffs, percentile)
  )
}

#' Standard sample-size clause for the CFA plot captions
#'
#' Reports the (complete-case) simulation sample in the standard
#' `n = X of Y respondents (policy)` form. `sample_n_total` /
#' `sample_has_na` are absent in cutoff objects made by older versions,
#' so fall back to the plain count.
#'
#' @keywords internal
#' @noRd
.cfa_sample_clause <- function(simfit) {
  .n_caption(
    simfit$sample_n,
    if (is.null(simfit$sample_n_total)) {
      simfit$sample_n
    } else {
      simfit$sample_n_total
    },
    if (isTRUE(simfit$sample_has_na)) "complete cases" else character()
  )
}

#' Per-item standardized-loadings plot (RMitemInfitPlot style)
#'
#' @keywords internal
#' @noRd
cfa_loadings_plot <- function(
  simfit,
  observed_load,
  loading_cutoffs,
  percentile
) {
  item_names <- simfit$item_names
  item_levels <- rev(item_names)
  sim_load <- simfit$simulated_loadings

  # Long-format simulated loadings
  sim_long <- do.call(
    rbind,
    lapply(item_names, function(it) {
      data.frame(
        Item = it,
        Value = sim_load[[it]],
        stringsAsFactors = FALSE,
        row.names = NULL
      )
    })
  )
  sim_long$Item <- factor(sim_long$Item, levels = item_levels)

  # Intervals. The outer segment is the expected range at `percentile` (the
  # one RMdimCFA() flags against), the inner segment the central 66%.
  spec <- list(
    method = "quantile",
    width = percentile / 100,
    label = paste0("central ", format(percentile), "% interval")
  )
  cut_idx <- match(item_names, loading_cutoffs$Item)
  lo_hi <- .sim_plot_intervals(
    sim_long$Value, as.character(sim_long$Item), item_names,
    loading_cutoffs$low[cut_idx], loading_cutoffs$high[cut_idx],
    spec$method
  )
  names(lo_hi)[names(lo_hi) == "key"] <- "Item"
  lo_hi$Item_f <- factor(lo_hi$Item, levels = item_levels)

  flags <- compute_cfa_loading_flagged(observed_load, loading_cutoffs)
  obs_df <- data.frame(
    Item = loading_cutoffs$Item,
    observed = as.numeric(observed_load[loading_cutoffs$Item]),
    Flagged = flags != "",
    stringsAsFactors = FALSE
  )
  obs_df$Item <- factor(obs_df$Item, levels = item_levels)
  # Flagged vs unflagged by shape, not colour: filled diamond outside the
  # expected range, open diamond inside it.
  obs_df$Shape <- ifelse(obs_df$Flagged, 18, 5)

  caption_text <- er2_caption(paste0(
    "Standardized factor loadings from ",
    simfit$actual_iterations,
    " datasets simulated under ",
    if (simfit$is_polytomous) "PCM" else "RM",
    " unidimensionality at ",
    .cfa_sample_clause(simfit),
    " per dataset, refitted with lavaan::cfa(ordered = TRUE, estimator = \"",
    simfit$estimator,
    "\").\n",
    "Diamonds: observed loading (filled = outside, open = inside the ",
    "two-sided ",
    percentile,
    "% expected range). Black dots: simulated median.\n",
    .sim_interval_caption(spec, "item")
  ))

  ggplot2::ggplot(sim_long, ggplot2::aes(x = .data$Value, y = .data$Item)) +
    ggdist::stat_dots(
      ggplot2::aes(slab_fill = ggplot2::after_stat(.data$level)),
      quantiles = simfit$actual_iterations,
      point_interval = "median_qi",
      layout = "weave",
      slab_color = NA,
      .width = c(0.66, spec$width)
    ) +
    ggplot2::geom_segment(
      data = lo_hi,
      ggplot2::aes(
        x = .data$lo,
        xend = .data$hi,
        y = .data$Item_f,
        yend = .data$Item_f
      ),
      color = "black",
      linewidth = 0.7
    ) +
    ggplot2::geom_segment(
      data = lo_hi,
      ggplot2::aes(
        x = .data$lo66,
        xend = .data$hi66,
        y = .data$Item_f,
        yend = .data$Item_f
      ),
      color = "black",
      linewidth = 1.2
    ) +
    ggplot2::geom_point(
      data = lo_hi,
      ggplot2::aes(x = .data$median, y = .data$Item_f),
      size = 3.6
    ) +
    ggplot2::geom_point(
      data = obs_df,
      ggplot2::aes(x = .data$observed, y = .data$Item, shape = .data$Shape),
      colour = "sienna2",
      size = 4,
      stroke = 1.2,
      position = ggplot2::position_nudge(y = -0.1)
    ) +
    ggplot2::scale_shape_identity() +
    ggplot2::scale_color_manual(
      values = scales::brewer_pal()(3)[-1],
      aesthetics = "slab_fill",
      guide = "none"
    ) +
    ggplot2::labs(
      x = "Standardized factor loading",
      y = "Item",
      caption = caption_text
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(panel.spacing = ggplot2::unit(0.7, "cm")) +
    er2_axis_margins() +
    er2_plot_caption()
}

#' Faceted CFI / RMSEA / SRMR distribution plot with observed overlay
#'
#' @keywords internal
#' @noRd
cfa_fit_plot <- function(simfit, observed_fit, cutoffs, percentile) {
  flagged <- compute_cfa_flagged(observed_fit, cutoffs)

  sim_long <- data.frame(
    Index = factor(
      rep(c("CFI", "RMSEA", "SRMR"), each = nrow(simfit$simulated)),
      levels = c("CFI", "RMSEA", "SRMR")
    ),
    Value = c(
      simfit$simulated$cfi,
      simfit$simulated$rmsea,
      simfit$simulated$srmr
    ),
    stringsAsFactors = FALSE
  )

  obs_df <- data.frame(
    Index = factor(
      c("CFI", "RMSEA", "SRMR"),
      levels = c("CFI", "RMSEA", "SRMR")
    ),
    Observed = c(
      observed_fit[["cfi"]],
      observed_fit[["rmsea"]],
      observed_fit[["srmr"]]
    ),
    Cutoff = c(cutoffs[["cfi"]], cutoffs[["rmsea"]], cutoffs[["srmr"]]),
    Flagged = c(flagged[["cfi"]], flagged[["rmsea"]], flagged[["srmr"]]),
    stringsAsFactors = FALSE
  )
  # Same marks as the loadings plot: filled diamond flagged, open not.
  obs_df$Shape <- ifelse(obs_df$Flagged, 18, 5)

  cfi_pct_lbl <- 100 - percentile
  caption <- er2_caption(paste0(
    "Histograms: ",
    simfit$actual_iterations,
    " datasets simulated under ",
    if (simfit$is_polytomous) "PCM" else "RM",
    " unidimensionality at ",
    .cfa_sample_clause(simfit),
    " per dataset,\nrefitted with lavaan::cfa(ordered = TRUE, estimator = \"",
    simfit$estimator,
    "\").\n",
    "Diamond: observed value (filled = flagged, open = not flagged, at the ",
    percentile,
    "th percentile in the unfavourable direction).\n",
    "Dashed line: cutoff (CFI: ",
    cfi_pct_lbl,
    "th pct; RMSEA / SRMR: ",
    percentile,
    "th pct)."
  ))

  ggplot2::ggplot(sim_long, ggplot2::aes(x = .data$Value)) +
    ggplot2::geom_histogram(bins = 30, fill = "grey80", colour = "white") +
    ggplot2::geom_vline(
      data = obs_df,
      ggplot2::aes(xintercept = .data$Cutoff),
      linetype = "dashed",
      colour = "grey40"
    ) +
    ggplot2::geom_point(
      data = obs_df,
      ggplot2::aes(x = .data$Observed, shape = .data$Shape),
      y = 0,
      colour = "sienna2",
      size = 4.5,
      stroke = 1.2
    ) +
    ggplot2::scale_shape_identity() +
    ggplot2::facet_wrap(~Index, scales = "free", nrow = 1) +
    ggplot2::labs(
      title = "Observed CFA fit vs simulated null distribution",
      x = "Fit index value",
      y = "Count of simulated datasets",
      caption = caption
    ) +
    ggplot2::theme_bw(base_size = 13) +
    er2_axis_margins() +
    er2_plot_caption()
}

# ===========================================================================
# Internal: single iteration
# ===========================================================================

#' Run one CFA simulation iteration
#'
#' If `obs_data` is supplied, it is used directly (the observed-fit call);
#' otherwise a new dataset is simulated under the fitted PCM/RM. Returns a
#' list `list(fit = c(cfi, rmsea, srmr), loadings = <named vector>)` on
#' success, or a character message on failure.
#'
#' @keywords internal
#' @noRd
run_single_cfa_sim <- function(seed, data_list, obs_data = NULL) {
  build_sim_df <- function() {
    # The RNG kind is pinned, not just the seed: mirai daemons start under
    # L'Ecuyer-CMRG while the calling session uses the Mersenne-Twister
    # default, so seeding alone would make the parallel and sequential paths
    # draw different streams from the same `seed`.
    set.seed(
      seed,
      kind = "Mersenne-Twister",
      normal.kind = "Inversion",
      sample.kind = "Rejection"
    )
    thetas_res <- sample(
      data_list$thetas,
      size = data_list$sample_n,
      replace = TRUE
    )

    if (data_list$type == "dichotomous") {
      sim_mat <- psychotools::rrm(
        theta = thetas_res,
        beta = data_list$item_params
      )
      sim_df <- as.data.frame(sim_mat$data)
      colnames(sim_df) <- data_list$item_names

      pos_counts <- colSums(sim_df, na.rm = TRUE)
      neg_counts <- nrow(sim_df) - pos_counts
      if (any(pos_counts < 2L) || any(neg_counts < 2L)) {
        return(
          "validation_failed: an item has < 2 responses in one of the two categories"
        )
      }
      return(sim_df)
    }

    sim_mat <- sim_partial_score(data_list$deltaslist, thetas_res)
    sim_df <- as.data.frame(sim_mat)
    colnames(sim_df) <- data_list$item_names

    n_cats <- vapply(
      data_list$deltaslist,
      function(d) length(d) + 1L,
      integer(1L)
    )
    for (j in seq_len(ncol(sim_df))) {
      tab <- tabulate(sim_df[[j]] + 1L, nbins = n_cats[j])
      if (any(tab == 0L)) {
        return("validation_failed: not all categories represented")
      }
    }
    sim_df
  }

  tryCatch(
    {
      fit_df <- if (is.null(obs_data)) build_sim_df() else obs_data
      if (is.character(fit_df)) {
        return(fit_df)
      }

      # The fit runs under positional placeholders `V1...Vk` rather than the
      # item names. lavaan's model syntax cannot express a name containing a
      # space or starting with a digit ("Item 1", "3 months"), which real
      # datasets carry often enough to matter, and neither back-quoting nor
      # double-quoting parses (lavaan 0.6-21). Unnamed, every iteration
      # returns a parser error and the whole cutoff simulation fails. The
      # renaming leaves the fit itself unchanged; the loadings are mapped
      # back to the item names on the way out.
      item_names <- data_list$item_names
      safe_names <- paste0("V", seq_along(item_names))
      colnames(fit_df) <- safe_names

      fmla <- paste0("F1 =~ ", paste(safe_names, collapse = " + "))

      fit <- suppressWarnings(suppressMessages(
        lavaan::cfa(
          model = fmla,
          data = fit_df,
          ordered = safe_names,
          estimator = data_list$estimator,
          # Parameter standard errors are never read, only the fit indices
          # and standardized loadings. The scaled test does not depend on
          # them, so skipping them leaves every stored value unchanged.
          se = "none",
          warn = FALSE,
          verbose = FALSE
        )
      ))

      if (!isTRUE(lavaan::lavInspect(fit, "converged"))) {
        return("convergence_failed: lavaan did not converge")
      }

      suppressWarnings(list(
        fit = extract_cfa_fit(fit, data_list$estimator),
        loadings = stats::setNames(
          extract_cfa_loadings(fit, safe_names),
          item_names
        )
      ))
    },
    error = function(e) as.character(conditionMessage(e))
  )
}

#' Pull (CFI, RMSEA, SRMR) from a fitted lavaan object
#'
#' Uses the scaled CFI / RMSEA (`cfi.scaled`, `rmsea.scaled`) only, with no
#' fallback to the uncorrected `cfi` / `rmsea`: a per-dataset fallback would
#' mix two metrics in one null distribution, while the comparison needs the
#' same metric for the observed and every simulated dataset. A scaled index
#' that is missing or not finite is `NA`. RMdimCFACutoff() only accepts
#' estimators with a scaled test. SRMR is unaffected by the correction. The
#' `.scaled` variants are well-defined across nearly all fits (unlike the
#' `.robust` variants, which return `NA` for a non-trivial fraction at small
#' n).
#'
#' @keywords internal
#' @noRd
extract_cfa_fit <- function(fit, estimator = NULL) {
  # Only the indices read below. `robust = FALSE` skips the .robust variants,
  # which for ordinal data refit the model (lavaan >= 0.6-13) and are never
  # used here.
  fm <- lavaan::fitMeasures(
    fit,
    c("cfi.scaled", "rmsea.scaled", "srmr"),
    fm.args = list(robust = FALSE)
  )
  pick_scaled <- function(name) {
    key_s <- paste0(name, ".scaled")
    if (key_s %in% names(fm) && is.finite(fm[[key_s]])) {
      return(as.numeric(fm[[key_s]]))
    }
    NA_real_
  }
  c(pick_scaled("cfi"), pick_scaled("rmsea"), as.numeric(fm[["srmr"]]))
}

#' Pull standardized factor loadings (one factor) from a fitted lavaan object
#'
#' Returns the `est.std` of the `=~` paths from
#' `lavaan::standardizedSolution()`, aligned to `item_names`.
#'
#' @keywords internal
#' @noRd
extract_cfa_loadings <- function(fit, item_names) {
  # Point estimates only: the delta-method SEs, z and CIs are never used.
  ss <- lavaan::standardizedSolution(
    fit,
    se = FALSE,
    zstat = FALSE,
    pvalue = FALSE,
    ci = FALSE
  )
  lam <- ss[ss$op == "=~", , drop = FALSE]
  v <- stats::setNames(as.numeric(lam$est.std), lam$rhs)
  # Keep names so callers can index by item (observed-side lookups rely on it).
  stats::setNames(as.numeric(v[item_names]), item_names)
}

# ===========================================================================
# Internal: parallel runner
# ===========================================================================

#' @keywords internal
#' @noRd
run_cfa_sim_parallel <- function(
  iterations,
  sim_seeds,
  sim_data_list,
  n_cores,
  verbose = FALSE
) {
  mirai::daemons(n_cores)
  on.exit(mirai::daemons(0), add = TRUE)

  if (verbose) {
    message(sprintf("Starting %d daemons...", n_cores))
    pb <- utils::txtProgressBar(min = 0, max = iterations, style = 3)
  }

  tasks <- lapply(seq_len(iterations), function(i) {
    mirai::mirai(
      {
        run_single_cfa_sim(seed, data_list)
      },
      seed = sim_seeds[i],
      data_list = sim_data_list,
      run_single_cfa_sim = run_single_cfa_sim,
      extract_cfa_fit = extract_cfa_fit,
      extract_cfa_loadings = extract_cfa_loadings,
      sim_partial_score = sim_partial_score,
      sim_poly_item = sim_poly_item
    )
  })

  results <- vector("list", iterations)
  for (i in seq_len(iterations)) {
    res <- mirai::call_mirai(tasks[[i]])$data
    results[[i]] <- if (inherits(res, "errorValue")) "mirai_error" else res
    if (verbose) utils::setTxtProgressBar(pb, i)
  }

  if (verbose) {
    close(pb)
    message("")
  }

  results
}

# ===========================================================================
# Internal: sequential runner
# ===========================================================================

#' @keywords internal
#' @noRd
run_cfa_sim_sequential <- function(
  iterations,
  sim_seeds,
  sim_data_list,
  verbose = FALSE
) {
  if (verbose) {
    pb <- utils::txtProgressBar(min = 0, max = iterations, style = 3)
  }

  results <- vector("list", iterations)
  for (i in seq_len(iterations)) {
    results[[i]] <- run_single_cfa_sim(sim_seeds[i], sim_data_list)
    if (verbose) utils::setTxtProgressBar(pb, i)
  }

  if (verbose) {
    close(pb)
    message("")
  }

  results
}
