#' Conditional item infit MSQ for multiply imputed data
#'
#' The counterpart of [RMitemInfit()] for data imputed with the \pkg{mice}
#' package. Computes the conditional infit MSQ in each imputed dataset and
#' pools the results with Rubin's rules. Given the result of
#' [RMitemInfitCutoffMI()], it also flags misfitting items, by default on a
#' bootstrap p-value corrected across items.
#'
#' @param mids_object A `mids` object from `mice::mice()`. Each completed
#'   dataset must contain only the item response columns, with no ID,
#'   grouping or auxiliary variables. Items are scored from 0. Items
#'   imputed as factors, as the `polr` method needs, are converted back to
#'   numbers. Their levels must be the response codes (`"0"`, `"1"`, ...).
#' @param cutoff Optional. Default `NULL`, no flagging. Either of:
#'   * The full result of [RMitemInfitCutoffMI()] made from the same
#'     `mids_object`. This enables the p-values (see `p_value`), and the
#'     caption reports the number of iterations.
#'   * Its `$item_cutoffs` data.frame alone, with columns `Item`,
#'     `infit_low` and `infit_high` (or `outfit_low` and `outfit_high` with
#'     `statistic = "outfit"`). Items are then flagged against the interval.
#'
#'   A result of [RMitemInfitCutoff()] gives an error: its simulations come
#'   from complete data, which vary less than the pooled statistic, so
#'   flags against them are too frequent. Either adds the columns
#'   `Infit_low`, `Infit_high` and `Flagged`. `Flagged` gives the direction
#'   of misfit: `"overfit"` (below 1, or below the interval), `"underfit"`
#'   (above) or `""` (no misfit).
#' @param p_value Logical or `NULL`. Whether to flag on bootstrap p-values
#'   computed from the simulated values in `cutoff`. `NULL` (default) uses
#'   them whenever `cutoff` is the full [RMitemInfitCutoffMI()] result, and
#'   flags against the interval otherwise. `TRUE` without the full result is
#'   an error. With `FALSE`, items are flagged against the interval, and a
#'   one-time message gives the family-wise error rate that implies, as in
#'   [RMitemInfit()].
#' @param correction Character. Correction of the p-values across items
#'   when they are used: `"fwer"` (default, Westfall-Young step-down,
#'   controls the family-wise error rate), `"fdr_bh"` or `"fdr_by"`
#'   (Benjamini-Hochberg or Benjamini-Yekutieli, control the false
#'   discovery rate), or `"none"`.
#' @param alpha Numeric in (0, 1). An item is flagged when its corrected
#'   p-value is below `alpha`. Default `0.05`. Used only with p-values.
#' @param output Character. `"kable"` (default) for a `knitr::kable()`
#'   table, or `"dataframe"`.
#' @param sort Optional. `sort = "infit"` (or `"outfit"`, matching
#'   `statistic`) sorts the rows by pooled MSQ, largest first. Other values
#'   leave the order unchanged.
#' @param statistic Character. Which conditional fit statistic to report
#'   and test: `"infit"` (default) or `"outfit"`. Both come from the same
#'   `iarm::out_infit()` call and the same simulations, and the column
#'   names, interval, p-values and `Flagged` follow the choice. The
#'   correction is applied across the k items for the chosen statistic.
#'   Testing both statistics and reporting whichever flags is a family of
#'   2k tests, larger than either call corrects for.
#'
#' @return
#' * `output = "kable"`: a `knitr_kable` table with the columns "Item",
#'   "Infit MSQ", "Infit SE" and "Relative location", and a caption with
#'   the number of imputations and the sample size. With `cutoff`, also
#'   "Infit low", "Infit high" and "Flagged", and with p-values "p" and
#'   "p (adj)".
#' * `output = "dataframe"`: a data.frame with the columns `Item`,
#'   `Infit_MSQ`, `Infit_SE` and `Relative_location`. With `cutoff`, also
#'   `Infit_low`, `Infit_high` and `Flagged` (after `Infit_SE`). With
#'   p-values, also `p_infit` (uncorrected two-sided p) and `padj_infit`
#'   (corrected p), before `Flagged`. `Flagged` then marks items with
#'   `padj_infit < alpha`, with the direction from `Infit_MSQ` relative
#'   to 1.
#'
#' With `statistic = "outfit"` the columns are named after it:
#' `Outfit_MSQ`, `Outfit_SE`, `Outfit_low`, `Outfit_high`, `p_outfit`,
#' `padj_outfit`.
#'
#' @details
#' For each of the `m` imputed datasets, the function:
#' \enumerate{
#'   \item Fits a Rasch model by CML via `psychotools::pcmodel()` (a
#'     dichotomous item is a 2-category partial credit model), consistent with
#'     \code{\link{RMitemInfit}} and the rest of the package.
#'   \item Computes conditional infit and outfit MSQ and their standard
#'     errors via `iarm::out_infit()`.
#'   \item Computes item locations (mean of the grand-mean-centred CML
#'     Andrich thresholds) and the mean WLE person location.
#' }
#'
#' The per-imputation estimates are then pooled using Rubin's rules:
#' \describe{
#'   \item{Pooled MSQ}{The mean of the `m` MSQ point estimates.}
#'   \item{Within-imputation variance}{The mean of the `m` squared standard
#'     errors.}
#'   \item{Between-imputation variance}{The sample variance of the `m` point
#'     estimates.}
#'   \item{Total variance}{Within + (1 + 1/m) * Between.}
#'   \item{Pooled SE}{The square root of the total variance.}
#' }
#'
#' Relative item location is the mean of per-imputation relative locations
#' (item location minus sample mean person location).
#'
#' **Bootstrap p-values.** The pooled MSQ of each item is compared with the
#' pooled MSQ of the simulated datasets in `cutoff$results`, which
#' [RMitemInfitCutoffMI()] imputed again with the same settings. The test
#' statistic, the two-sided p and the corrections are those of
#' [RMitemInfit()]. The uncorrected p can be no smaller than
#' `1 / (B + 1)` for B simulated datasets. In simulations (see
#' [RMitemInfitCutoffMI()]) the Westfall-Young corrected p-values held the
#' family-wise error rate at 5% for infit and outfit with `pmm`
#' imputation. The simulation study is reported at
#' \url{https://pgmj.github.io/rasch_book/chapters/infit-mi.html}.
#'
#' The decisions need not agree with those on the complete data. The
#' imputed values add noise to the pooled statistic, so with missing data
#' the test has less power than with complete data, and the items it flags
#' in a given dataset can differ from those a test on the complete data
#' would flag.
#'
#' \strong{Caveat on the pooled SE.} The within-imputation variance is the
#' squared conditional SE from `iarm::out_infit()`. Müller (2020)
#' showed that this asymptotic SE is an unreliable measure of uncertainty
#' for the conditional infit statistic, and Rubin's pooled SE inherits that
#' limitation. Read the SE column as a rough indication of the
#' variability between imputations, not as a standard error for
#' inference. For item misfit decisions, use the p-values.
#'
#' Imputed datasets in which the model cannot be fitted are dropped with a
#' warning. So are imputed datasets in which an item lacks its lowest or a
#' middle response category, which can happen with `polr`, `polyreg` or
#' `norm` imputation of a rare category. The warning names the items, since
#' the pooled results then come only from imputations that filled the
#' category. If every imputation lacks the category (as with `pmm` when the
#' observed data lack it), the function stops and names the item. If all
#' imputations fail, the function stops with an error. At least two
#' imputations must succeed to estimate the between-imputation variance.
#'
#' The \pkg{mice} and \pkg{iarm} packages must be installed (they are in
#' Suggests).
#'
#' @section Cutoff objects from earlier versions:
#' Before easyRasch2 1.5.0, [RMitemInfitCutoffMI()] stacked complete-data
#' simulations from each imputed dataset. Those simulations are too narrow
#' for the pooled statistic, so such an object gives no p-values: items are
#' flagged against its interval, with a message. Rerun
#' [RMitemInfitCutoffMI()] for p-values.
#'
#' @references
#' Johansson, M. (2026). Simulation-based cutoffs for conditional item fit in
#' Rasch models: Iterations, multiplicity correction, and decision stability.
#' *PsyArXiv*. \doi{10.31234/osf.io/7pqz4_v2}
#'
#' Müller, M. (2020). Item fit statistics for Rasch analysis: Can we trust
#' them? *Journal of Statistical Distributions and Applications*, 7(5).
#' \doi{10.1186/s40488-020-00108-7}
#'
#' @seealso [RMitemInfitCutoffMI()] for the simulations, [RMitemInfit()]
#'   for complete data.
#'
#' @export
#'
#' @examples
#' \donttest{
#' if (requireNamespace("mice", quietly = TRUE) &&
#'     requireNamespace("iarm", quietly = TRUE) &&
#'     requireNamespace("ggdist", quietly = TRUE)) {
#'   # Example data with about 10% of responses missing completely at random
#'   set.seed(42)
#'   mat <- matrix(sample(0:1, 200 * 8, replace = TRUE), nrow = 200, ncol = 8)
#'   mat[sample(length(mat), round(0.10 * length(mat)))] <- NA
#'   sim_data <- as.data.frame(mat)
#'   colnames(sim_data) <- paste0("Item", 1:8)
#'
#'   # Impute (use m = 5 or more in real analyses)
#'   imp <- mice::mice(sim_data, m = 2, method = "pmm", seed = 123,
#'                     printFlag = FALSE)
#'
#'   # Pooled infit table (no cutoffs)
#'   RMitemInfitMI(imp)
#'
#'   # Corrected p-values (use the default 400 iterations in real analyses)
#'   cutoff_mi <- RMitemInfitCutoffMI(imp, iterations = 20, parallel = FALSE,
#'                                    seed = 42)
#'   RMitemInfitMI(imp, cutoff = cutoff_mi)
#'
#'   # Outfit, as data.frame
#'   RMitemInfitMI(imp, cutoff = cutoff_mi, statistic = "outfit",
#'                 output = "dataframe")
#' }
#' }
RMitemInfitMI <- function(
  mids_object,
  cutoff = NULL,
  p_value = NULL,
  correction = c("fwer", "fdr_bh", "fdr_by", "none"),
  alpha = 0.05,
  output = "kable",
  sort,
  statistic = "infit"
) {
  # --- Check arguments and packages ------------------------------------------
  if (
    !is.null(p_value) &&
      (!is.logical(p_value) || length(p_value) != 1L || is.na(p_value))
  ) {
    stop("`p_value` must be NULL, TRUE or FALSE.", call. = FALSE)
  }
  if (!requireNamespace("mice", quietly = TRUE)) {
    stop(
      "Package 'mice' is required for RMitemInfitMI() but is not installed.\n",
      "Install it with: install.packages(\"mice\")",
      call. = FALSE
    )
  }
  if (!requireNamespace("iarm", quietly = TRUE)) {
    stop(
      "Package 'iarm' is required for RMitemInfitMI() but is not installed.\n",
      "Install it with: install.packages(\"iarm\")",
      call. = FALSE
    )
  }
  if (!inherits(mids_object, "mids")) {
    stop(
      "`mids_object` must be a 'mids' object as returned by mice::mice().",
      call. = FALSE
    )
  }

  output <- match.arg(output, c("kable", "dataframe"))
  correction <- match.arg(correction)
  statistic <- match.arg(statistic, c("infit", "outfit"))
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1) {
    stop("`alpha` must be a single number in (0, 1).", call. = FALSE)
  }

  # Column names follow the reported statistic, as in RMitemInfit().
  stat_title <- if (statistic == "outfit") "Outfit" else "Infit"
  msq_col <- paste0(stat_title, "_MSQ")
  se_col <- paste0(stat_title, "_SE")
  low_col <- paste0(stat_title, "_low")
  high_col <- paste0(stat_title, "_high")
  cut_low <- paste0(statistic, "_low")
  cut_high <- paste0(statistic, "_high")
  p_col <- paste0("p_", statistic)
  padj_col <- paste0("padj_", statistic)
  sim_col <- paste0(stat_title, "MSQ")

  # --- Validate and normalise cutoff ------------------------------------------
  cutoff_n_iter <- NULL
  cutoff_req_iter <- NULL
  cutoff_method <- NULL
  cutoff_hdci_width <- NULL
  cutoff_sample_n <- NULL
  cutoff_full <- NULL # full pipeline object (carries $results for p-values)
  cutoff_failures <- NULL
  legacy_cutoff <- FALSE
  if (!is.null(cutoff)) {
    if (
      is.list(cutoff) &&
        !is.data.frame(cutoff) &&
        "item_cutoffs" %in% names(cutoff)
    ) {
      # A complete-data null is narrower than the null of the pooled
      # statistic, so flags against it are too frequent (dev/infit_mi,
      # Stage 2: family-wise error 12-18% at a nominal 5%).
      if (is.null(cutoff$n_imputations)) {
        stop(
          "`cutoff` is a result of RMitemInfitCutoff(), made from complete ",
          "data. Its simulations vary less than the pooled statistic, so ",
          "items would be flagged too often. Use RMitemInfitCutoffMI() on ",
          "the mids object passed to RMitemInfitMI().",
          call. = FALSE
        )
      }
      if (identical(cutoff$null, "pipeline")) {
        cutoff_full <- cutoff
      } else {
        legacy_cutoff <- TRUE
      }
      cutoff_n_iter <- cutoff$actual_iterations
      cutoff_req_iter <- cutoff$requested_iterations
      cutoff_method <- cutoff$cutoff_method
      cutoff_hdci_width <- cutoff$hdci_width
      cutoff_sample_n <- cutoff$sample_n
      cutoff_failures <- cutoff$failures
      cutoff <- cutoff$item_cutoffs
    }
    if (!is.data.frame(cutoff)) {
      stop(
        "`cutoff` must be NULL, the return value of RMitemInfitCutoffMI(), ",
        "or its $item_cutoffs data.frame.",
        call. = FALSE
      )
    }
    required_cols <- c("Item", cut_low, cut_high)
    missing_cols <- setdiff(required_cols, names(cutoff))
    if (length(missing_cols) > 0L) {
      stop(
        "`cutoff` data.frame is missing required columns: ",
        paste(missing_cols, collapse = ", "),
        ".",
        call. = FALSE
      )
    }
  }

  # --- Resolve p_value --------------------------------------------------------
  have_sims <- !is.null(cutoff_full) && !is.null(cutoff_full$results)
  if (is.null(p_value)) {
    p_value <- have_sims
  }
  if (p_value) {
    if (!have_sims) {
      stop(
        "`p_value = TRUE` requires the full RMitemInfitCutoffMI() object ",
        "from easyRasch2 1.5.0 or later (it carries the simulated pooled ",
        "values in $results). A NULL cutoff, the bare $item_cutoffs ",
        "data.frame or an object from an earlier version is not sufficient.",
        call. = FALSE
      )
    }
    if (!is.null(cutoff_n_iter) && cutoff_n_iter < 400L) {
      # The requested count is left out: its message blames lost
      # iterations on unused categories, while here they can also fail in
      # mice(). The caption gives the breakdown.
      .notify_low_iterations(cutoff_n_iter, NULL,
                             fn = "RMitemInfitCutoffMI()",
                             correction = correction)
    }
  } else if (!is.null(cutoff)) {
    if (legacy_cutoff) {
      rlang::inform(
        c(
          paste0(
            "`cutoff` was made by RMitemInfitCutoffMI() before easyRasch2 ",
            "1.5.0, from complete-data simulations, so it gives no p-values."
          ),
          i = "Items are flagged against its interval. Rerun RMitemInfitCutoffMI() for p-values."
        ),
        .frequency = "once",
        .frequency_id = "easyRasch2_legacy_mi_cutoff"
      )
    }
    .notify_band_flagging(
      if (identical(cutoff_method, "quantile")) 0.95 else cutoff_hdci_width,
      nrow(cutoff),
      fn = "RMitemInfitCutoffMI()"
    )
  }

  # --- rgl workaround ---------------------------------------------------------
  old_rgl <- getOption("rgl.useNULL")
  options(rgl.useNULL = TRUE)
  on.exit(options(rgl.useNULL = old_rgl), add = TRUE)

  m <- mids_object$m

  # --- Compute fit on each imputed dataset ------------------------------------
  per_imp <- vector("list", m)
  n_failed <- 0L
  n_complete_first <- NULL
  # Category errors per imputation. With pmm, a category absent from the
  # observed data is absent from every imputation; polr, polyreg or norm can
  # fill a rare category in some imputations and not others.
  cat_errors <- list()

  item_names <- .mi_validate_structure(mids_object) # once, not per imputation
  if (!is.null(cutoff_full)) {
    .mi_check_cutoff_match(cutoff_full, mids_object, item_names)
  }

  for (i in seq_len(m)) {
    completed_data <- .mi_completed_to_numeric(
      mice::complete(mids_object, action = i)
    )

    result_i <- tryCatch(
      {
        validate_response_data(completed_data)

        data_mat <- as.matrix(completed_data)
        n_complete <- nrow(completed_data)

        # CML item parameters (psychotools; a dichotomous item is a 2-category
        # PCM) and WLE person locations, consistent with RMitemInfit() and the
        # rest of the package.
        fit <- .cml_fit(completed_data) # shared category check
        thr_list <- .center_thresholds(lapply(
          psychotools::threshpar(fit),
          as.numeric
        ))
        item_avg_locations <- vapply(thr_list, mean, numeric(1L))
        person_avg_location <- mean(
          .estimate_thetas(data_mat, thr_list, method = "WLE")$theta,
          na.rm = TRUE
        )

        relative_locations <- item_avg_locations - person_avg_location

        # Conditional infit and outfit
        cfit <- iarm::out_infit(fit)

        list(
          msq = as.numeric(if (statistic == "outfit") cfit$Outfit else cfit$Infit),
          se = as.numeric(if (statistic == "outfit") cfit$Outfit.se else cfit$Infit.se),
          relative_location = as.numeric(relative_locations),
          n_complete = n_complete
        )
      },
      error = function(e) {
        # Collected, and reported once after the loop.
        if (inherits(e, "easyRasch2_category_error")) {
          cat_errors[[length(cat_errors) + 1L]] <<- e
          return(NULL)
        }
        warning(
          sprintf(
            "Model fitting failed for imputation %d: %s",
            i,
            conditionMessage(e)
          ),
          call. = FALSE
        )
        NULL
      }
    )

    if (is.null(result_i)) {
      n_failed <- n_failed + 1L
      next
    }

    per_imp[[i]] <- result_i

    if (is.null(n_complete_first)) {
      n_complete_first <- result_i$n_complete
    }
  }

  # Every imputation lacked a category: the full message, with the remedy.
  if (length(cat_errors) == m) {
    stop(cat_errors[[1L]])
  }
  if (n_failed == m) {
    stop(
      "Model fitting failed for all ",
      m,
      " imputed datasets. ",
      "Check your data.",
      call. = FALSE
    )
  }

  # Imputed datasets have no missing values, so the sample is every row.
  .check_cutoff_sample(
    cutoff_sample_n,
    n_complete_first,
    "RMitemInfitCutoffMI()",
    policy = "rows per imputed dataset"
  )

  successful <- per_imp[!vapply(per_imp, is.null, logical(1L))]
  m_ok <- length(successful)

  cat_note <- if (length(cat_errors) > 0L) {
    counts <- table(unlist(lapply(cat_errors, `[[`, "items")))
    paste0(
      length(cat_errors), " of ", m, " imputed datasets lacked a response ",
      "category, so item thresholds could not be estimated in them (",
      paste0(names(counts), " in ", as.integer(counts), collapse = ", "),
      "). They were skipped, so the pooled results come only from ",
      "imputations that filled that category. Consider merging the sparse ",
      "category with an adjacent one."
    )
  }

  if (m_ok < 2L) {
    stop(
      "Only ",
      m_ok,
      " imputation(s) succeeded. At least 2 are required ",
      "to estimate between-imputation variance.",
      if (!is.null(cat_note)) paste0(" ", cat_note),
      call. = FALSE
    )
  }

  if (!is.null(cat_note)) {
    warning(cat_note, call. = FALSE)
  }
  if (n_failed > length(cat_errors)) {
    warning(
      sprintf(
        "%d of %d imputed datasets failed and were excluded.",
        n_failed - length(cat_errors),
        m
      ),
      call. = FALSE
    )
  }

  # --- Pool using Rubin's rules -----------------------------------------------
  msq_mat <- vapply(successful, `[[`, numeric(length(item_names)), "msq")
  se_mat <- vapply(successful, `[[`, numeric(length(item_names)), "se")
  loc_mat <- vapply(successful, `[[`, numeric(length(item_names)), "relative_location")
  # vapply drops to a vector with one item; keep items x imputations
  dim(msq_mat) <- dim(se_mat) <- dim(loc_mat) <- c(length(item_names), m_ok)

  pooled_msq <- rowMeans(msq_mat)
  within_var <- rowMeans(se_mat^2)
  between_var <- apply(msq_mat, 1, stats::var)
  pooled_se <- sqrt(within_var + (1 + 1 / m_ok) * between_var)
  pooled_location <- rowMeans(loc_mat)

  # --- Assemble result data.frame (unrounded; kable rounds for display) -------
  item_fit_table <- data.frame(
    Item = item_names,
    MSQ = pooled_msq,
    SE = pooled_se,
    Relative_location = pooled_location,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  names(item_fit_table)[2:3] <- c(msq_col, se_col)

  # --- Apply cutoff if provided -----------------------------------------------
  if (!is.null(cutoff)) {
    data_items <- item_fit_table$Item
    if (!setequal(data_items, cutoff$Item)) {
      stop(
        "Item names in `cutoff` do not match item names in `data`.\n",
        "  data items  : ",
        paste(data_items, collapse = ", "),
        "\n",
        "  cutoff items: ",
        paste(cutoff$Item, collapse = ", "),
        call. = FALSE
      )
    }
    idx_cut <- match(data_items, cutoff$Item)
    item_fit_table[[low_col]] <- cutoff[[cut_low]][idx_cut]
    item_fit_table[[high_col]] <- cutoff[[cut_high]][idx_cut]
    # Flagged labels the misfit direction: pooled MSQ below the range =
    # overfit, above = underfit, "" within range.
    item_fit_table$Flagged <- ifelse(
      item_fit_table[[msq_col]] < item_fit_table[[low_col]],
      "overfit",
      ifelse(
        item_fit_table[[msq_col]] > item_fit_table[[high_col]],
        "underfit",
        ""
      )
    )
    col_order <- c("Item", msq_col, se_col, low_col, high_col, "Flagged",
                   "Relative_location")

    if (p_value) {
      sim_res <- cutoff_full$results
      if (!setequal(data_items, unique(sim_res$Item))) {
        stop(
          "Item names in the cutoff simulations ($results) do not match ",
          "`mids_object`.",
          call. = FALSE
        )
      }
      sim_mat <- tapply(
        sim_res[[sim_col]],
        list(sim_res$iteration, sim_res$Item),
        function(x) x[1L]
      )
      observed <- stats::setNames(item_fit_table[[msq_col]], data_items)
      pv <- .bootstrap_pvalues(observed, sim_mat, correction = correction)
      idx <- match(data_items, pv$name)
      item_fit_table[[p_col]] <- pv$p[idx]
      item_fit_table[[padj_col]] <- pv$padj[idx]
      sig <- item_fit_table[[padj_col]] < alpha
      item_fit_table$Flagged <- ifelse(
        is.na(sig) | !sig,
        "",
        ifelse(item_fit_table[[msq_col]] > 1, "underfit", "overfit")
      )
      col_order <- c("Item", msq_col, se_col, low_col, high_col, p_col,
                     padj_col, "Flagged", "Relative_location")
    }
    item_fit_table <- item_fit_table[, col_order]
  }

  # --- Sort if requested ------------------------------------------------------
  if (!missing(sort) && identical(sort, statistic)) {
    item_fit_table <- item_fit_table[
      order(item_fit_table[[msq_col]], decreasing = TRUE),
    ]
  }
  rownames(item_fit_table) <- NULL

  # --- Return -----------------------------------------------------------------
  if (output == "dataframe") {
    return(item_fit_table)
  }

  item_fit_table <- .round_display(
    item_fit_table,
    stats::setNames(
      c(3, 3, 3, 3, 4, 4, 2),
      c(msq_col, se_col, low_col, high_col, p_col, padj_col, "Relative_location")
    )
  )

  base_caption <- paste0(
    "Pooled MSQ values from ",
    m_ok,
    " imputations (Rubin's rules). ",
    .n_caption(
      n_complete_first,
      n_complete_first,
      paste0("missing values imputed, m = ", m_ok)
    ),
    " per imputed dataset."
  )

  if (p_value) {
    kbl_colnames <- c("Item", paste(stat_title, "MSQ"), paste(stat_title, "SE"),
                      paste(stat_title, "low"), paste(stat_title, "high"),
                      "p", "p (adj)", "Flagged", "Relative location")
    kbl_caption <- paste0(
      base_caption,
      " Two-sided bootstrap p-values from ",
      cutoff_n_iter,
      " simulated datasets, each imputed again with the same mice settings",
      " and pooled. Multiplicity correction: ",
      .correction_label(correction),
      ". Flagged on the corrected p-value at alpha = ",
      alpha,
      ". p-values cannot be smaller than 1/(",
      cutoff_n_iter,
      "+1) = ",
      .fmt_small(1 / (cutoff_n_iter + 1)),
      ".",
      if (cutoff_n_iter < 400L) {
        paste0(
          " This is below the recommended 400. ",
          .error_rate_sentence(correction, "any"),
          " Decisions depend on the seed."
        )
      } else {
        ""
      },
      .mi_attrition_clause(cutoff_n_iter, cutoff_req_iter, cutoff_failures),
      " Flagged: underfit (",
      statistic,
      " > 1) / overfit (",
      statistic,
      " < 1)."
    )
  } else if (is.null(cutoff)) {
    kbl_colnames <- c("Item", paste(stat_title, "MSQ"), paste(stat_title, "SE"),
                      "Relative location")
    kbl_caption <- base_caption
  } else {
    kbl_colnames <- c("Item", paste(stat_title, "MSQ"), paste(stat_title, "SE"),
                      paste(stat_title, "low"), paste(stat_title, "high"),
                      "Flagged", "Relative location")
    cutoff_caption <- if (!is.null(cutoff_n_iter)) {
      method_label <- .format_cutoff_method_label(cutoff_method, cutoff_hdci_width)
      paste0(
        " Cutoff values based on ",
        cutoff_n_iter,
        " simulated datasets",
        if (!is.null(method_label)) paste0(" (", method_label, ")"),
        "."
      )
    } else {
      " Simulation-based cutoff values applied."
    }
    kbl_caption <- paste0(
      base_caption,
      cutoff_caption,
      " Flagged: overfit = ",
      statistic,
      " below range, underfit = above range.",
      .band_error_clause(
        if (identical(cutoff_method, "quantile")) 0.95 else cutoff_hdci_width,
        nrow(item_fit_table)
      ),
      .mi_attrition_clause(cutoff_n_iter, cutoff_req_iter, cutoff_failures)
    )
  }

  knitr::kable(
    item_fit_table,
    format = "pipe",
    col.names = kbl_colnames,
    caption = kbl_caption
  )
}

# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

#' Warn when a cutoff was made from another imputation
#'
#' The null of RMitemInfitCutoffMI() repeats one imputation: its `m`,
#' number of iterations, methods and missingness pattern. A cutoff made from
#' a different `mids` object gives p-values for another pipeline, so this
#' names what differs. A warning, as for a sample-size mismatch in
#' `.check_cutoff_sample()`.
#'
#' @param cutoff The full RMitemInfitCutoffMI() result.
#' @param mids_object The `mids` object passed to RMitemInfitMI().
#' @param item_names Item names of `mids_object`.
#' @return Invisibly `NULL`.
#' @noRd
.mi_check_cutoff_match <- function(cutoff, mids_object, item_names) {
  diffs <- character(0)
  if (!is.null(cutoff$n_imputations) &&
        !isTRUE(cutoff$n_imputations == mids_object$m)) {
    diffs <- c(diffs, sprintf("m (%s in the cutoff, %s here)",
                              cutoff$n_imputations, mids_object$m))
  }
  if (!is.null(cutoff$maxit) && !isTRUE(cutoff$maxit == mids_object$iteration)) {
    diffs <- c(diffs, sprintf("mice iterations (%s in the cutoff, %s here)",
                              cutoff$maxit, mids_object$iteration))
  }
  if (!is.null(cutoff$imputation_method)) {
    here <- mids_object$method[item_names]
    there <- cutoff$imputation_method[item_names]
    if (!identical(unname(here), unname(there))) {
      diffs <- c(diffs, "the imputation method of at least one item")
    }
  }
  if (!is.null(cutoff$n_missing)) {
    here <- colSums(mids_object$where[, item_names, drop = FALSE])
    there <- cutoff$n_missing[item_names]
    if (!identical(unname(as.numeric(here)), unname(as.numeric(there)))) {
      diffs <- c(diffs, "the number of missing responses per item")
    }
  }
  if (length(diffs) > 0L) {
    warning(
      "`cutoff` was made from a different imputation than `mids_object`: ",
      paste(diffs, collapse = ", "), ". Its null repeats that imputation, ",
      "so the p-values do not apply here. Rerun RMitemInfitCutoffMI() on ",
      "`mids_object`.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Caption clause for simulated datasets lost in the imputation pipeline
#'
#' Like `.attrition_clause()`, but names why the iterations were lost:
#' a simulated item without a response category, a failed `mice()` call, or
#' fewer than two fitted imputations. Falls back to `.attrition_clause()`
#' for cutoff objects without a `failures` breakdown.
#'
#' @param actual,requested Usable and requested iterations.
#' @param failures Named integer vector from RMitemInfitCutoffMI(), or NULL.
#' @return A string starting with a space, or `NULL`.
#' @noRd
.mi_attrition_clause <- function(actual, requested, failures) {
  if (is.null(failures)) {
    return(.attrition_clause(actual, requested))
  }
  if (is.null(requested) || is.null(actual) || !is.finite(requested) ||
        !is.finite(actual) || actual >= requested) {
    return(NULL)
  }
  labels <- c(
    validation = "lacked a response category",
    mice = "failed in mice()",
    fit = "had fewer than two imputed datasets that could be fitted"
  )
  failures <- failures[names(labels)]
  failures <- failures[!is.na(failures) & failures > 0L]
  why <- paste0(failures, " ", labels[names(failures)], collapse = ", ")
  paste0(
    " ", requested - actual, " of the ", requested, " simulated datasets ",
    "could not be used (", why, "), so the results above rest on ", actual,
    ". Raise `iterations` to recover the intended number."
  )
}
