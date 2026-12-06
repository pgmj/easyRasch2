#' Simulation-based infit MSQ null for multiply imputed data
#'
#' The counterpart of [RMitemInfitCutoff()] for data imputed with the
#' \pkg{mice} package. Each iteration repeats the whole analysis: it
#' simulates a dataset from the fitted Rasch model, deletes the cells that
#' are missing in the real data, imputes it again with the same \pkg{mice}
#' settings and pools infit and outfit over the imputations. The pooled
#' values form the null distribution of the pooled statistic, imputation
#' included, which [RMitemInfitMI()] uses for corrected p-values.
#'
#' @param mids_object A `mids` object from `mice::mice()`. Each completed
#'   dataset must contain only the item response columns, with no ID,
#'   grouping or auxiliary variables. Items are scored from 0. Items
#'   imputed as factors, as the `polr` method needs, are converted back to
#'   numbers. Their levels must be the response codes (`"0"`, `"1"`, ...).
#'   The object must come from a `mice()` run with at least one iteration,
#'   since its settings are reused (see Details).
#' @param iterations Integer. Number of simulated datasets, each imputed
#'   `m` times and pooled. Default `400`. See the section on run time.
#' @param parallel Logical. Run the iterations in parallel via \pkg{mirai}.
#'   Default `TRUE`.
#' @param n_cores Integer or `NULL`. Number of parallel workers. When
#'   `NULL`, `getOption("mc.cores")` is used, and without it the function
#'   runs sequentially with a warning.
#' @param verbose Logical. Show a progress bar. Default `FALSE`.
#' @param seed Integer or `NULL`. Random seed for reproducibility. See
#'   [easyRasch2-reproducibility] for what this guarantees and how it
#'   interacts with `parallel`.
#' @param cutoff_method Character. How the interval per item is computed
#'   from the simulated pooled values: `"hdci"` (default), the
#'   highest-density continuous interval from `ggdist::hdci()` (needs
#'   \pkg{ggdist}), or `"quantile"`, the 2.5th to 97.5th percentiles.
#' @param hdci_width Numeric. Width of the interval with
#'   `cutoff_method = "hdci"`. Default `0.95`, as in [RMitemInfitCutoff()].
#'   Ignored with `"quantile"`.
#'
#' @return A list like that of [RMitemInfitCutoff()], which
#'   [RMitemInfitMI()] and [RMitemInfitPlot()] accept, with:
#' \describe{
#'   \item{`results`}{data.frame with the columns `iteration`, `Item`,
#'     `InfitMSQ` and `OutfitMSQ`, one row per item and simulated dataset.
#'     The values are pooled: the mean over the `m` imputations of that
#'     simulated dataset.}
#'   \item{`item_cutoffs`}{data.frame with the interval per item: `Item`,
#'     `infit_low`, `infit_high`, `outfit_low`, `outfit_high`, computed by
#'     `cutoff_method`.}
#'   \item{`actual_iterations`}{Number of simulated datasets that could be
#'     used, the number to report.}
#'   \item{`requested_iterations`}{The `iterations` argument.}
#'   \item{`failures`}{Named integer vector: how many iterations were lost
#'     because a simulated item lacked a response category
#'     (`validation`), because `mice()` failed (`mice`), or because fewer
#'     than two imputations could be fitted (`fit`). `fit` includes
#'     imputed datasets in which an item lacks a category, which can happen
#'     when the deleted cells held all of an item's responses in that
#'     category.}
#'   \item{`sample_n`}{Number of rows (respondents) per imputed dataset.}
#'   \item{`sample_n_total`, `sample_has_na`}{As in [RMitemInfitCutoff()]:
#'     `sample_n` and `FALSE`, since imputed datasets drop no one.}
#'   \item{`sample_summary`}{Summary of the WLE person locations in the
#'     first completed dataset.}
#'   \item{`item_names`}{Item names.}
#'   \item{`cutoff_method`}{`"hdci"` or `"quantile"`.}
#'   \item{`hdci_width`}{The HDCI width (used only with `"hdci"`).}
#'   \item{`n_imputations`}{`m`, the number of imputations per simulated
#'     dataset.}
#'   \item{`maxit`}{Number of \pkg{mice} iterations per imputation, taken
#'     from `mids_object`.}
#'   \item{`imputation_method`}{The \pkg{mice} method per item.}
#'   \item{`n_missing`}{Number of missing responses per item in
#'     `mids_object`, the pattern the null was simulated with.}
#'   \item{`null`}{`"pipeline"`: the values are pooled over re-imputed
#'     simulated datasets. Objects made before easyRasch2 1.5.0 lack it.}
#'   \item{`dgp`}{`"resample"`.}
#' }
#'
#' @details
#' Each iteration does what the analysis did:
#' \enumerate{
#'   \item Picks one of the `m` completed datasets at random, takes its CML
#'     item thresholds and WLE person locations, and simulates a complete
#'     dataset of the same size by resampling the locations, as
#'     [RMitemInfitCutoff()] does. A simulated dataset in which an item
#'     lacks a response category is discarded.
#'   \item Sets the cells that were missing in the real data
#'     (`mids_object$where`) to `NA`.
#'   \item Imputes it with `mice::mice()`, using the settings stored in
#'     `mids_object`: `m`, `method`, `predictorMatrix` (or `formulas`),
#'     `visitSequence`, `blocks`, `post`, `blots`, `ignore`, and its number
#'     of iterations as `maxit`. Arguments passed on to the imputation
#'     methods, such as `donors = 3`, are taken from the `mice()` call
#'     stored in the object and evaluated where `RMitemInfitCutoffMI()` is
#'     called. For an object continued with `mice::mice.mids()`, only the
#'     arguments of the last call are stored, and only those are reused.
#'   \item Computes the conditional infit and outfit MSQ in each completed
#'     dataset and averages them over the imputations, as
#'     [RMitemInfitMI()] does with the real data.
#' }
#'
#' Imputation changes the pooled statistic: it varies more than infit on
#' complete data, and the imputation model can move it. A null simulated
#' from complete data, or one simulated within each completed dataset, has
#' neither property, and its corrected p-values reject too often. The
#' rebuilt null carries both. In simulations with `pmm`, `m = 5` and 25%
#' missing responses, missing completely at random or at random given a
#' fully observed item, the family-wise error rate of the Westfall-Young
#' corrected p-values in [RMitemInfitMI()] was at the nominal 5%, for infit
#' and for outfit. Other imputation methods were not checked for error
#' rates, nor were stronger missing-at-random mechanisms or missingness
#' that depends on the missing values themselves. The simulation study,
#' including power by imputation method, is reported at
#' \url{https://pgmj.github.io/rasch_book/chapters/infit-mi.html}.
#'
#' The missingness pattern is reused as it is, so in every simulated
#' dataset the same respondents miss the same items, whatever their
#' simulated responses. Auxiliary variables in the imputation model are not
#' supported, since the null would have to simulate them too.
#'
#' The \pkg{mice} and \pkg{iarm} packages must be installed (they are in
#' Suggests).
#'
#' @section Run time:
#' Each iteration imputes a simulated dataset `m` times and fits the model
#' to every completed dataset, so the run time is roughly `iterations`
#' times one call to `mice()` plus `m` model fits. Most of it is `mice()`,
#' whose cost grows faster than the number of items and slowly with the
#' number of respondents. In the simulations above, the default 400
#' iterations took about 1.5 minutes on one core for 9 items with four
#' categories and 250 respondents, about 2 minutes for 500 respondents,
#' and about 4.5 minutes for 20 dichotomous items and 250 respondents
#' (`pmm`, `m = 5`, `maxit = 5`). [RMitemInfitCutoff()] takes seconds for
#' the same data. The time drops with the number of parallel workers. A
#' predictor matrix from `mice::quickpred()` makes each `mice()` call
#' cheaper on long scales, and the null uses whatever imputation model
#' `mids_object` holds.
#'
#' Fewer iterations (100 to 200) kept the error rate in the simulations,
#' but give p-values that vary more between seeds. Use them to explore,
#' and the default or more before reporting, in particular when an item's
#' p-value is close to `alpha`.
#'
#' @references
#' Johansson, M. (2026). Simulation-based cutoffs for conditional item fit in
#' Rasch models: Iterations, multiplicity correction, and decision stability.
#' *PsyArXiv*. \doi{10.31234/osf.io/7pqz4_v2}
#'
#' @seealso [RMitemInfitMI()] for the pooled test, [RMitemInfitPlot()] to
#'   plot the simulated values, [RMitemInfitCutoff()] for complete data.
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
#'   # Null of the pooled statistic. Each iteration runs mice() once, so
#'   # this is slow. Use the default 400 iterations in real analyses.
#'   cutoff_mi <- RMitemInfitCutoffMI(imp, iterations = 20, parallel = FALSE,
#'                                    seed = 42)
#'   cutoff_mi$item_cutoffs
#'
#'   # Corrected p-values with RMitemInfitMI()
#'   RMitemInfitMI(imp, cutoff = cutoff_mi)
#' }
#' }
RMitemInfitCutoffMI <- function(
  mids_object,
  iterations = 400,
  parallel = TRUE,
  n_cores = NULL,
  verbose = FALSE,
  seed = NULL,
  cutoff_method = "hdci",
  hdci_width = 0.95
) {
  # Extra mice() arguments recorded in mids_object$call (donors = 3, say)
  # are evaluated where the caller would have evaluated them.
  caller_env <- parent.frame()
  .check_iterations(iterations)

  # --- Check packages and input ----------------------------------------------
  if (!requireNamespace("mice", quietly = TRUE)) {
    stop(
      "Package 'mice' is required for RMitemInfitCutoffMI() but is not installed.\n",
      "Install it with: install.packages(\"mice\")",
      call. = FALSE
    )
  }
  if (!requireNamespace("iarm", quietly = TRUE)) {
    stop(
      "Package 'iarm' is required for RMitemInfitCutoffMI() but is not installed.\n",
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

  cutoff_method <- match.arg(cutoff_method, c("hdci", "quantile"))
  if (cutoff_method == "hdci" && !requireNamespace("ggdist", quietly = TRUE)) {
    stop(
      "Package 'ggdist' is required when cutoff_method = \"hdci\" but is not installed.\n",
      "Install it with: install.packages(\"ggdist\")\n",
      "Alternatively, use cutoff_method = \"quantile\" to avoid this dependency.",
      call. = FALSE
    )
  }

  # The null re-imputes with the settings stored in the mids object. One
  # with no iterations was not made by the imputation that was analysed
  # (mice::as.mids() gives iteration = 0 and mice's default methods), and
  # re-imputing with maxit = 0 would leave only mice's starting values.
  if (is.null(mids_object$iteration) || mids_object$iteration < 1L) {
    stop(
      "`mids_object` records no mice iterations (iteration = 0), as with a ",
      "mids made by mice::as.mids(). The simulations impute again with the ",
      "settings of the imputation that was analysed, so pass the mids ",
      "object returned by mice::mice().",
      call. = FALSE
    )
  }

  item_names <- .mi_validate_structure(mids_object)
  m <- mids_object$m
  # Before the model fits, so an argument that cannot be recovered stops
  # the function at once.
  mice_args <- .mi_mice_settings(mids_object, caller_env)

  old_rgl <- getOption("rgl.useNULL")
  options(rgl.useNULL = TRUE)
  on.exit(options(rgl.useNULL = old_rgl), add = TRUE)

  # --- Generating models, one per completed dataset ---------------------------
  # CML thresholds and WLE locations, as RMitemInfitCutoff() builds them.
  # A completed dataset that cannot give a model is left out.
  pool_errors <- character(0)
  pools <- lapply(seq_len(m), function(j) {
    completed <- .mi_completed_to_numeric(mice::complete(mids_object, j))
    tryCatch(
      {
        validate_response_data(completed)
        .wle_theta_pool(as.matrix(completed))
      },
      error = function(e) {
        pool_errors[[length(pool_errors) + 1L]] <<- conditionMessage(e)
        NULL
      }
    )
  })
  usable <- !vapply(pools, is.null, logical(1L))
  if (!any(usable)) {
    stop(
      "No completed dataset could be fitted to simulate from: ",
      pool_errors[[1L]],
      call. = FALSE
    )
  }
  if (!all(usable)) {
    warning(
      sprintf(
        "%d of %d completed datasets could not be fitted and are not used to simulate from: %s",
        sum(!usable), m, pool_errors[[1L]]
      ),
      call. = FALSE
    )
  }
  sample_summary_first <- summary(pools[usable][[1L]]$thetas)
  pools <- pools[usable]

  # --- Settings passed to each iteration --------------------------------------
  data_cols <- mids_object$data
  is_fac <- vapply(data_cols, is.factor, logical(1L))
  setup <- list(
    pools = pools,
    where = mids_object$where[, item_names, drop = FALSE],
    item_names = item_names,
    factor_levels = lapply(data_cols[is_fac], levels),
    factor_ordered = vapply(data_cols[is_fac], is.ordered, logical(1L)),
    mice_args = mice_args
  )

  # --- Parallel setup (as RMitemInfitCutoff()) --------------------------------
  use_parallel <- parallel && requireNamespace("mirai", quietly = TRUE)
  if (parallel && !use_parallel) {
    message(
      "Install 'mirai' package for parallel processing: install.packages(\"mirai\")"
    )
    message("Running sequentially...")
  }
  if (use_parallel) {
    if (is.null(n_cores)) {
      n_cores <- getOption("mc.cores")
    }
    if (is.null(n_cores)) {
      warning(
        paste0(
          "For parallel processing, specify n_cores or set options(mc.cores = N).\n",
          "(Use `parallel::detectCores()` to see how many cores are available.)\n",
          "Falling back to sequential (single core) processing."
        ),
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

  results_raw <- if (use_parallel) {
    .run_mi_pipeline_parallel(sim_seeds, setup, n_cores, verbose)
  } else {
    .run_mi_pipeline_sequential(sim_seeds, setup, verbose)
  }

  # --- Collect ----------------------------------------------------------------
  ok <- vapply(results_raw, is.list, logical(1L))
  reasons <- vapply(results_raw[!ok], function(x) {
    r <- attr(x, "reason")
    if (is.null(r)) "fit" else r
  }, character(1L))
  failures <- vapply(
    c("validation", "mice", "fit"),
    function(r) sum(reasons == r),
    integer(1L)
  )

  if (!any(ok)) {
    stop(
      .all_sims_failed_message(
        as.matrix(.mi_completed_to_numeric(mice::complete(mids_object, 1L))),
        detail = paste0(
          "Failures: ",
          paste0(names(failures), " ", failures, collapse = ", "),
          ". Check your data and the imputation model."
        )
      ),
      call. = FALSE
    )
  }

  successful <- results_raw[ok]
  actual_iterations <- length(successful)
  k <- length(item_names)
  results_df <- data.frame(
    iteration = rep(seq_len(actual_iterations), each = k),
    Item = rep(item_names, times = actual_iterations),
    InfitMSQ = unlist(lapply(successful, `[[`, "infit"), use.names = FALSE),
    OutfitMSQ = unlist(lapply(successful, `[[`, "outfit"), use.names = FALSE),
    stringsAsFactors = FALSE
  )

  list(
    results = results_df,
    item_cutoffs = .mi_item_cutoffs(results_df, item_names, cutoff_method, hdci_width),
    actual_iterations = actual_iterations,
    requested_iterations = iterations,
    failures = failures,
    sample_n = nrow(setup$where),
    # Imputed datasets are complete, so no respondent is dropped.
    sample_n_total = nrow(setup$where),
    sample_has_na = FALSE,
    sample_summary = sample_summary_first,
    item_names = item_names,
    cutoff_method = cutoff_method,
    hdci_width = hdci_width,
    n_imputations = m,
    maxit = mids_object$iteration,
    imputation_method = mids_object$method[item_names],
    # The missingness pattern the null was simulated with, so that
    # RMitemInfitMI() can tell a cutoff made from another mids object.
    n_missing = colSums(setup$where),
    null = "pipeline",
    dgp = "resample"
  )
}

# ---------------------------------------------------------------------------
# Internal: the mice() settings of the analysed imputation
# ---------------------------------------------------------------------------

#' The `mice()` arguments that repeat the imputation in `mids_object`
#'
#' Everything a `mids` object stores about how it was imputed: `m`, the
#' number of iterations, `method`, `blocks`, `visitSequence`, `post`,
#' `blots` and `ignore`, plus `formulas` when any block was specified by a
#' formula and `predictorMatrix` otherwise (mice builds one from the other).
#' Arguments passed through `...` to the imputation methods (`donors`,
#' `ridge`, `matchtype` and so on) are stored only in `mids_object$call`,
#' so they are taken from there and evaluated in `env`. If one cannot be
#' evaluated the function stops, since the null would otherwise impute with
#' different settings without saying so.
#'
#' @param mids_object A `mids` object.
#' @param env Environment to evaluate extra call arguments in.
#' @return A named list of `mice()` arguments.
#' @noRd
.mi_mice_settings <- function(mids_object, env) {
  args <- list(
    m = mids_object$m,
    method = mids_object$method,
    visitSequence = mids_object$visitSequence,
    blocks = mids_object$blocks,
    post = mids_object$post,
    blots = mids_object$blots,
    ignore = mids_object$ignore,
    maxit = mids_object$iteration
  )
  if (any(mids_object$calltype == "formula")) {
    args$formulas <- mids_object$formulas
  } else {
    args$predictorMatrix <- mids_object$predictorMatrix
  }

  cl <- mids_object$call
  if (!is.call(cl)) {
    return(args)
  }
  fn <- sub("^.*::", "", paste(deparse(cl[[1L]]), collapse = ""))
  supplied <- setdiff(names(as.list(cl))[-1L], "")
  if (identical(fn, "mice.mids")) {
    # A continued imputation records only the continuation's call. Arguments
    # of the first mice() call are lost, and mice.mids() does not reuse them
    # either, so nothing is left to recover beyond what the object stores.
    extra <- setdiff(supplied, c(names(formals(mice::mice.mids)),
                                 names(formals(mice::mice))))
  } else if (identical(fn, "mice")) {
    extra <- setdiff(supplied, names(formals(mice::mice)))
  } else {
    extra <- character(0)
    rlang::warn(
      paste0(
        "`mids_object` was made by ", fn, "(), not mice(). Its stored ",
        "settings are reused, but any extra arguments to the imputation ",
        "methods in that call are not."
      )
    )
  }
  failed <- character(0)
  for (nm in extra) {
    val <- tryCatch(eval(cl[[nm]], env), error = function(e) {
      failed[[length(failed) + 1L]] <<- nm
      NULL
    })
    if (!nm %in% failed) {
      args[nm] <- list(val)
    }
  }
  if (length(failed) > 0L) {
    stop(
      "The mice() call that made `mids_object` has arguments that cannot be ",
      "evaluated here: ", paste(failed, collapse = ", "), ". The simulations ",
      "impute again with the same settings, so make the objects they refer ",
      "to available where RMitemInfitCutoffMI() is called.",
      call. = FALSE
    )
  }
  args
}

# ---------------------------------------------------------------------------
# Internal: interval per item from the simulated values
# ---------------------------------------------------------------------------

#' Interval per item from simulated infit and outfit values
#'
#' @param results_df data.frame with `Item`, `InfitMSQ`, `OutfitMSQ`.
#' @param item_names Item order of the output.
#' @param cutoff_method `"hdci"` or `"quantile"`.
#' @param hdci_width Width for `"hdci"`.
#' @return data.frame with `Item`, `infit_low`, `infit_high`, `outfit_low`,
#'   `outfit_high`.
#' @noRd
.mi_item_cutoffs <- function(results_df, item_names, cutoff_method, hdci_width) {
  interval <- function(x) {
    if (cutoff_method == "hdci") {
      h <- ggdist::hdci(x, .width = hdci_width)
      c(h[1L, 1L], h[1L, 2L])
    } else {
      as.numeric(stats::quantile(x, c(0.025, 0.975), na.rm = TRUE))
    }
  }
  out <- do.call(rbind, lapply(item_names, function(item) {
    sub <- results_df[results_df$Item == item, ]
    infit <- interval(sub$InfitMSQ)
    outfit <- interval(sub$OutfitMSQ)
    data.frame(
      Item = item,
      infit_low = infit[1L],
      infit_high = infit[2L],
      outfit_low = outfit[1L],
      outfit_high = outfit[2L],
      stringsAsFactors = FALSE
    )
  }))
  rownames(out) <- NULL
  out
}

# ---------------------------------------------------------------------------
# Internal: one iteration of the imputation pipeline
# ---------------------------------------------------------------------------

#' Simulate, mask, re-impute and pool one dataset
#'
#' @param seed Integer seed for this iteration.
#' @param setup List built by `RMitemInfitCutoffMI()`: generating models
#'   (`pools`), the missingness pattern (`where`), item names, factor
#'   coding of the items, and the `mice()` arguments.
#' @return A list with the pooled `infit` and `outfit` per item, or a
#'   character message with a `reason` attribute (`"validation"`, `"mice"`
#'   or `"fit"`) when the iteration cannot be used.
#' @noRd
.run_mi_pipeline_replicate <- function(seed, setup) {
  # The RNG kind is pinned, as in run_single_infit_sim(), so the parallel and
  # sequential paths draw the same stream from the same seed.
  set.seed(
    seed,
    kind = "Mersenne-Twister",
    normal.kind = "Inversion",
    sample.kind = "Rejection"
  )
  fail <- function(reason, msg) structure(msg, reason = reason)
  items <- setup$item_names
  n <- nrow(setup$where)
  k <- length(items)

  # 1. Simulate a complete dataset from a randomly chosen generating model.
  pool <- setup$pools[[sample.int(length(setup$pools), 1L)]]
  n_cat <- lengths(pool$thr_list) + 1L
  dich <- all(n_cat == 2L)
  th <- pool$thetas[sample.int(length(pool$thetas), n, replace = TRUE)]
  sim <- tryCatch(
    {
      s <- if (dich) {
        psychotools::rrm(theta = th, beta = unlist(pool$thr_list, use.names = FALSE))$data
      } else {
        sim_partial_score(pool$thr_list, th)
      }
      s <- as.matrix(s)
      colnames(s) <- items
      s
    },
    error = function(e) NULL
  )
  if (is.null(sim)) {
    return(fail("validation", "simulation failed"))
  }

  # Same validation as RMitemInfitCutoff(): an estimable refit needs every
  # category of every item (8 positive responses for a dichotomous item).
  valid <- if (dich) {
    all(colSums(sim) >= 8L)
  } else {
    all(vapply(
      seq_len(k),
      function(j) all(tabulate(sim[, j] + 1L, n_cat[j]) > 0L),
      logical(1L)
    ))
  }
  if (!valid) {
    return(fail("validation", "not all categories represented"))
  }

  # 2. Delete the cells that are missing in the real data.
  sim[setup$where] <- NA
  sim <- as.data.frame(sim)
  for (nm in names(setup$factor_levels)) {
    sim[[nm]] <- factor(
      sim[[nm]],
      levels = setup$factor_levels[[nm]],
      ordered = setup$factor_ordered[[nm]]
    )
  }

  # 3. Impute again with the analyst's settings. mice() calls set.seed()
  # with the seed it is given, so it gets a new one drawn from this
  # iteration's stream. Passing `seed` itself would restart the stream and
  # reuse the random numbers that drew the data above. Warnings from mice
  # were already shown for the real data, so they are not repeated here.
  mice_seed <- sample.int(.Machine$integer.max, 1L)
  mb <- tryCatch(
    suppressWarnings(do.call(
      mice::mice,
      c(list(data = sim, printFlag = FALSE, seed = mice_seed), setup$mice_args)
    )),
    error = function(e) NULL
  )
  if (is.null(mb)) {
    return(fail("mice", "mice() failed"))
  }

  # 4. Pool infit and outfit over the completed datasets.
  per_imp <- lapply(seq_len(mb$m), function(j) {
    tryCatch(
      {
        completed <- .mi_completed_to_numeric(mice::complete(mb, j))
        cf <- iarm::out_infit(.cml_fit(completed))
        list(infit = as.numeric(cf$Infit), outfit = as.numeric(cf$Outfit))
      },
      error = function(e) NULL
    )
  })
  ok <- !vapply(per_imp, is.null, logical(1L))
  if (sum(ok) < 2L) {
    return(fail("fit", "fewer than two imputations could be fitted"))
  }
  list(
    infit = rowMeans(vapply(per_imp[ok], `[[`, numeric(k), "infit")),
    outfit = rowMeans(vapply(per_imp[ok], `[[`, numeric(k), "outfit"))
  )
}

#' Run the pipeline iterations sequentially
#' @noRd
.run_mi_pipeline_sequential <- function(sim_seeds, setup, verbose = FALSE) {
  n_iter <- length(sim_seeds)
  if (verbose) {
    pb <- utils::txtProgressBar(min = 0, max = n_iter, style = 3)
    on.exit(close(pb), add = TRUE)
  }
  results <- vector("list", n_iter)
  for (b in seq_len(n_iter)) {
    results[[b]] <- .run_mi_pipeline_replicate(sim_seeds[b], setup)
    if (verbose) {
      utils::setTxtProgressBar(pb, b)
    }
  }
  results
}

#' Run the pipeline iterations in parallel via mirai
#' @noRd
.run_mi_pipeline_parallel <- function(sim_seeds, setup, n_cores, verbose = FALSE) {
  n_iter <- length(sim_seeds)
  mirai::daemons(n_cores)
  on.exit(mirai::daemons(0), add = TRUE)
  if (verbose) {
    message(sprintf("Starting %d daemons...", n_cores))
    pb <- utils::txtProgressBar(min = 0, max = n_iter, style = 3)
    on.exit(close(pb), add = TRUE)
  }

  tasks <- lapply(seq_len(n_iter), function(b) {
    mirai::mirai(
      run_one(seed, setup),
      seed = sim_seeds[b],
      setup = setup,
      run_one = .run_mi_pipeline_replicate
    )
  })

  results <- vector("list", n_iter)
  for (b in seq_len(n_iter)) {
    res <- mirai::call_mirai(tasks[[b]])$data
    results[[b]] <- if (inherits(res, "errorValue")) {
      structure("mirai_error", reason = "fit")
    } else {
      res
    }
    if (verbose) {
      utils::setTxtProgressBar(pb, b)
    }
  }
  results
}
