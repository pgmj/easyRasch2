# Tests for RMitemInfitCutoffMI() and RMitemInfitMI()

# Build a small `mids` (multiply-imputed dataset) object once for the file.
make_mids <- function(n = 200, k = 5, prop_na = 0.05, seed = 1L) {
  set.seed(seed)
  mat <- matrix(sample(0:1, n * k, replace = TRUE), n, k)
  mat[sample(length(mat), round(prop_na * length(mat)))] <- NA
  df <- as.data.frame(mat)
  colnames(df) <- paste0("I", seq_len(k))
  suppressWarnings(mice::mice(
    df,
    m = 3L,
    method = "pmm",
    seed = seed,
    printFlag = FALSE
  ))
}

# A `mids` built from ordered factors + mice's `polr` method, as recommended
# for ordinal items. mice::complete() then returns ordered factors, which the
# MI functions must coerce back to numeric internally.
make_mids_polr <- function(n = 200, k = 5, prop_na = 0.05, seed = 1L) {
  set.seed(seed)
  mat <- matrix(sample(0:1, n * k, replace = TRUE), n, k)
  mat[sample(length(mat), round(prop_na * length(mat)))] <- NA
  df <- as.data.frame(mat)
  colnames(df) <- paste0("I", seq_len(k))
  df[] <- lapply(df, function(x) factor(x, ordered = TRUE))
  suppressWarnings(mice::mice(
    df,
    m = 3L,
    method = "polr",
    seed = seed,
    printFlag = FALSE
  ))
}

# ---------------------------------------------------------------------
# RMitemInfitCutoffMI
# ---------------------------------------------------------------------
test_that("RMitemInfitCutoffMI accepts a polr/ordered-factor mids (coerced to numeric)", {
  skip_on_cran()
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")
  skip_if_not_installed("MASS")
  imp <- make_mids_polr()
  res <- RMitemInfitCutoffMI(
    imp,
    iterations = 5L,
    parallel = FALSE,
    seed = 1L,
    cutoff_method = "quantile"
  )
  expect_equal(res$n_imputations, 3L)
  expect_equal(nrow(res$item_cutoffs), 5L)
})

test_that("RMitemInfitCutoffMI returns the expected list structure", {
  skip_on_cran()
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")
  skip_if_not_installed("ggdist")

  imp <- make_mids()
  res <- RMitemInfitCutoffMI(imp, iterations = 5L, parallel = FALSE, seed = 1L)
  expect_type(res, "list")
  # Same reporting fields as RMitemInfitCutoff() (F6)
  expect_equal(res$requested_iterations, 5L)
  expect_equal(res$sample_n_total, res$sample_n)
  expect_false(res$sample_has_na)
  expect_equal(res$dgp, "resample")
  expect_true(all(
    c(
      "results", "item_cutoffs", "actual_iterations", "requested_iterations",
      "failures", "sample_n", "item_names", "cutoff_method", "hdci_width",
      "n_imputations", "maxit", "imputation_method", "null"
    ) %in%
      names(res)
  ))
  expect_equal(res$null, "pipeline")
  expect_equal(res$n_imputations, 3L)
  expect_equal(res$maxit, imp$iteration)
  expect_equal(unname(res$imputation_method), rep("pmm", 5L))
  expect_equal(res$hdci_width, 0.95)
  expect_named(res$failures, c("validation", "mice", "fit"))
  expect_equal(res$actual_iterations + sum(res$failures), 5L)
  expect_s3_class(res$item_cutoffs, "data.frame")
  expect_equal(nrow(res$item_cutoffs), 5L)
  expect_true(all(
    c("Item", "infit_low", "infit_high", "outfit_low", "outfit_high") %in%
      names(res$item_cutoffs)
  ))
  # One pooled row per simulated dataset and item, no imputation column
  expect_named(res$results, c("iteration", "Item", "InfitMSQ", "OutfitMSQ"))
  expect_equal(nrow(res$results), 5L * res$actual_iterations)
})

test_that("RMitemInfitCutoffMI keeps the items of one simulated dataset together", {
  skip_on_cran()
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")

  imp <- make_mids()
  res <- RMitemInfitCutoffMI(imp, iterations = 6L, parallel = FALSE, seed = 1L,
                             cutoff_method = "quantile")
  r <- res$results
  per_iter <- split(r$Item, r$iteration)
  expect_length(per_iter, res$actual_iterations)
  expect_true(all(vapply(per_iter, function(x) {
    length(x) == length(res$item_names) && setequal(x, res$item_names)
  }, logical(1L))))
})

test_that("RMitemInfitCutoffMI keeps the pooled values unrounded", {
  skip_on_cran()
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")

  imp <- make_mids()
  res <- RMitemInfitCutoffMI(imp, iterations = 4L, parallel = FALSE, seed = 1L,
                             cutoff_method = "quantile")
  expect_true(any(abs(res$results$InfitMSQ - round(res$results$InfitMSQ, 3)) > 0))
})

test_that("RMitemInfitCutoffMI is reproducible with the same seed", {
  skip_on_cran()
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")
  skip_if_not_installed("ggdist")

  imp <- make_mids()
  r1 <- RMitemInfitCutoffMI(imp, iterations = 5L, parallel = FALSE, seed = 42L)
  r2 <- RMitemInfitCutoffMI(imp, iterations = 5L, parallel = FALSE, seed = 42L)
  expect_equal(r1$results, r2$results)
  expect_equal(r1$item_cutoffs, r2$item_cutoffs)
})

test_that("RMitemInfitCutoffMI gives the same values in parallel and sequentially", {
  skip_on_cran()
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")
  skip_if_not_installed("mirai")

  imp <- make_mids()
  seq_res <- RMitemInfitCutoffMI(imp, iterations = 4L, parallel = FALSE,
                                 seed = 7L, cutoff_method = "quantile")
  par_res <- RMitemInfitCutoffMI(imp, iterations = 4L, parallel = TRUE,
                                 n_cores = 2L, seed = 7L,
                                 cutoff_method = "quantile")
  expect_equal(par_res$results, seq_res$results)
})

test_that("RMitemInfitCutoffMI cutoff_method = 'quantile' aggregates without ggdist", {
  skip_on_cran()
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")

  imp <- make_mids()
  res <- RMitemInfitCutoffMI(
    imp,
    iterations = 6L,
    parallel = FALSE,
    seed = 1L,
    cutoff_method = "quantile"
  )
  expect_equal(res$cutoff_method, "quantile")
  expect_equal(nrow(res$item_cutoffs), 5L)
  expect_true(all(res$item_cutoffs$infit_low < res$item_cutoffs$infit_high))
})

test_that("RMitemInfitCutoffMI verbose = TRUE runs the progress-bar path", {
  skip_on_cran()
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")

  imp <- make_mids()
  suppressMessages(invisible(utils::capture.output(
    res <- RMitemInfitCutoffMI(
      imp,
      iterations = 3L,
      parallel = FALSE,
      seed = 1L,
      cutoff_method = "quantile",
      verbose = TRUE
    )
  )))
  expect_equal(res$n_imputations, 3L)
})

test_that("RMitemInfitCutoffMI refuses a mids object with no mice iterations", {
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")
  imp <- make_mids()
  # mice::as.mids() records iteration = 0 and mice's default methods, so the
  # imputation that was analysed cannot be repeated from it.
  rebuilt <- mice::as.mids(mice::complete(imp, action = "long", include = TRUE))
  expect_error(
    RMitemInfitCutoffMI(rebuilt, iterations = 2L, parallel = FALSE),
    "no mice iterations"
  )
})

test_that(".mi_mice_settings repeats the stored mice settings", {
  skip_if_not_installed("mice")
  set.seed(3)
  df <- as.data.frame(matrix(sample(0:2, 300, replace = TRUE), 100, 3))
  names(df) <- paste0("I", 1:3)
  df[matrix(seq_len(300) %in% sample(300, 30), 100, 3)] <- NA
  df[1, 1] <- NA # keep I1 incomplete whatever the draw

  # Extra arguments to the imputation methods come from the call.
  imp <- mice::mice(df, m = 2, maxit = 2, donors = 3L, printFlag = FALSE,
                    seed = 1)
  a <- .mi_mice_settings(imp, environment())
  expect_equal(a$donors, 3L)
  expect_equal(a$maxit, 2)
  expect_true(all(c("blots", "ignore", "predictorMatrix") %in% names(a)))
  expect_false("formulas" %in% names(a))

  # An argument that refers to an object not available here stops.
  k <- 4L
  imp_k <- mice::mice(df, m = 2, maxit = 1, donors = k, printFlag = FALSE,
                      seed = 1)
  expect_equal(.mi_mice_settings(imp_k, environment())$donors, 4L)
  expect_error(.mi_mice_settings(imp_k, globalenv()), "cannot be evaluated")

  # Formula-based imputation passes formulas, not a predictor matrix.
  fm <- list(I1 = I1 ~ I2 + I3, I2 = I2 ~ I1 + I3, I3 = I3 ~ I1 + I2)
  imp_f <- mice::mice(df, m = 2, maxit = 1, formulas = fm, printFlag = FALSE,
                      seed = 1)
  a_f <- .mi_mice_settings(imp_f, environment())
  expect_true("formulas" %in% names(a_f))
  expect_false("predictorMatrix" %in% names(a_f))

  # A continued imputation: the continuation's arguments are not extras.
  imp_c <- mice::mice.mids(imp, maxit = 1, printFlag = FALSE)
  a_c <- .mi_mice_settings(imp_c, environment())
  expect_false(any(c("obj", "newdata") %in% names(a_c)))
  expect_equal(a_c$maxit, 3)
})

test_that("RMitemInfitCutoffMI stores the missingness pattern", {
  skip_on_cran()
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")
  imp <- make_mids()
  res <- RMitemInfitCutoffMI(imp, iterations = 2L, parallel = FALSE, seed = 1L,
                             cutoff_method = "quantile")
  expect_equal(res$n_missing, colSums(imp$where))
})

test_that("RMitemInfitCutoffMI errors on a non-mids object", {
  skip_if_not_installed("mice")
  expect_snapshot(
    RMitemInfitCutoffMI(data.frame(a = 0:1, b = 1:0)),
    error = TRUE
  )
})

# ---------------------------------------------------------------------
# RMitemInfitMI
# ---------------------------------------------------------------------
test_that("RMitemInfitMI output = 'dataframe' returns pooled infit per item", {
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")

  imp <- make_mids()
  res <- RMitemInfitMI(imp, output = "dataframe")
  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 5L)
  expect_true(all(c("Item", "Infit_MSQ") %in% names(res)))
})

test_that("RMitemInfitMI flags on corrected p-values with an RMitemInfitCutoffMI result", {
  skip_on_cran()
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")
  skip_if_not_installed("ggdist")

  imp <- make_mids()
  cuts <- RMitemInfitCutoffMI(imp, iterations = 5L, parallel = FALSE, seed = 1L)
  res <- suppressMessages(RMitemInfitMI(imp, cutoff = cuts, output = "dataframe"))
  expect_named(res, c("Item", "Infit_MSQ", "Infit_SE", "Infit_low",
                      "Infit_high", "p_infit", "padj_infit", "Flagged",
                      "Relative_location"))
  expect_type(res$Flagged, "character")
  expect_true(all(res$Flagged %in% c("overfit", "underfit", "")))
  expect_true(all(res$padj_infit >= res$p_infit))
  expect_true(all(res$p_infit >= 1 / (cuts$actual_iterations + 1)))
  expect_equal(res$Flagged != "", res$padj_infit < 0.05)

  # The observed pooled infit equals the plain table's value
  plain <- RMitemInfitMI(imp, output = "dataframe")
  expect_equal(res$Infit_MSQ, plain$Infit_MSQ)

  # p_value = FALSE flags against the interval instead
  band <- suppressMessages(
    RMitemInfitMI(imp, cutoff = cuts, p_value = FALSE, output = "dataframe")
  )
  expect_false("p_infit" %in% names(band))
  expect_equal(
    band$Flagged != "",
    band$Infit_MSQ < band$Infit_low | band$Infit_MSQ > band$Infit_high
  )
})

test_that("RMitemInfitMI statistic = 'outfit' names the columns after it", {
  skip_on_cran()
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")

  imp <- make_mids()
  cuts <- RMitemInfitCutoffMI(imp, iterations = 5L, parallel = FALSE, seed = 1L,
                              cutoff_method = "quantile")
  res <- suppressMessages(RMitemInfitMI(imp, cutoff = cuts, statistic = "outfit",
                                        output = "dataframe", sort = "outfit"))
  expect_named(res, c("Item", "Outfit_MSQ", "Outfit_SE", "Outfit_low",
                      "Outfit_high", "p_outfit", "padj_outfit", "Flagged",
                      "Relative_location"))
  expect_false(is.unsorted(rev(res$Outfit_MSQ)))
  expect_equal(
    res$Outfit_low,
    cuts$item_cutoffs$outfit_low[match(res$Item, cuts$item_cutoffs$Item)]
  )
  inf <- RMitemInfitMI(imp, output = "dataframe")
  expect_false(isTRUE(all.equal(
    res$Outfit_MSQ[match(inf$Item, res$Item)], inf$Infit_MSQ
  )))
})

test_that("RMitemInfitMI refuses a complete-data cutoff", {
  skip_on_cran()
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")

  imp <- make_mids()
  cd <- RMitemInfitCutoff(mice::complete(imp, 1L), iterations = 5L,
                          parallel = FALSE, seed = 1L,
                          cutoff_method = "quantile")
  expect_error(RMitemInfitMI(imp, cutoff = cd), "made from complete")
})

test_that("RMitemInfitMI flags an old stacked cutoff against its interval", {
  skip_on_cran()
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")

  imp <- make_mids()
  cuts <- RMitemInfitCutoffMI(imp, iterations = 4L, parallel = FALSE, seed = 1L,
                              cutoff_method = "quantile")
  # An object from before 1.5.0 has no `null` field
  old <- cuts
  old$null <- NULL
  rlang::reset_message_verbosity("easyRasch2_legacy_mi_cutoff")
  expect_message(
    res <- RMitemInfitMI(imp, cutoff = old, output = "dataframe"),
    "before easyRasch2 1.5.0"
  )
  expect_false("p_infit" %in% names(res))
  expect_true("Flagged" %in% names(res))
  expect_error(RMitemInfitMI(imp, cutoff = old, p_value = TRUE),
               "from easyRasch2 1.5.0 or later")
})

test_that("RMitemInfitMI warns when the cutoff comes from another imputation", {
  skip_on_cran()
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")

  imp <- make_mids()
  cuts <- RMitemInfitCutoffMI(imp, iterations = 3L, parallel = FALSE, seed = 1L,
                              cutoff_method = "quantile")
  expect_no_warning(suppressMessages(RMitemInfitMI(imp, cutoff = cuts)))

  other <- cuts
  other$n_imputations <- 5L
  other$maxit <- 10L
  expect_warning(
    suppressMessages(RMitemInfitMI(imp, cutoff = other)),
    "m \\(5 in the cutoff, 3 here\\), mice iterations"
  )
  other <- cuts
  other$n_missing[1L] <- other$n_missing[1L] + 1
  expect_warning(
    suppressMessages(RMitemInfitMI(imp, cutoff = other)),
    "number of missing responses per item"
  )
})

test_that("RMitemInfitMI captions say why simulated datasets were lost", {
  skip_on_cran()
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")

  imp <- make_mids()
  cuts <- RMitemInfitCutoffMI(imp, iterations = 3L, parallel = FALSE, seed = 1L,
                              cutoff_method = "quantile")
  cuts$requested_iterations <- cuts$actual_iterations + 3L
  cuts$failures <- c(validation = 2L, mice = 1L, fit = 0L)
  cap <- paste(suppressMessages(RMitemInfitMI(imp, cutoff = cuts)),
               collapse = "\n")
  expect_match(cap, "3 of the 6 simulated datasets could not be used")
  expect_match(cap, "2 lacked a response category, 1 failed in mice\\(\\)")
  expect_no_match(cap, "fewer than two")
})

test_that("RMitemInfitMI p_value = TRUE needs the full object", {
  skip_on_cran()
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")

  imp <- make_mids()
  cuts <- RMitemInfitCutoffMI(imp, iterations = 3L, parallel = FALSE, seed = 1L,
                              cutoff_method = "quantile")
  expect_error(RMitemInfitMI(imp, cutoff = cuts$item_cutoffs, p_value = TRUE),
               "requires the full RMitemInfitCutoffMI")
  expect_error(RMitemInfitMI(imp, p_value = NA), "must be NULL, TRUE or FALSE")
})

test_that("RMitemInfitMI output = 'kable' returns a knitr_kable", {
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")
  skip_if_not_installed("knitr")

  imp <- make_mids()
  out <- RMitemInfitMI(imp, output = "kable")
  expect_s3_class(out, "knitr_kable")
})

test_that("RMitemInfitMI errors on a non-mids object", {
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")
  expect_snapshot(
    RMitemInfitMI(data.frame(a = 0:1, b = 1:0)),
    error = TRUE
  )
})

test_that("RMitemInfitMI rejects malformed cutoff arguments", {
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")
  imp <- make_mids()
  expect_snapshot(
    RMitemInfitMI(imp, cutoff = "abc"),
    error = TRUE
  )
  expect_snapshot(
    RMitemInfitMI(imp, cutoff = data.frame(Item = "I1", infit_low = 0.8)),
    error = TRUE
  )
})

test_that("RMitemInfitMI errors when cutoff item names do not match", {
  skip_on_cran()
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")
  skip_if_not_installed("ggdist")
  imp <- make_mids()
  cuts <- RMitemInfitCutoffMI(imp, iterations = 5L, parallel = FALSE, seed = 1L)
  bad <- cuts$item_cutoffs
  bad$Item[1L] <- "NotAnItem"
  expect_error(RMitemInfitMI(imp, cutoff = bad), regexp = "do not match")
})

test_that("RMitemInfitMI accepts the bare $item_cutoffs data.frame", {
  skip_on_cran()
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")
  skip_if_not_installed("ggdist")
  imp <- make_mids()
  cuts <- RMitemInfitCutoffMI(imp, iterations = 5L, parallel = FALSE, seed = 1L)
  res <- suppressMessages(
    RMitemInfitMI(imp, cutoff = cuts$item_cutoffs, output = "dataframe")
  )
  expect_true("Flagged" %in% names(res))
  expect_false("p_infit" %in% names(res))
  # Without the full object, the caption falls back to the generic wording
  kbl <- suppressMessages(RMitemInfitMI(imp, cutoff = cuts$item_cutoffs))
  expect_match(
    paste(kbl, collapse = "\n"),
    "Simulation-based cutoff values applied"
  )
})

test_that("RMitemInfitMI sort = 'infit' sorts descending", {
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")
  imp <- make_mids()
  res <- RMitemInfitMI(imp, output = "dataframe", sort = "infit")
  expect_false(is.unsorted(rev(res$Infit_MSQ)))
})

test_that("RMitemInfitMI kable captions report pooling and cutoff metadata", {
  skip_on_cran()
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")
  skip_if_not_installed("ggdist")
  imp <- make_mids()

  plain <- paste(RMitemInfitMI(imp), collapse = "\n")
  expect_match(plain, "Pooled MSQ values from 3 imputations")
  expect_match(plain, "missing values imputed, m = 3")
  expect_match(plain, "per imputed dataset")

  cuts <- RMitemInfitCutoffMI(imp, iterations = 5L, parallel = FALSE, seed = 1L)
  with_p <- paste(suppressMessages(RMitemInfitMI(imp, cutoff = cuts)),
                  collapse = "\n")
  expect_match(with_p, "bootstrap p-values from 5 simulated datasets")
  expect_match(with_p, "imputed again with the same mice settings")
  expect_match(with_p, "below the recommended 400")

  with_band <- paste(
    suppressMessages(RMitemInfitMI(imp, cutoff = cuts, p_value = FALSE)),
    collapse = "\n"
  )
  expect_match(with_band, "Cutoff values based on 5 simulated datasets")
  expect_match(with_band, "overfit = infit below range")
  expect_match(with_band, "family-wise error rate")
})

# ---------------------------------------------------------------------
# RMitemInfitMI -- imputation-failure paths
# ---------------------------------------------------------------------

# Tamper with a mids object so that the completed dataset for the given
# imputation(s) contains a negative response, which fails
# validate_response_data() inside the per-imputation loop.
break_imputations <- function(imp, which_m) {
  col_with_na <- names(Filter(function(x) nrow(x) > 0L, imp$imp))[1L]
  for (i in which_m) {
    imp$imp[[col_with_na]][1L, i] <- -1
  }
  imp
}

test_that("RMitemInfitMI warns about failed imputations and pools the rest", {
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")
  imp <- break_imputations(make_mids(), which_m = 1L)
  expect_warning(
    expect_warning(
      res <- RMitemInfitMI(imp, output = "dataframe"),
      regexp = "failed for imputation 1"
    ),
    regexp = "1 of 3 imputed datasets failed"
  )
  expect_equal(nrow(res), 5L)
  expect_true(all(is.finite(res$Infit_MSQ)))
})

test_that("RMitemInfitMI errors when fewer than 2 imputations succeed", {
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")
  imp <- break_imputations(make_mids(), which_m = 1:2)
  expect_error(
    suppressWarnings(RMitemInfitMI(imp, output = "dataframe")),
    regexp = "At least 2 are required"
  )
})

test_that("RMitemInfitMI errors when all imputations fail", {
  skip_if_not_installed("mice")
  skip_if_not_installed("iarm")
  imp <- break_imputations(make_mids(), which_m = 1:3)
  expect_error(
    suppressWarnings(RMitemInfitMI(imp, output = "dataframe")),
    regexp = "failed for all 3 imputed datasets"
  )
})
