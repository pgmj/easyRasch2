# Tests for RMdimCFACutoff() / RMdimCFA() / RMdimCFAPlot()
#
# Iterations are intentionally very small (5-30) so the file runs in
# a few seconds. Each test uses parallel = FALSE because parallel
# requires mirai daemons and complicates CRAN test runs.

# ---------------------------------------------------------------------
# Validation errors
# ---------------------------------------------------------------------
test_that("RMdimCFACutoff errors when lavaan is not installed", {
  skip_if(requireNamespace("lavaan", quietly = TRUE),
          "lavaan is installed; skipping missing-package error path test")
  df <- as.data.frame(matrix(sample(0:1, 200, replace = TRUE),
                             nrow = 40, ncol = 5))
  expect_error(RMdimCFACutoff(df), regexp = "lavaan")
})

test_that("RMdimCFACutoff errors when data has non-zero minimum", {
  skip_if_not_installed("lavaan")
  df <- as.data.frame(matrix(sample(1:3, 200, replace = TRUE),
                             nrow = 40, ncol = 5))
  expect_error(RMdimCFACutoff(df), regexp = "scored starting at 0")
})

test_that("RMdimCFACutoff errors when fewer than 4 items", {
  skip_if_not_installed("lavaan")
  df <- as.data.frame(matrix(sample(0:1, 100, replace = TRUE),
                             nrow = 50, ncol = 2))
  expect_error(RMdimCFACutoff(df), regexp = "at least 4 items")
  # 3 items: just-identified, so the fit indices are perfect by construction
  df3 <- as.data.frame(matrix(sample(0:2, 150, replace = TRUE),
                              nrow = 50, ncol = 3))
  expect_error(RMdimCFACutoff(df3), regexp = "With 3 the one-factor model")
})

test_that("RMdimCFACutoff rejects ML-family estimators", {
  skip_if_not_installed("lavaan")
  df <- as.data.frame(matrix(sample(0:1, 200, replace = TRUE),
                             nrow = 40, ncol = 5))
  for (est in c("ML", "MLR", "MLM", "MLF")) {
    expect_error(
      RMdimCFACutoff(df, estimator = est, iterations = 5, parallel = FALSE),
      regexp = "not appropriate for ordinal-CFA"
    )
  }
})

test_that("RMdimCFACutoff rejects estimators without a scaled test", {
  skip_if_not_installed("lavaan")
  df <- as.data.frame(matrix(sample(0:1, 200, replace = TRUE),
                             nrow = 40, ncol = 5))
  for (est in c("DWLS", "ULS", "WLS")) {
    expect_error(
      RMdimCFACutoff(df, estimator = est, iterations = 5, parallel = FALSE),
      regexp = "gives no scaled test statistic"
    )
  }
})

test_that("extract_cfa_fit uses the scaled indices only, NA when missing", {
  skip_if_not_installed("lavaan")
  set.seed(2)
  df <- as.data.frame(sim_partial_score(
    lapply(seq(-1.2, 1.2, length.out = 6), function(l) l + c(-0.8, 0, 0.8)),
    stats::rnorm(200)
  ))
  nm <- paste0("V", 1:6)
  colnames(df) <- nm
  fmla <- paste0("F1 =~ ", paste(nm, collapse = " + "))
  # DWLS has no scaled test: no fallback to the uncorrected cfi / rmsea
  f_dwls <- suppressWarnings(lavaan::cfa(fmla, data = df, ordered = nm,
                                         estimator = "DWLS", warn = FALSE))
  out <- extract_cfa_fit(f_dwls)
  expect_true(all(is.na(out[1:2])))
  expect_equal(out[3], unname(lavaan::fitMeasures(f_dwls, "srmr")[[1]]))
  f_wlsmv <- suppressWarnings(lavaan::cfa(fmla, data = df, ordered = nm,
                                          estimator = "WLSMV", warn = FALSE))
  fm <- lavaan::fitMeasures(f_wlsmv)
  expect_equal(extract_cfa_fit(f_wlsmv),
               unname(c(fm[["cfi.scaled"]], fm[["rmsea.scaled"]], fm[["srmr"]])))
})

test_that("RMdimCFACutoff reports simulated datasets without a scaled index", {
  skip_if_not_installed("lavaan")
  set.seed(3)
  df <- as.data.frame(sim_partial_score(
    lapply(seq(-1.2, 1.2, length.out = 5), function(l) l + c(-0.8, 0, 0.8)),
    stats::rnorm(150)
  ))
  colnames(df) <- paste0("I", 1:5)
  n_call <- 0L
  real <- extract_cfa_fit
  local_mocked_bindings(extract_cfa_fit = function(fit, ...) {
    n_call <<- n_call + 1L
    out <- real(fit, ...)
    if (n_call %% 2L == 0L) out[2] <- NA_real_ # every second RMSEA missing
    out
  })
  expect_message(
    res <- RMdimCFACutoff(df, iterations = 6, parallel = FALSE, seed = 1),
    "3 of 6 simulated datasets had no scaled RMSEA. Their cutoffs and p-values",
    fixed = TRUE
  )
  expect_equal(sum(is.na(res$simulated$rmsea)), 3L)
  expect_true(is.finite(res$cutoffs[["rmsea"]]))
})

test_that("RMdimCFACutoff rejects out-of-range percentile", {
  skip_if_not_installed("lavaan")
  df <- as.data.frame(matrix(sample(0:1, 200, replace = TRUE),
                             nrow = 40, ncol = 5))
  for (bad in c(0, 50, 100, 101, NA, -1)) {
    expect_error(
      RMdimCFACutoff(df, percentile = bad, iterations = 5, parallel = FALSE),
      regexp = "percentile"
    )
  }
})

test_that("RMdimCFACutoff(output = 'kable') errors with a migration message", {
  skip_if_not_installed("lavaan")
  skip_if_not_installed("eRm")
  data("raschdat1", package = "eRm")
  expect_error(
    RMdimCFACutoff(raschdat1[, 1:8], output = "kable",
                   iterations = 5, parallel = FALSE, seed = 1),
    regexp = "RMdimCFA"
  )
})

# ---------------------------------------------------------------------
# RMdimCFACutoff output structure (simulate-only list)
# ---------------------------------------------------------------------
test_that("RMdimCFACutoff returns the simulate-only list on dichotomous data", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if_not_installed("eRm")
  data("raschdat1", package = "eRm")

  res <- RMdimCFACutoff(raschdat1[, 1:8], iterations = 10,
                        parallel = FALSE, seed = 1)

  expect_type(res, "list")
  expected_names <- c("simulated", "simulated_loadings", "percentile",
                      "cutoffs", "loading_cutoffs", "actual_iterations",
                      "sample_n", "n_items", "item_names", "is_polytomous",
                      "estimator")
  expect_true(all(expected_names %in% names(res)))
  # No observed/flagged any more -- those moved to RMdimCFA()
  expect_false(any(c("observed", "flagged") %in% names(res)))

  expect_s3_class(res$simulated, "data.frame")
  expect_named(res$simulated, c("iteration", "cfi", "rmsea", "srmr"))
  expect_s3_class(res$simulated_loadings, "data.frame")
  expect_equal(names(res$simulated_loadings),
               c("iteration", res$item_names))
  expect_equal(nrow(res$simulated), nrow(res$simulated_loadings))

  expect_named(res$cutoffs, c("cfi", "rmsea", "srmr"))
  expect_s3_class(res$loading_cutoffs, "data.frame")
  expect_named(res$loading_cutoffs, c("Item", "low", "high"))
  expect_equal(nrow(res$loading_cutoffs), 8L)
  expect_true(all(res$loading_cutoffs$low <= res$loading_cutoffs$high))

  expect_equal(res$percentile, 99)
  expect_false(res$is_polytomous)
  expect_equal(res$estimator, "WLSMV")
  expect_equal(res$n_items, 8L)
})

test_that("Cutoffs change with different percentile values, same simulation", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if_not_installed("eRm")
  data("raschdat1", package = "eRm")

  res99 <- RMdimCFACutoff(raschdat1[, 1:8], iterations = 30, parallel = FALSE,
                          seed = 1, percentile = 99)
  res95 <- RMdimCFACutoff(raschdat1[, 1:8], iterations = 30, parallel = FALSE,
                          seed = 1, percentile = 95)

  expect_equal(res99$simulated, res95$simulated)
  expect_equal(res99$simulated_loadings, res95$simulated_loadings)
  expect_gte(res99$cutoffs[["rmsea"]], res95$cutoffs[["rmsea"]])
  expect_lte(res99$cutoffs[["cfi"]],   res95$cutoffs[["cfi"]])
  # Wider percentile => wider expected loading interval
  expect_true(all(res99$loading_cutoffs$low  <= res95$loading_cutoffs$low))
  expect_true(all(res99$loading_cutoffs$high >= res95$loading_cutoffs$high))
})

test_that("RMdimCFACutoff auto-picks PCM on polytomous data", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if_not_installed("eRm")
  data("pcmdat2", package = "eRm")

  res <- RMdimCFACutoff(pcmdat2[1:100, ], iterations = 10,
                        parallel = FALSE, seed = 2)
  expect_true(res$is_polytomous)
  expect_true(res$actual_iterations >= 1L)
})

test_that("Same seed produces identical simulated distributions", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if_not_installed("eRm")
  data("raschdat1", package = "eRm")

  res1 <- RMdimCFACutoff(raschdat1[, 1:8], iterations = 5,
                         parallel = FALSE, seed = 42)
  res2 <- RMdimCFACutoff(raschdat1[, 1:8], iterations = 5,
                         parallel = FALSE, seed = 42)
  expect_equal(res1$simulated, res2$simulated)
  expect_equal(res1$simulated_loadings, res2$simulated_loadings)
})

test_that("Item names that are not syntactic R names give the same fit", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if_not_installed("eRm")
  data("raschdat1", package = "eRm")

  plain_df <- raschdat1[, 1:8]
  odd_df <- plain_df
  names(odd_df) <- c("Item 1", "Q3 reversed", "3 months", "x y",
                     "I-5", "I 6", "7", "ok")

  plain <- RMdimCFACutoff(plain_df, iterations = 5, parallel = FALSE, seed = 42)
  odd <- RMdimCFACutoff(odd_df, iterations = 5, parallel = FALSE, seed = 42)

  # lavaan is fitted under placeholder names, so the numbers must not move
  expect_equal(odd$actual_iterations, plain$actual_iterations)
  expect_equal(odd$cutoffs, plain$cutoffs)
  expect_equal(odd$loading_cutoffs[, c("low", "high")],
               plain$loading_cutoffs[, c("low", "high")])

  # ... and the item names must survive, not the placeholders
  expect_equal(odd$item_names, names(odd_df))
  expect_equal(odd$loading_cutoffs$Item, names(odd_df))
  expect_equal(colnames(odd$simulated_loadings),
               c("iteration", names(odd_df)))

  odd_obs <- RMdimCFA(odd_df, cutoff = odd, output = "dataframe")
  plain_obs <- RMdimCFA(plain_df, cutoff = plain, output = "dataframe")
  expect_equal(odd_obs$loadings$Item, names(odd_df))
  expect_equal(odd_obs$loadings$Observed, plain_obs$loadings$Observed)
  expect_equal(odd_obs$fit$Observed, plain_obs$fit$Observed)
})

# ---------------------------------------------------------------------
# RMdimCFA (tables)
# ---------------------------------------------------------------------
test_that("RMdimCFA requires a cutoff object", {
  skip_if_not_installed("lavaan")
  skip_if_not_installed("eRm")
  data("raschdat1", package = "eRm")
  expect_error(RMdimCFA(raschdat1[, 1:8]), regexp = "cutoff")
  expect_error(RMdimCFA(raschdat1[, 1:8], cutoff = list(foo = 1)),
               regexp = "RMdimCFACutoff")
})

test_that("RMdimCFA returns a list of two kables by default", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if_not_installed("eRm")
  skip_if_not_installed("knitr")
  data("raschdat1", package = "eRm")

  sim <- RMdimCFACutoff(raschdat1[, 1:8], iterations = 20,
                        parallel = FALSE, seed = 1)
  tabs <- RMdimCFA(raschdat1[, 1:8], cutoff = sim)

  expect_type(tabs, "list")
  expect_named(tabs, c("fit", "loadings"))
  expect_s3_class(tabs$fit, "knitr_kable")
  expect_s3_class(tabs$loadings, "knitr_kable")
})

test_that("RMdimCFA output = 'dataframe' returns the two tables as data.frames", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if_not_installed("eRm")
  data("raschdat1", package = "eRm")

  sim  <- RMdimCFACutoff(raschdat1[, 1:8], iterations = 20,
                         parallel = FALSE, seed = 1)
  tabs <- RMdimCFA(raschdat1[, 1:8], cutoff = sim, output = "dataframe")

  expect_named(tabs, c("fit", "loadings"))
  expect_s3_class(tabs$fit, "data.frame")
  expect_named(tabs$fit, c("Index", "Observed", "Cutoff", "Direction",
                           "Flagged"))
  expect_equal(tabs$fit$Index, c("CFI", "RMSEA", "SRMR"))

  expect_s3_class(tabs$loadings, "data.frame")
  expect_named(tabs$loadings, c("Item", "Observed", "Expected_low",
                                "Expected_high", "Flagged"))
  expect_equal(nrow(tabs$loadings), 8L)
  expect_true(all(tabs$loadings$Flagged %in% c("below", "above", "")))
})

test_that("RMdimCFA p_value adds p/padj and redefines Flagged at alpha", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if_not_installed("eRm")
  data("raschdat1", package = "eRm")

  sim <- RMdimCFACutoff(raschdat1[, 1:8], iterations = 20,
                        parallel = FALSE, seed = 1)
  for (cr in c("fwer", "fdr_bh", "fdr_by", "none")) {
    rlang::reset_message_verbosity(paste0("easyRasch2_low_iterations_cfa_", cr))
  }
  expect_message(
    tabs <- RMdimCFA(raschdat1[, 1:8], cutoff = sim, p_value = TRUE,
                     output = "dataframe"),
    regexp = "fit indices and loadings whose corrected p-value is close"
  )

  # p is rounded to 4 dp in the table, so compare against the rounded floor
  B <- sim$actual_iterations
  p_floor <- round(1 / (B + 1), 4)
  expect_named(tabs$fit, c("Index", "Observed", "Cutoff", "Direction",
                           "p", "padj", "Flagged"))
  expect_true(all(tabs$fit$p >= p_floor & tabs$fit$p <= 1, na.rm = TRUE))
  expect_true(all(tabs$fit$padj >= tabs$fit$p, na.rm = TRUE))

  expect_named(tabs$loadings, c("Item", "Observed", "Expected_low",
                                "Expected_high", "p_loading",
                                "padj_loading", "Flagged"))
  expect_true(all(tabs$loadings$p_loading >= p_floor &
                    tabs$loadings$p_loading <= 1, na.rm = TRUE))
  expect_true(all(tabs$loadings$Flagged %in% c("below", "above", "")))

  # kable output renders with the extra columns and correction label
  suppressMessages(
    kbls <- RMdimCFA(raschdat1[, 1:8], cutoff = sim, p_value = TRUE)
  )
  expect_s3_class(kbls$fit, "knitr_kable")
  expect_s3_class(kbls$loadings, "knitr_kable")
  expect_match(paste(kbls$fit, collapse = "\n"), "Westfall-Young")
  # Caption note below 1000 iterations, in each table's own terms
  expect_match(paste(kbls$fit, collapse = "\n"),
               "Flags for fit indices whose corrected p-value")
  expect_match(paste(kbls$loadings, collapse = "\n"),
               "Flags for loadings whose corrected p-value")
})

test_that("RMdimCFA p_value correction variants run and 'none' is marginal", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if_not_installed("eRm")
  data("raschdat1", package = "eRm")

  sim <- RMdimCFACutoff(raschdat1[, 1:8], iterations = 20,
                        parallel = FALSE, seed = 1)
  suppressMessages({
    none <- RMdimCFA(raschdat1[, 1:8], cutoff = sim, p_value = TRUE,
                     correction = "none", output = "dataframe")
    bh <- RMdimCFA(raschdat1[, 1:8], cutoff = sim, p_value = TRUE,
                   correction = "fdr_bh", output = "dataframe")
  })
  expect_equal(none$fit$p, none$fit$padj)
  expect_true(all(bh$loadings$padj_loading >= bh$loadings$p_loading,
                  na.rm = TRUE))
})

# ---------------------------------------------------------------------
# RMdimCFAPlot (two-plot list)
# ---------------------------------------------------------------------
test_that("RMdimCFAPlot returns a list of two ggplots", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if_not_installed("eRm")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggdist")
  data("raschdat1", package = "eRm")

  sim <- RMdimCFACutoff(raschdat1[, 1:8], iterations = 20,
                        parallel = FALSE, seed = 1)
  p <- RMdimCFAPlot(sim, data = raschdat1[, 1:8])
  expect_equal(sim$requested_iterations, 20)
  fake <- sim
  fake$requested_iterations <- sim$actual_iterations + 2L
  tabs <- RMdimCFA(raschdat1[, 1:8], cutoff = fake)
  for (tb in tabs) {
    expect_match(paste(as.character(tb), collapse = "\n"),
                 "2 of the .* could not be refitted")
  }

  expect_type(p, "list")
  expect_named(p, c("loadings", "fit"))
  expect_s3_class(p$loadings, "ggplot")
  expect_s3_class(p$fit, "ggplot")

  # Observed loadings: one colour, flag carried by shape (filled 18 = flagged,
  # open 5 = inside the expected range)
  obs_layer <- which(vapply(p$loadings$layers, function(l)
    is.data.frame(l$data) && "Shape" %in% names(l$data), logical(1)))
  expect_length(obs_layer, 1L)
  od <- p$loadings$layers[[obs_layer]]$data
  expect_equal(od$Shape, ifelse(od$Flagged, 18, 5))
  expect_equal(p$loadings$layers[[obs_layer]]$aes_params$colour, "sienna2")

  fit_layer <- which(vapply(p$fit$layers, function(l)
    inherits(l$geom, "GeomPoint") && is.data.frame(l$data) &&
      "Shape" %in% names(l$data), logical(1)))
  expect_length(fit_layer, 1L)
  fd <- p$fit$layers[[fit_layer]]$data
  expect_equal(fd$Shape, ifelse(fd$Flagged, 18, 5))
})

test_that("RMdimCFAPlot requires data", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if_not_installed("eRm")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggdist")
  data("raschdat1", package = "eRm")

  sim <- RMdimCFACutoff(raschdat1[, 1:8], iterations = 5,
                        parallel = FALSE, seed = 1)
  expect_error(RMdimCFAPlot(sim), regexp = "data")
})

test_that("RMdimCFAPlot percentile override recomputes without re-simulating", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if_not_installed("eRm")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggdist")
  data("raschdat1", package = "eRm")

  sim <- RMdimCFACutoff(raschdat1[, 1:8], iterations = 30,
                        parallel = FALSE, seed = 1)
  expect_s3_class(RMdimCFAPlot(sim, data = raschdat1[, 1:8],
                               percentile = 95)$fit, "ggplot")
  expect_error(RMdimCFAPlot(sim, data = raschdat1[, 1:8], percentile = 50),
               regexp = "percentile")
})

test_that("RMdimCFAPlot rejects non-RMdimCFACutoff input", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggdist")
  expect_error(RMdimCFAPlot(list(foo = 1), data = data.frame(a = 1)),
               regexp = "must be the result returned by RMdimCFACutoff")
})

# ---------------------------------------------------------------------
# The trimmed lavaan calls return what the full ones do
# ---------------------------------------------------------------------
test_that("fit indices and loadings match a full lavaan fit", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  # run_single_cfa_sim() skips parameter SEs, the .robust fit indices and the
  # SEs of the standardized solution, none of which the package reads. The
  # values it keeps must equal those from a default fit.
  set.seed(2)
  df <- as.data.frame(
    sim_partial_score(
      lapply(seq(-1.2, 1.2, length.out = 6), function(l) l + c(-0.8, 0, 0.8)),
      stats::rnorm(300)
    )
  )
  nm <- paste0("V", 1:6)
  colnames(df) <- nm
  fit <- suppressWarnings(lavaan::cfa(
    paste0("F1 =~ ", paste(nm, collapse = " + ")),
    data = df, ordered = nm, estimator = "WLSMV", warn = FALSE
  ))
  fm <- lavaan::fitMeasures(fit)
  ss <- lavaan::standardizedSolution(fit)
  full_loadings <- ss$est.std[ss$op == "=~"]

  res <- run_single_cfa_sim(
    1L,
    data_list = list(item_names = nm, estimator = "WLSMV"),
    obs_data = df
  )
  expect_equal(res$fit,
               unname(c(fm[["cfi.scaled"]], fm[["rmsea.scaled"]], fm[["srmr"]])))
  expect_equal(unname(res$loadings), full_loadings)
})

test_that("RMdimCFA and RMdimCFAPlot refuse stale cutoff objects (UM14)", {
  skip_if_not_installed("lavaan")
  df <- as.data.frame(matrix(sample(0:2, 200, replace = TRUE), 50, 4))
  stale <- list(
    simulated = data.frame(), simulated_loadings = data.frame(),
    cutoffs = c(cfi = 1, rmsea = 0, srmr = 0), loading_cutoffs = data.frame(),
    percentile = 99, item_names = names(df), estimator = "DWLS"
  )
  expect_error(RMdimCFA(df, cutoff = stale),
               "`cutoff` was built with `estimator = \"DWLS\"`", fixed = TRUE)
  expect_error(RMdimCFAPlot(stale, df),
               "`simfit` was built with `estimator = \"DWLS\"`", fixed = TRUE)
  three <- stale
  three$estimator <- "WLSMV"
  three$item_names <- names(df)[1:3]
  expect_error(RMdimCFA(df[, 1:3], cutoff = three),
               "was built from 3 items", fixed = TRUE)
})

test_that("RMdimCFA shows an observed index lavaan cannot compute as not tested (UM13)", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if_not_installed("eRm")
  data("raschdat1", package = "eRm")
  sim <- RMdimCFACutoff(raschdat1[, 1:8], iterations = 20,
                        parallel = FALSE, seed = 1)
  real <- extract_cfa_fit
  local_mocked_bindings(extract_cfa_fit = function(fit, ...) {
    out <- real(fit, ...)
    out[2] <- NA_real_ # observed RMSEA missing
    out
  })
  expect_message(
    suppressMessages(
      tabs <- RMdimCFA(raschdat1[, 1:8], cutoff = sim, output = "dataframe",
                       p_value = TRUE),
      classes = "rlang_message"
    ),
    "could not compute the observed RMSEA for `data`, so it is not tested",
    fixed = TRUE
  )
  expect_true(is.na(tabs$fit$Flagged[tabs$fit$Index == "RMSEA"]))
  expect_type(tabs$fit$Flagged, "logical")
  expect_true(is.na(tabs$fit$p[tabs$fit$Index == "RMSEA"]))
  expect_false(anyNA(tabs$fit$p[tabs$fit$Index != "RMSEA"]))
})
