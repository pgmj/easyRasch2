# Tests for RMitemSX2() and its internal helpers.

make_dich <- function(n = 400, k = 6, seed = 1L) {
  set.seed(seed)
  b <- seq(-1.5, 1.5, length.out = k)
  th <- stats::rnorm(n, 0, 1.5)
  X <- (matrix(stats::runif(n * k), n) < stats::plogis(outer(th, b, "-"))) * 1L
  df <- as.data.frame(X)
  colnames(df) <- paste0("D", seq_len(k))
  df
}

make_poly <- function(n = 300, k = 5, seed = 1L) {
  set.seed(seed)
  thr <- lapply(seq_len(k), function(i) c(-1, 0, 1) + (i - (k + 1) / 2) * 0.4)
  df <- as.data.frame(sim_partial_score(thr, stats::rnorm(n, 0, 1.5)))
  colnames(df) <- paste0("P", seq_len(k))
  df
}

reset_sx2_notices <- function() {
  for (cr in c("fwer", "fdr_bh", "fdr_by", "none")) {
    rlang::reset_message_verbosity(paste0("easyRasch2_sx2_low_iterations_", cr))
  }
}

# ---------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------
test_that("S-X2 matches a hand computation from enumerated patterns", {
  # Four dichotomous items and n = 2000, so no cell needs merging. Expected
  # counts from brute-force enumeration at psychotools' CML estimates.
  skip_if_not_installed("psychotools")
  df <- make_dich(n = 2000, k = 4, seed = 4L)
  X <- as.matrix(df)
  r <- rowSums(X)
  keep <- r > 0 & r < 4
  b <- c(0, stats::coef(psychotools::raschmodel(X)))
  pats <- as.matrix(expand.grid(rep(list(0:1), 4)))
  w <- exp(-pats %*% b)
  rp <- rowSums(pats)
  hand <- vapply(1:4, function(i) {
    s <- 0
    for (sc in 1:3) {
      p1 <- sum(w[rp == sc & pats[, i] == 1]) / sum(w[rp == sc])
      N <- sum(keep & r == sc)
      o1 <- sum(X[keep & r == sc, i])
      e <- N * c(1 - p1, p1)
      s <- s + sum((c(N - o1, o1) - e)^2 / e)
    }
    s
  }, numeric(1))
  res <- suppressMessages(RMitemSX2(df, iterations = 20, parallel = FALSE,
                                    seed = 1, output = "dataframe"))
  expect_identical(res$cells, rep(6L, 4))
  expect_identical(res$groups, rep(3L, 4))
  expect_equal(res$sx2, hand, tolerance = 1e-5)
})

test_that(".sx2_merge_categories merges the smallest cell into its smaller neighbour", {
  mc <- easyRasch2:::.sx2_merge_categories
  # 0.4 joins 3 (smaller than 5), then 0.8 joins that cell (its only
  # neighbour).
  expect_identical(mc(c(5, 0.4, 3, 0.8), 1), list(1L, 2:4))
  expect_identical(mc(c(0, 2, 3), 1), list(2L, 3L))      # empty by construction
  expect_identical(mc(c(0.3, 0.3), 1), list(1:2))
  expect_identical(mc(numeric(3), 1), list())
})

test_that(".sx2_collapse_map gives cells of at least cmin and loses no count", {
  prep <- easyRasch2:::.catfit_prepare(make_poly(n = 150, k = 5))
  K <- sum(lengths(prep$thr))
  Nr <- tabulate(prep$r, nbins = K - 1L)
  E <- easyRasch2:::.sx2_exp_tables(prep$P, Nr)
  for (Ei in E) {
    map <- easyRasch2:::.sx2_collapse_map(Ei, cmin = 1, Nr = Nr)
    keep <- !is.na(map)
    e <- rowsum(as.vector(Ei)[keep], map[keep])
    expect_true(all(e >= 1 - 1e-9))
    expect_equal(sum(e), sum(Ei))
    expect_gte(attr(map, "groups"), 2L)
  }
})

# ---------------------------------------------------------------------
# RMitemSX2()
# ---------------------------------------------------------------------
test_that("RMitemSX2 validates its arguments", {
  df <- make_poly(n = 150, k = 4)
  expect_error(RMitemSX2(df, iterations = 10), "integer >= 20")
  expect_error(RMitemSX2(df, iterations = 20, item_labels = c("a", "b")),
               "same length")
  expect_error(RMitemSX2(df, iterations = 20, item_labels = rep("a", 4)),
               "unique")
  expect_error(RMitemSX2(df, iterations = 20, correction = "holm"))
  expect_error(RMitemSX2(df, iterations = 20, output = "plot"))
})

test_that("RMitemSX2 stops on an empty category", {
  df <- make_poly(n = 150, k = 4)
  df$P2[df$P2 == 2L] <- 1L
  err <- expect_error(RMitemSX2(df, iterations = 20, parallel = FALSE),
                      class = "easyRasch2_category_error")
  expect_match(conditionMessage(err), "P2 (empty category 2)", fixed = TRUE)
})

test_that("RMitemSX2 dataframe output has the documented columns", {
  reset_sx2_notices()
  df <- make_poly(n = 300, k = 5)
  res <- suppressMessages(RMitemSX2(df, iterations = 40, parallel = FALSE,
                                    seed = 1, output = "dataframe"))
  expect_s3_class(res, "data.frame")
  expect_identical(names(res), c("item", "sx2", "sx2_sim", "groups", "cells",
                                 "p", "padj"))
  expect_identical(res$item, colnames(df))
  expect_true(all(res$sx2 >= 0 & res$sx2_sim > 0))
  expect_true(all(res$p >= 1 / 41 & res$p <= 1))
  expect_true(all(res$padj >= res$p - 1e-12))
  expect_true(all(res$cells >= 2L * res$groups))   # two cells per group
})

test_that("RMitemSX2 is reproducible with a seed", {
  df <- make_poly(n = 200, k = 4)
  a <- suppressMessages(RMitemSX2(df, iterations = 30, parallel = FALSE,
                                  seed = 7, output = "dataframe"))
  b <- suppressMessages(RMitemSX2(df, iterations = 30, parallel = FALSE,
                                  seed = 7, output = "dataframe"))
  expect_identical(a, b)
})

test_that("RMitemSX2 list output is complete and consistent", {
  df <- make_dich(n = 400, k = 6)
  fit <- suppressMessages(RMitemSX2(df, iterations = 30, parallel = FALSE,
                                    seed = 3, output = "list"))
  expect_s3_class(fit, "RMitemSX2")
  expect_named(fit, c("table", "correction", "iterations", "iterations_used",
                      "n_used", "n_total", "qualifiers", "item_labels",
                      "cells", "sim", "kable"))
  expect_identical(fit$iterations, 30L)
  expect_identical(dim(fit$sim), c(fit$iterations_used, 6L))
  expect_identical(colnames(fit$sim), colnames(df))
  expect_equal(fit$table$sx2_sim, unname(colMeans(fit$sim)))
  # p and padj follow from the stored simulations.
  pv <- easyRasch2:::.bootstrap_pvalues(
    stats::setNames(fit$table$sx2, fit$item_labels), fit$sim, "fwer", "upper")
  expect_equal(fit$table$p, pv$p)
  expect_equal(fit$table$padj, pv$padj)
  # The merged cells hold every respondent once, the expected counts add up
  # to the same total, and recomputing S-X2 from them gives the statistic.
  for (i in seq_along(fit$cells)) {
    ct <- fit$cells[[i]]
    expect_identical(nrow(ct), fit$table$cells[i])
    expect_equal(sum(ct$observed), fit$n_used)
    expect_equal(sum(ct$expected), fit$n_used, tolerance = 1e-6)
    expect_equal(sum((ct$observed - ct$expected)^2 / ct$expected),
                 fit$table$sx2[i])
  }
  expect_s3_class(fit$kable, "knitr_kable")
})

test_that("RMitemSX2 kable output has a caption naming the correction", {
  df <- make_poly(n = 200, k = 4)
  tab <- suppressMessages(RMitemSX2(df, iterations = 25, parallel = FALSE,
                                    seed = 1))
  expect_s3_class(tab, "knitr_kable")
  txt <- paste(tab, collapse = "\n")
  expect_match(txt, "S-X2")
  expect_match(txt, "Adjusted p")
  expect_match(txt, .correction_label("fwer"), fixed = TRUE)
  expect_warning(
    tab2 <- suppressMessages(RMitemSX2(df, iterations = 25, parallel = FALSE,
                                       seed = 1, correction = "fdr_bh")),
    "out of reach"
  )
  expect_match(paste(tab2, collapse = "\n"), .correction_label("fdr_bh"),
               fixed = TRUE)
})

test_that("RMitemSX2 uses complete cases and reports them", {
  df <- make_poly(n = 250, k = 4)
  df$P3[c(1, 5, 9)] <- NA
  fit <- suppressMessages(RMitemSX2(df, iterations = 25, parallel = FALSE,
                                    seed = 1, output = "list"))
  expect_identical(fit$n_total, 250L)
  expect_true("complete cases" %in% fit$qualifiers)
  expect_lte(fit$n_used, 247L)
})

test_that("RMitemSX2 notes fewer than 400 iterations", {
  reset_sx2_notices()
  df <- make_poly(n = 150, k = 4)
  expect_message(RMitemSX2(df, iterations = 20, parallel = FALSE, seed = 1,
                           output = "dataframe"),
                 "below the recommended 400")
})

test_that("an item with one score group left is not tested", {
  # D1 answered 0 by a single respondent: its expected count in category 0
  # is 1 over all score groups, so the groups must all be merged.
  df <- make_dich(n = 300, k = 6, seed = 2L)
  df$D1 <- 1L
  v <- which(rowSums(df[, -1]) == 2L)[1L]
  df$D1[v] <- 0L
  expect_message(
    res <- RMitemSX2(df, iterations = 25, parallel = FALSE, seed = 1,
                     output = "dataframe"),
    "Not tested.*D1"
  )
  expect_identical(res$groups[1L], 1L)
  expect_true(all(is.na(unlist(res[1L, c("sx2", "sx2_sim", "p", "padj")]))))
  expect_false(anyNA(res[-1L, c("sx2", "p", "padj")]))
})

test_that("RMitemSX2 flags an item that discriminates poorly", {
  set.seed(8)
  n <- 1000
  th <- stats::rnorm(n, 0, 1.5)
  b <- seq(-1.5, 1.5, length.out = 8)
  a <- c(0.3, rep(1, 7))
  X <- (matrix(stats::runif(n * 8), n) <
          stats::plogis(sweep(outer(th, b, "-"), 2, a, "*"))) * 1L
  df <- as.data.frame(X)
  res <- suppressMessages(RMitemSX2(df, iterations = 60, parallel = FALSE,
                                    seed = 1, output = "dataframe"))
  expect_equal(which.max(res$sx2 - res$sx2_sim), 1L)
  expect_lt(res$padj[1L], 0.05)
})

test_that("RMitemSX2 gives the same result in parallel", {
  skip_on_cran()
  skip_if_not_installed("mirai")
  # The workers load the installed easyRasch2, which must already have the
  # S-X2 internals (not the case under load_all() before installing).
  # The probe's daemon is reset before RMitemSX2() sets up its own.
  has_sx2 <- tryCatch({
    mirai::daemons(1L)
    on.exit(mirai::daemons(0L), add = TRUE)
    isTRUE(mirai::mirai(
      exists(".sx2_stat", envir = asNamespace("easyRasch2"))
    )[])
  }, error = function(e) FALSE)
  mirai::daemons(0L)
  skip_if_not(has_sx2, "installed easyRasch2 has no RMitemSX2 internals")
  df <- make_poly(n = 200, k = 4)
  a <- suppressMessages(RMitemSX2(df, iterations = 24, parallel = FALSE,
                                  seed = 5, output = "dataframe"))
  b <- suppressMessages(RMitemSX2(df, iterations = 24, parallel = TRUE,
                                  n_cores = 2L, seed = 5, output = "dataframe"))
  expect_identical(b, a)
})
