# Tests for RMlocdepGammaSlope() (experimental).

items <- phq9[, paste0("q", 1:9)]

test_that("observed gamma and slope match the package partial gamma", {
  X <- as.matrix(items)
  m <- max(X) + 1L
  G <- outer(seq_len(m), seq_len(m), function(a, b) as.numeric(b > a))
  # Direction 1 for (q1, q2): rest score excludes q2.
  s <- .lgs_slope(X, 1L, 2L, m, G, t(G))
  ref <- .partgam_one(X[, 1], X[, 2], rowSums(X) - X[, 2], m, G, t(G))
  expect_equal(s$gamma, ref)
  expect_true(is.finite(s$slope))

  # The slope is a weighted lm() slope, rescaled by the rest-score SD.
  z <- rowSums(X) - X[, 2]
  st <- .partgam_one(X[, 1], X[, 2], z, m, G, t(G), strata = TRUE)
  d <- data.frame(rest = seq.int(min(z), max(z)), g = st$gamma_k,
                  w = st$weight_k)
  d <- d[is.finite(d$g) & d$w > 0, ]
  b <- stats::coef(stats::lm(g ~ rest, data = d, weights = w))[["rest"]]
  expect_equal(s$slope, b * stats::sd(z))
})

test_that("dataframe output has one complete row per pair", {
  out <- RMlocdepGammaSlope(items, pairs = list(c("q1", "q2"), c(3, 4)),
                            iterations = 20, cal_iterations = 5, seed = 1,
                            output = "dataframe")
  expect_s3_class(out, "data.frame")
  expect_equal(nrow(out), 2L)
  expect_equal(out$item1, c("q1", "q3"))
  expect_true(all(out$ci_low <= out$difference & out$difference <= out$ci_high))
  expect_equal(out$difference, out$slope - out$slope_expected)
})

test_that("seed makes results reproducible and direction is honoured", {
  f <- function(dir) {
    RMlocdepGammaSlope(items, pairs = c("q1", "q2"), direction = dir,
                       iterations = 20, cal_iterations = 5, seed = 3,
                       output = "dataframe")
  }
  expect_identical(f("1"), f("1"))
  expect_equal(f("1")$rest_excludes, "q2")
  expect_equal(f("2")$rest_excludes, "q1")
})

test_that("kable output is a knitr_kable labelled experimental", {
  out <- RMlocdepGammaSlope(items, pairs = c("q1", "q2"), iterations = 20,
                            cal_iterations = 5, seed = 1)
  expect_s3_class(out, "knitr_kable")
  expect_match(paste(out, collapse = "\n"), "Table: Experimental")
})

test_that("input errors are informative", {
  expect_error(RMlocdepGammaSlope(items, pairs = c("q1", "nope")),
               "Unknown item")
  expect_error(RMlocdepGammaSlope(items, pairs = c("q1", "q1")),
               "two different")
  expect_error(RMlocdepGammaSlope(items, pairs = "q1"), "exactly two")
  expect_error(RMlocdepGammaSlope(items, pairs = c("q1", "q2"),
                                  conf_level = 1), "conf_level")
})

test_that("list output carries table, profile, ggplot and kable", {
  out <- RMlocdepGammaSlope(items, pairs = list(c("q1", "q2"), c("q3", "q4")),
                            iterations = 30, cal_iterations = 5, seed = 1,
                            output = "list")
  expect_named(out, c("table", "profile", "ggplot", "kable"))
  expect_s3_class(out$ggplot, "ggplot")
  expect_s3_class(out$kable, "knitr_kable")
  expect_equal(nrow(out$profile), 8L)
  expect_true(all(out$profile$band_low <= out$profile$band_high,
                  na.rm = TRUE))
  # Same seed, same table as the dataframe output.
  df <- RMlocdepGammaSlope(items, pairs = list(c("q1", "q2"), c("q3", "q4")),
                           iterations = 30, cal_iterations = 5, seed = 1,
                           output = "dataframe")
  expect_equal(out$table, df)
})

test_that("grouped gamma pools strata, matching the pooled gamma overall", {
  X <- as.matrix(items)
  m <- max(X) + 1L
  G <- outer(seq_len(m), seq_len(m), function(a, b) as.numeric(b > a))
  s <- .lgs_slope(X, 1L, 2L, m, G, t(G))
  # A single group spanning everything reproduces the pooled coefficient.
  lab <- levels(cut(0, c(-Inf, Inf), include.lowest = TRUE))
  expect_equal(.lgs_bin(s$strata, c(-Inf, Inf), lab), s$gamma)
  # Comparable pairs over all groups add up to the pooled C + D.
  expect_equal(.lgs_bin(s$strata, c(-Inf, Inf), lab, what = "pairs"),
               sum(s$strata$weight_k))
})

test_that("profile carries pairs and a percentile within 0-100", {
  out <- RMlocdepGammaSlope(items, pairs = c("q1", "q2"), iterations = 30,
                            cal_iterations = 5, seed = 1, output = "list")
  pr <- out$profile
  expect_true(all(c("pairs", "percentile") %in% names(pr)))
  expect_true(all(pr$pairs >= 0))
  ok <- is.finite(pr$percentile)
  expect_true(any(ok))
  expect_true(all(pr$percentile[ok] >= 0 & pr$percentile[ok] <= 100))
})

test_that("ggplot output builds, with and without the band", {
  for (eb in c(TRUE, FALSE)) {
    p <- RMlocdepGammaSlope(items, pairs = c("q1", "q2"), iterations = 30,
                            cal_iterations = 5, seed = 1, error_band = eb,
                            output = "ggplot")
    expect_s3_class(p, "ggplot")
    expect_silent(ggplot2::ggplot_build(p))
  }
})
