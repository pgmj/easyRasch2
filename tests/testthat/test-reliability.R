# Tests for RMreliability() and RMUreliability()

make_dichotomous <- function(n = 200, k = 10, seed = 1L) {
  set.seed(seed)
  df <- as.data.frame(matrix(sample(0:1, n * k, replace = TRUE), n, k))
  colnames(df) <- paste0("I", seq_len(k))
  df
}

# ---------------------------------------------------------------------
# RMreliability() -- input validation
# ---------------------------------------------------------------------
test_that("RMreliability errors when data has non-zero minimum", {
  df <- make_dichotomous() + 1L
  expect_error(RMreliability(df), regexp = "scored starting at 0")
})

# ---------------------------------------------------------------------
# RMreliability() -- output structure (no bootstrap path)
# ---------------------------------------------------------------------
test_that("RMreliability output = 'dataframe' returns four reliability rows", {
  skip_on_cran()
  skip_if_not_installed("eRm")
  skip_if_not_installed("mirt")
  skip_if_not_installed("ggdist")
  df <- make_dichotomous()
  res <- RMreliability(df, draws = 50, rmu_iter = 20,
                       output = "dataframe", seed = 1)
  expect_s3_class(res, "data.frame")
  # Four metrics: alpha, PSI, Empirical, RMU
  expect_true(nrow(res) >= 4L)
  expect_true(all(c("metric", "estimate") %in% names(res)))
  # All point estimates should be finite numerics
  expect_true(all(is.finite(res$estimate)))
  # All estimates should be in plausible reliability range
  expect_true(all(res$estimate >= -1 & res$estimate <= 1))
})

test_that("RMreliability output = 'kable' returns knitr_kable", {
  skip_on_cran()
  skip_if_not_installed("eRm")
  skip_if_not_installed("mirt")
  skip_if_not_installed("ggdist")
  skip_if_not_installed("knitr")
  df <- make_dichotomous()
  out <- RMreliability(df, draws = 30, rmu_iter = 10,
                       output = "kable", seed = 1)
  expect_s3_class(out, "knitr_kable")
})

# ---------------------------------------------------------------------
# RMUreliability() -- input validation
# ---------------------------------------------------------------------
test_that("RMUreliability errors when fewer than 2 columns", {
  skip_if_not_installed("ggdist")
  m <- matrix(rnorm(50), nrow = 50, ncol = 1)
  expect_error(RMUreliability(m), regexp = "at least 2 columns")
})

test_that("RMUreliability errors when level is out of range", {
  skip_if_not_installed("ggdist")
  m <- matrix(rnorm(200), nrow = 50, ncol = 4)
  expect_error(RMUreliability(m, level = 0), regexp = "between 0 and 1")
  expect_error(RMUreliability(m, level = 1), regexp = "between 0 and 1")
})

# ---------------------------------------------------------------------
# RMUreliability() -- output structure
# ---------------------------------------------------------------------
test_that("RMUreliability on synthetic high-reliability draws returns plausible structure", {
  skip_if_not_installed("ggdist")
  # Build draws with a strong common signal -> high reliability expected
  set.seed(42)
  n_subj  <- 100
  n_draws <- 20
  theta   <- stats::rnorm(n_subj, mean = 0, sd = 1)
  draws   <- matrix(NA_real_, nrow = n_subj, ncol = n_draws)
  for (j in seq_len(n_draws)) {
    draws[, j] <- theta + stats::rnorm(n_subj, sd = 0.3)
  }
  res <- RMUreliability(draws)
  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 1L)
  expect_true(all(c("rmu_estimate", "hdci_lowerbound",
                    "hdci_upperbound") %in% names(res)))
  expect_true(is.finite(res$rmu_estimate))
  # Strong signal should give reliability well above 0.5
  expect_gt(res$rmu_estimate, 0.5)
})

# ---------------------------------------------------------------------
# RMreliability() -- bootstrap path (sequential)
# ---------------------------------------------------------------------
test_that("RMreliability with boot = TRUE (sequential) returns finite CIs", {
  skip_on_cran()
  skip_if_not_installed("eRm")
  skip_if_not_installed("mirt")
  skip_if_not_installed("ggdist")
  df <- make_dichotomous(n = 150, k = 8)
  # mirt may warn that the log-likelihood is still increasing on this small
  # simulated set; the test checks the CIs, not convergence.
  res <- suppressWarnings(
    RMreliability(df, draws = 30, rmu_iter = 5,
                  boot = TRUE, boot_iter = 10, parallel = FALSE,
                  seed = 42, output = "dataframe")
  )
  expect_s3_class(res, "data.frame")
  psi_row  <- res[res$metric == "PSI", ]
  marg_row <- res[res$metric == "Marginal (curve mean)", ]
  expect_true(is.finite(psi_row$lower)  && is.finite(psi_row$upper))
  expect_true(is.finite(marg_row$lower) && is.finite(marg_row$upper))
  expect_match(psi_row$notes, "bootstrap resamples")
})

test_that("Marginal is the bounded ratio form, not Green's subtractive one", {
  skip_on_cran()
  # Six short dichotomous items on a narrow trait: the case where the
  # subtractive form leaves (0, 1) and used to be floored at 0.
  set.seed(11)
  n <- 500
  theta <- stats::rnorm(n, 0, 0.35)
  b <- seq(-1, 1, length.out = 6L)
  df <- as.data.frame(vapply(b, function(bi) {
    stats::rbinom(n, 1L, stats::plogis(theta - bi))
  }, numeric(n)))
  colnames(df) <- paste0("I", seq_along(b))

  thr <- easyRasch2:::.fit_cml_thresholds(as.matrix(df))
  lat <- easyRasch2:::.latent_moments(as.matrix(df), thr)
  sigma <- lat$sd
  g <- seq(lat$mean - 6 * sigma, lat$mean + 6 * sigma, length.out = 161L)
  w <- stats::dnorm(g, lat$mean, sigma)
  w <- w / sum(w)
  sem2 <- 1 / easyRasch2:::.test_information(thr, g)

  marg <- easyRasch2:::.marginal_rxx(df, thr_list = thr)
  expect_equal(marg, sum(w * (sigma^2 / (sigma^2 + sem2))))
  expect_gt(marg, 0)
  expect_lt(marg, 1)
  # the superseded form is negative here, and is no longer floored away
  expect_lt(1 - sum(w * sem2) / sigma^2, 0)
})

test_that("the caption defines the marginal row, not just PSI", {
  skip_on_cran()
  skip_if_not_installed("ggdist")
  df <- make_dichotomous(n = 120, k = 8)
  k <- RMreliability(df, draws = 30, rmu_iter = 3, seed = 1)
  txt <- gsub("[[:space:]]+", " ", paste(as.character(k), collapse = " "))
  # the row label alone cannot carry the definition
  expect_match(txt, "Marginal \\(curve mean\\)")
  expect_match(txt, "latent-density-weighted mean")
  # and PSI stays explained
  expect_match(txt, "WLE-based separation reliability")
})

# ---------------------------------------------------------------------
# RMreliability() -- bootstrap path (parallel via mirai)
# ---------------------------------------------------------------------
test_that("RMreliability with boot = TRUE (parallel) runs via mirai", {
  skip_on_cran()
  skip_if_not_installed("eRm")
  skip_if_not_installed("mirt")
  skip_if_not_installed("ggdist")
  skip_if_not_installed("mirai")
  df <- make_dichotomous(n = 120, k = 6)
  res <- RMreliability(df, draws = 20, rmu_iter = 3,
                       boot = TRUE, boot_iter = 4, parallel = TRUE,
                       n_cores = 2, seed = 7, output = "dataframe")
  expect_s3_class(res, "data.frame")
  expect_true(nrow(res) >= 4L)
})

# ---------------------------------------------------------------------
# cronbach_alpha() -- internal edge cases
# ---------------------------------------------------------------------
test_that("cronbach_alpha returns NA for <2 items or zero total variance", {
  one_col <- data.frame(a = sample(0:1, 20, replace = TRUE))
  expect_true(is.na(easyRasch2:::cronbach_alpha(one_col)))
  const <- as.data.frame(matrix(1L, nrow = 30, ncol = 5))
  expect_true(is.na(easyRasch2:::cronbach_alpha(const)))
})

# ---------------------------------------------------------------------
# RMUreliability() -- warnings / verbose / degenerate columns
# ---------------------------------------------------------------------
test_that("RMUreliability warns on zero-SD columns", {
  skip_if_not_installed("ggdist")
  set.seed(1)
  m <- cbind(rnorm(60), rnorm(60), rnorm(60), 5)  # last column constant
  expect_warning(RMUreliability(m), regexp = "zero standard deviation")
})

test_that("RMUreliability warns on NA values", {
  skip_if_not_installed("ggdist")
  set.seed(2)
  m <- matrix(rnorm(60 * 4), nrow = 60, ncol = 4)
  m[1, 1] <- NA
  expect_warning(RMUreliability(m), regexp = "NA value")
})

test_that("RMUreliability prints input summary when verbose = TRUE", {
  skip_if_not_installed("ggdist")
  set.seed(3)
  m <- matrix(rnorm(60 * 4), nrow = 60, ncol = 4)
  expect_message(RMUreliability(m, verbose = TRUE), regexp = "Subjects")
})

test_that("RMreliability drops all-NA respondents instead of erroring", {
  skip_if_not_installed("ggdist")
  set.seed(42)
  df <- as.data.frame(matrix(sample(0:2, 60 * 6, replace = TRUE), nrow = 60))
  colnames(df) <- paste0("i", 1:6)
  df[3, ] <- NA

  expect_message(k <- RMreliability(df), "no responses dropped")
  expect_match(paste(as.character(k), collapse = "\n"),
               "n = 59 of 60 respondents")
})

test_that("RMreliability is reproducible with the same seed (incl. RMU)", {
  skip_if_not_installed("ggdist")
  # Regression: mirt's MH plausible-value sampler leaves the R RNG in a
  # nondeterministic state, so without the internal re-seed the RMU column
  # splits differed between identical calls.
  df <- make_dichotomous(n = 120, k = 6)
  r1 <- suppressWarnings(RMreliability(df, draws = 100, rmu_iter = 5,
                                       parallel = FALSE, seed = 42L,
                                       output = "dataframe"))
  r2 <- suppressWarnings(RMreliability(df, draws = 100, rmu_iter = 5,
                                       parallel = FALSE, seed = 42L,
                                       output = "dataframe"))
  expect_identical(r1$estimate, r2$estimate)
  expect_identical(r1$lower, r2$lower)
})

test_that("RMreliability is reproducible from a session-level set.seed()", {
  skip_on_cran()
  skip_if_not_installed("ggdist")
  # Regression: with seed = NULL the internal re-seeds were skipped, so the
  # RMU block and the bootstrap ran off the stream mirt's MH sampler had left
  # in a nondeterministic state and two calls under the same session seed
  # disagreed. A NULL seed is now drawn from the session's stream instead.
  df <- make_dichotomous(n = 120, k = 6)
  run <- function() {
    set.seed(42L)
    suppressWarnings(RMreliability(df, draws = 100, rmu_iter = 5,
                                   boot = TRUE, boot_iter = 5,
                                   parallel = FALSE, output = "dataframe"))
  }
  r1 <- run()
  r2 <- run()
  expect_identical(r1$estimate, r2$estimate)
  expect_identical(r1$lower, r2$lower)
  expect_identical(r1$upper, r2$upper)
})

test_that("statistics without rmu skips mirt and leaves the other rows unchanged", {
  skip_on_cran()
  skip_if_not_installed("mirt")
  skip_if_not_installed("ggdist")
  df <- make_dichotomous()
  full <- RMreliability(df, draws = 50, rmu_iter = 5, seed = 1,
                        boot = TRUE, boot_iter = 10, parallel = FALSE,
                        output = "dataframe")
  # The plausible-value sampler is never reached (jamovi blocks its
  # formula), so a failing fscores() must not matter.
  local_mocked_bindings(
    fscores = function(...) stop("fscores called"),
    .package = "mirt"
  )
  part <- RMreliability(df, draws = 50, rmu_iter = 5, seed = 1,
                        boot = TRUE, boot_iter = 10, parallel = FALSE,
                        statistics = c("alpha", "psi", "marginal"),
                        output = "dataframe")
  expect_identical(part, full[1:3, ])
  expect_error(RMreliability(df, statistics = "omega"))
})

test_that("statistics picks rows in the fixed order", {
  skip_on_cran()
  skip_if_not_installed("mirt")
  skip_if_not_installed("ggdist")
  df <- make_dichotomous()
  res <- RMreliability(df, draws = 50, rmu_iter = 5, seed = 1,
                       statistics = c("rmu", "alpha"), output = "dataframe")
  expect_identical(res$metric, c("Cronbach's alpha", "RMU (WLE)"))
  expect_identical(rownames(res), c("1", "2"))
})
