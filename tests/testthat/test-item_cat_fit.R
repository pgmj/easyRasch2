# Tests for RMitemCatFit(), RMitemCatFitPlot() and their internal helpers.

# PCM data, items with four thresholds (five categories). `swap` recodes
# categories 1 and 2 of item 1 after simulation, a misfit with ordered
# threshold estimates.
make_pcm <- function(n = 300, k = 5, seed = 1L, swap = FALSE) {
  set.seed(seed)
  thr <- lapply(seq_len(k), function(i) c(-1.5, -0.5, 0.5, 1.5) + (i - (k + 1) / 2) * 0.3)
  X <- sim_partial_score(thr, stats::rnorm(n))
  if (swap) {
    x <- X[, 1L]
    X[x == 1L, 1L] <- 2L
    X[x == 2L, 1L] <- 1L
  }
  df <- as.data.frame(X)
  colnames(df) <- paste0("I", seq_len(k))
  df
}

reset_catfit_notices <- function() {
  for (cr in c("fwer", "fdr_bh", "fdr_by", "none")) {
    rlang::reset_message_verbosity(paste0("easyRasch2_catfit_low_iterations_", cr))
  }
}

# ---------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------
test_that(".cond_cat_probs matches brute-force enumeration", {
  thr <- list(c(-0.5, 0.7), c(0.2, -0.3), c(-1, 0, 1.2))
  P <- easyRasch2:::.cond_cat_probs(thr)
  m <- lengths(thr)
  pats <- as.matrix(expand.grid(lapply(m, function(mi) 0:mi)))
  w <- apply(pats, 1L, function(x) {
    prod(vapply(seq_along(thr), function(i) {
      exp(-sum(thr[[i]][seq_len(x[i])]))
    }, numeric(1L)))
  })
  r <- rowSums(pats)
  for (i in seq_along(thr)) {
    for (s in 0:sum(m)) {
      sel <- r == s
      brute <- vapply(0:m[i], function(j) {
        sum(w[sel & pats[, i] == j]) / sum(w[sel])
      }, numeric(1L))
      expect_equal(P[[i]][s + 1L, ], brute, tolerance = 1e-12)
    }
  }
})

test_that(".sim_given_totals keeps the totals and follows P(X = j | r)", {
  thr <- list(c(-0.5, 0.7), c(0.2, -0.3), c(-1, 0, 1.2))
  totals <- rep(3L, 20000L)
  set.seed(11)
  Xs <- easyRasch2:::.sim_given_totals(thr, totals)
  expect_identical(as.integer(rowSums(Xs)), totals)
  P <- easyRasch2:::.cond_cat_probs(thr)
  for (i in seq_along(thr)) {
    obs <- tabulate(Xs[, i] + 1L, nbins = length(thr[[i]]) + 1L) / length(totals)
    expect_equal(obs, P[[i]][4L, ], tolerance = 0.02)
  }
})

test_that(".pav agrees with stats::isoreg and pools ties", {
  set.seed(2)
  p <- sort(stats::runif(40))
  y <- stats::rbinom(40, 1, p)
  pv <- easyRasch2:::.pav(p, y)
  expect_equal(pv$cep, stats::isoreg(p, y)$yf, tolerance = 1e-12)
  expect_false(is.unsorted(pv$cep))
  # Tied forecasts are pooled before the regression.
  pv2 <- easyRasch2:::.pav(c(0.2, 0.2, 0.5, 0.5), c(1, 0, 0, 0))
  expect_equal(pv2$p, c(0.2, 0.5))
  expect_equal(pv2$n, c(2L, 2L))
  expect_equal(pv2$cep, c(0.25, 0.25))
})

test_that(".mcb_vector is non-negative, one value per event", {
  prep <- easyRasch2:::.catfit_prepare(make_pcm(n = 200, k = 4))
  mcb <- easyRasch2:::.mcb_vector(prep$X, prep$r, prep$P)
  expect_length(mcb, length(prep$event_item))
  expect_true(all(mcb >= -1e-12))
})

test_that(".catfit_pvalues: floors, ordering and the step-down", {
  set.seed(3)
  event_item <- rep(1:3, each = 2L)
  sim <- matrix(stats::rexp(6 * 99), 6)
  # Observed far above every simulated value for item 1, at the median for
  # the others.
  obs <- c(50, 50, apply(sim[3:6, ], 1L, stats::median))
  for (cr in c("fwer", "fdr_bh", "fdr_by", "none")) {
    pv <- easyRasch2:::.catfit_pvalues(obs, sim, event_item, cr)
    expect_equal(pv$p_item[1L], 1 / 100)
    expect_true(all(pv$p_item >= 1 / 100 & pv$p_item <= 1))
    expect_true(all(pv$p_event >= 1 / 100 & pv$p_event <= 1))
    expect_true(all(pv$padj >= pv$p_item - 1e-12))
  }
  pv <- easyRasch2:::.catfit_pvalues(obs, sim, event_item, "fwer")
  expect_equal(pv$padj[1L], 1 / 100)
  # An observed value equal to every simulated value gives p = 1.
  flat <- easyRasch2:::.catfit_pvalues(rep(1, 2), matrix(1, 2, 20), c(1L, 1L), "none")
  expect_equal(flat$p_item, 1)
  expect_equal(flat$p_event, c(1, 1))
})

test_that(".catfit_pvalues step-down equals an independent implementation", {
  set.seed(4)
  event_item <- rep(1:4, each = 3L)
  pool <- matrix(stats::rgamma(12 * 200, 2), 12)
  pv <- easyRasch2:::.catfit_pvalues(pool[, 1L], pool[, -1L], event_item, "fwer")
  Z <- t(apply(pool, 1L, function(t) (t - mean(t)) / stats::sd(t)))
  Tm <- vapply(1:4, function(i) apply(Z[event_item == i, ], 2L, max), numeric(200))
  p_item <- colMeans(sweep(Tm, 2L, Tm[1L, ], `>=`))
  ord <- order(Tm[1L, ], decreasing = TRUE)
  run <- rep(-Inf, 199)
  p <- numeric(4)
  for (j in 4:1) {
    run <- pmax(run, Tm[-1L, ord[j]])
    p[j] <- (1 + sum(run >= Tm[1L, ord[j]])) / 200
  }
  ref <- numeric(4)
  ref[ord] <- pmin(cummax(p), 1)
  expect_equal(pv$p_item, p_item)
  expect_equal(pv$padj, pmax(ref, p_item))
})

test_that(".score_group_labels gives at most the requested groups", {
  set.seed(5)
  r <- sample(1:15, 300, replace = TRUE)
  g <- easyRasch2:::.score_group_labels(
    r, easyRasch2:::.cicc_class_bins(r, "quantile", 4L))
  expect_s3_class(g, "factor")
  expect_lte(nlevels(g), 4L)
  expect_length(g, 300L)
  expect_false(anyNA(g))
  # Groups do not overlap in score.
  # Unnamed, so the en-dash labels never pass through names() (C locale).
  lims <- t(vapply(levels(g), function(l) range(r[g == l]), numeric(2),
                   USE.NAMES = FALSE))
  expect_true(all(lims[-1L, 1L] > lims[-nrow(lims), 2L]))
})

# ---------------------------------------------------------------------
# RMitemCatFit()
# ---------------------------------------------------------------------
test_that("RMitemCatFit validates its arguments", {
  df <- make_pcm(n = 150, k = 4)
  expect_error(RMitemCatFit(df, iterations = 10), "integer >= 20")
  expect_error(RMitemCatFit(df, iterations = 20, item_labels = c("a", "b")),
               "same length")
  expect_error(RMitemCatFit(df, iterations = 20,
                            item_labels = c("a", "a", "b", "c")), "unique")
  expect_error(RMitemCatFit(df, iterations = 20, correction = "holm"))
  expect_error(RMitemCatFit(df, iterations = 20, output = "plot"))
})

test_that("RMitemCatFit stops on an empty category", {
  df <- make_pcm(n = 150, k = 4)
  df$I2[df$I2 == 2L] <- 1L
  expect_error(RMitemCatFit(df, iterations = 20),
               class = "easyRasch2_category_error")
})

test_that("RMitemCatFit and RMitemCatFitPlot stop on an extreme-only category", {
  df <- make_pcm(n = 150, k = 4)
  # Category 4 of I1 used only by respondents with a perfect total score.
  df$I1[df$I1 == 4L] <- 3L
  df[1:5, ] <- 4L
  err <- expect_error(RMitemCatFit(df, iterations = 20),
                      class = "easyRasch2_category_error")
  expect_identical(err$items, "I1")
  expect_match(conditionMessage(err), "I1 (category 4)", fixed = TRUE)
  expect_match(conditionMessage(err), "RMitemCatFit() stops here", fixed = TRUE)
  expect_error(RMitemCatFitPlot(df, type = "adjacent"),
               class = "easyRasch2_category_error")
})

test_that("RMitemCatFit dataframe output has the documented columns", {
  reset_catfit_notices()
  df <- make_pcm(n = 250, k = 4)
  res <- suppressMessages(RMitemCatFit(df, iterations = 40, parallel = FALSE, seed = 1,
                                       output = "dataframe"))
  expect_s3_class(res, "data.frame")
  expect_identical(names(res), c("item", paste0("mcb_", 1:4),
                                 paste0("p_", 1:4), "p", "padj"))
  expect_identical(res$item, colnames(df))
  ps <- unlist(res[, c(paste0("p_", 1:4), "p", "padj")])
  expect_true(all(ps > 0 & ps <= 1))
  expect_true(all(res$padj >= res$p - 1e-12))
  expect_true(all(unlist(res[, paste0("mcb_", 1:4)]) >= -1e-12))
})

test_that("RMitemCatFit is reproducible with a seed", {
  df <- make_pcm(n = 200, k = 4)
  a <- suppressMessages(RMitemCatFit(df, iterations = 30, parallel = FALSE, seed = 7, output = "dataframe"))
  b <- suppressMessages(RMitemCatFit(df, iterations = 30, parallel = FALSE, seed = 7, output = "dataframe"))
  expect_identical(a, b)
})

test_that("RMitemCatFit flags an item with swapped categories", {
  df <- make_pcm(n = 500, k = 5, seed = 2L, swap = TRUE)
  res <- suppressMessages(RMitemCatFit(df, iterations = 60, parallel = FALSE, seed = 1,
                                       output = "dataframe"))
  expect_equal(which.min(res$p), 1L)
  expect_lt(res$padj[1L], 0.05)
})

test_that("RMitemCatFit list output carries what RMitemCatFitPlot needs", {
  df <- make_pcm(n = 200, k = 4)
  # 30 iterations cannot reach the BH threshold, which the function says.
  expect_warning(
    fit <- suppressMessages(RMitemCatFit(df, iterations = 30, parallel = FALSE, seed = 3,
                                         correction = "fdr_bh", output = "list")),
    "out of reach"
  )
  expect_s3_class(fit, "RMitemCatFit")
  expect_named(fit, c("table", "correction", "iterations", "iterations_used",
                      "n_used", "n_total", "qualifiers", "item_labels",
                      "prep", "sims", "kable"))
  expect_identical(fit$correction, "fdr_bh")
  expect_identical(fit$iterations, 30L)
  expect_lte(fit$iterations_used, 30L)
  expect_equal(ncol(fit$sims$mcb), fit$iterations_used)
  expect_equal(ncol(fit$sims$cep), 30L)
  expect_equal(ncol(fit$sims$rest), fit$iterations_used)
  expect_s3_class(fit$kable, "knitr_kable")
  expect_match(paste(fit$kable, collapse = "\n"),
               .correction_label("fdr_bh"), fixed = TRUE)
})

test_that("RMitemCatFit kable output has a caption naming the correction", {
  df <- make_pcm(n = 200, k = 4)
  tab <- suppressMessages(RMitemCatFit(df, iterations = 25, parallel = FALSE, seed = 1))
  expect_s3_class(tab, "knitr_kable")
  txt <- paste(tab, collapse = "\n")
  expect_match(txt, "Item p")
  expect_match(txt, "Adjusted p")
  expect_match(txt, .correction_label("fwer"), fixed = TRUE)
})

test_that("RMitemCatFit uses complete cases and reports them", {
  df <- make_pcm(n = 250, k = 4)
  df$I3[c(1, 5, 9)] <- NA
  fit <- suppressMessages(RMitemCatFit(df, iterations = 25, parallel = FALSE, seed = 1,
                                       output = "list"))
  expect_identical(fit$n_total, 250L)
  expect_true("complete cases" %in% fit$qualifiers)
  expect_lte(fit$n_used, 247L)
})

test_that("RMitemCatFit notes fewer than 400 iterations", {
  reset_catfit_notices()
  df <- make_pcm(n = 150, k = 4)
  expect_message(RMitemCatFit(df, iterations = 20, parallel = FALSE, seed = 1, output = "dataframe"),
                 "below the recommended 400")
})

test_that("RMitemCatFit gives the same result in parallel", {
  skip_on_cran()
  skip_if_not_installed("mirai")
  df <- make_pcm(n = 200, k = 4)
  seq <- suppressMessages(RMitemCatFit(df, iterations = 24, parallel = FALSE, seed = 5,
                                       output = "dataframe"))
  par <- suppressMessages(RMitemCatFit(df, iterations = 24, seed = 5,
                                       parallel = TRUE, n_cores = 2L,
                                       output = "dataframe"))
  expect_identical(par, seq)
})

# ---------------------------------------------------------------------
# RMitemCatFitPlot()
# ---------------------------------------------------------------------
test_that("RMitemCatFitPlot validates its arguments", {
  df <- make_pcm(n = 150, k = 4)
  expect_error(RMitemCatFitPlot(df, type = "bars"))
  expect_error(RMitemCatFitPlot(df, class_intervals = 1), "integer >= 2")
  expect_error(RMitemCatFitPlot(df, class_intervals = 2.5), "integer >= 2")
  expect_error(RMitemCatFitPlot(df, class_intervals = Inf), "integer >= 2")
  expect_error(RMitemCatFitPlot(df, grouping = "manual"), "requires `score_breaks`")
  expect_error(RMitemCatFitPlot(df, score_breaks = 3), "only used with grouping")
  expect_error(RMitemCatFitPlot(df, grouping = "manual", score_breaks = 99),
               "above the maximum")
  expect_error(RMitemCatFitPlot(df, type = "restscore", iterations = 5),
               "integer >= 20")
  expect_error(RMitemCatFitPlot(df, conf_level = 1.2), "in \\(0, 1\\)")
  expect_error(RMitemCatFitPlot(df, fit = list()), "result of RMitemCatFit")
})

test_that("RMitemCatFitPlot returns a ggplot for every type", {
  skip_if_not_installed("ggplot2")
  df <- make_pcm(n = 200, k = 4)
  for (tp in c("residuals", "adjacent", "restscore", "calibration")) {
    p <- suppressMessages(RMitemCatFitPlot(df, type = tp, iterations = 20, parallel = FALSE, seed = 1))
    expect_s3_class(p, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p))
  }
})

test_that("RMitemCatFitPlot dataframe output has the documented columns", {
  df <- make_pcm(n = 200, k = 4)
  cols <- list(
    residuals = c("item", "score_group", "category", "observed", "expected", "z",
                  "lower", "upper", "iterations_used"),
    adjacent = c("item", "pair", "score", "n_pair", "observed", "expected",
                 "lower", "upper"),
    restscore = c("item", "statistic", "category", "observed", "lower", "upper",
                "iterations_used"),
    calibration = c("item", "event", "predicted", "cep", "n", "lower", "upper")
  )
  for (tp in names(cols)) {
    d <- RMitemCatFitPlot(df, type = tp, iterations = 20, parallel = FALSE, seed = 1,
                          output = "dataframe")
    expect_identical(names(d), cols[[tp]], info = tp)
    expect_identical(levels(d$item), colnames(df), info = tp)
  }
})

test_that("residuals: observed and expected counts agree per item and category", {
  # The category counts are sufficient for the CML estimates, so summed over
  # score groups the residual counts vanish.
  df <- make_pcm(n = 300, k = 4)
  d <- RMitemCatFitPlot(df, type = "residuals", output = "dataframe")
  tot <- stats::aggregate(cbind(observed, expected) ~ item + category, d, sum)
  expect_equal(tot$observed, tot$expected, tolerance = 1e-4)
})

test_that("residuals: every grouping gives labelled, non-empty score groups", {
  df <- make_pcm(n = 300, k = 4)
  r <- .catfit_prepare(df)$r
  sc <- RMitemCatFitPlot(df, type = "residuals", grouping = "score",
                         output = "dataframe")
  expect_identical(nlevels(sc$score_group), length(unique(r)))
  expect_identical(levels(sc$score_group)[1L], paste("Score", min(r)))
  w <- RMitemCatFitPlot(df, type = "residuals", grouping = "width",
                        class_intervals = 3, output = "dataframe")
  expect_lte(nlevels(w$score_group), 3L)
  m <- RMitemCatFitPlot(df, type = "residuals", grouping = "manual",
                        score_breaks = c(4, 8), output = "dataframe")
  expect_identical(nlevels(m$score_group), 3L)
  expect_match(levels(m$score_group)[2L], "^Scores 4.7$")
  # Default: 5 equal-count groups, and the caption names the grouping.
  d <- RMitemCatFitPlot(df, type = "residuals", output = "dataframe")
  expect_identical(nlevels(d$score_group), 5L)
  p <- RMitemCatFitPlot(df, type = "residuals")
  expect_match(p$labels$caption, "Class intervals")
})

test_that("residuals: no reference range or lines without a fit", {
  skip_if_not_installed("ggplot2")
  df <- make_pcm(n = 200, k = 4)
  d <- RMitemCatFitPlot(df, type = "residuals", output = "dataframe")
  expect_true(all(is.na(d$lower) & is.na(d$upper) & is.na(d$iterations_used)))
  p <- RMitemCatFitPlot(df, type = "residuals")
  hl <- Filter(function(l) inherits(l$geom, "GeomHline"), p$layers)
  expect_length(hl, 1L)  # the zero line only
  expect_equal(hl[[1L]]$data$yintercept, 0)
  expect_false(any(vapply(p$layers, function(l) inherits(l$geom, "GeomTile"),
                          logical(1L))))
})

test_that("residuals: simulated ranges from a fit, for any score grouping", {
  skip_if_not_installed("ggplot2")
  df <- make_pcm(n = 250, k = 4)
  fit <- suppressMessages(RMitemCatFit(df, iterations = 40, parallel = FALSE, seed = 4,
                                       output = "list"))
  expect_length(fit$sims$seeds, fit$iterations_used)
  expect_length(fit$sims$thr, fit$iterations_used)
  s0 <- .Random.seed
  for (g in list(list(grouping = "quantile", class_intervals = 3L),
                 list(grouping = "score"),
                 list(grouping = "manual", score_breaks = c(4L, 8L)))) {
    a <- do.call(RMitemCatFitPlot, c(list(df, type = "residuals", fit = fit,
                                          parallel = FALSE,
                                          output = "dataframe"), g))
    b <- do.call(RMitemCatFitPlot, c(list(df, type = "residuals",
                                          output = "dataframe"), g))
    expect_identical(a$z, b$z)
    # NA only in cells no respondent can reach (zero variance), as for z.
    ok <- !is.na(a$lower)
    expect_identical(ok, !is.na(a$z))
    expect_true(all(a$lower[ok] <= a$upper[ok]))
    expect_true(all(a$iterations_used == fit$iterations_used))
  }
  # Regenerating the simulated datasets leaves the caller's RNG alone.
  expect_identical(.Random.seed, s0)
  # Regenerated datasets are the ones RMitemCatFit() refitted: their
  # thresholds re-estimate to the stored ones.
  b1 <- 1L
  set.seed(fit$sims$seeds[b1], kind = "Mersenne-Twister",
           normal.kind = "Inversion", sample.kind = "Rejection")
  Xb <- .sim_given_totals(fit$prep$thr, fit$prep$r)
  expect_equal(unname(.fit_cml_thresholds(Xb)), unname(fit$sims$thr[[b1]]))
  p <- RMitemCatFitPlot(df, type = "residuals", fit = fit, parallel = FALSE)
  expect_true(any(vapply(p$layers, function(l) inherits(l$geom, "GeomTile"),
                         logical(1L))))
  expect_no_error(ggplot2::ggplot_build(p))
  # A fit without the stored seeds (older version) gives a clear error.
  old <- fit
  old$sims$seeds <- NULL
  expect_error(RMitemCatFitPlot(df, type = "residuals", fit = old),
               "Rerun RMitemCatFit")
})

test_that("adjacent: binomial bands are ordered and within [0, 1]", {
  # The band is a pair of binomial quantiles, so with few respondents and an
  # expected share near 0 or 1 it need not contain the expected share.
  df <- make_pcm(n = 200, k = 4)
  d <- RMitemCatFitPlot(df, type = "adjacent", output = "dataframe")
  expect_true(all(d$lower <= d$upper))
  expect_true(all(d$lower >= 0 & d$upper <= 1))
  expect_true(all(d$observed >= 0 & d$observed <= 1))
  expect_equal(d$lower, stats::qbinom(0.025, d$n_pair, d$expected) / d$n_pair)
})

test_that("calibration and rest-score plots reuse the simulations of a fit", {
  df <- make_pcm(n = 200, k = 4)
  fit <- suppressMessages(RMitemCatFit(df, iterations = 30, parallel = FALSE, seed = 9,
                                       output = "list"))
  # Same seed and iterations: the per-iteration draws are the same, so the
  # calibration band from the fit equals the band simulated by the plot.
  a <- RMitemCatFitPlot(df, type = "calibration", fit = fit, output = "dataframe")
  expect_identical(RMitemCatFitPlot(df, fit = fit, output = "dataframe"), a)
  b <- RMitemCatFitPlot(df, type = "calibration", iterations = 30,
                        parallel = FALSE, seed = 9,
                        output = "dataframe")
  expect_equal(a, b)
  f <- RMitemCatFitPlot(df, type = "restscore", fit = fit, output = "dataframe")
  expect_true(all(f$iterations_used == fit$iterations_used))
})

test_that("RMitemCatFitPlot shows each item's adjusted p with a fit", {
  skip_if_not_installed("ggplot2")
  df <- make_pcm(n = 200, k = 4)
  fit <- suppressMessages(RMitemCatFit(df, iterations = 30, parallel = FALSE, seed = 9,
                                       output = "list"))
  p <- RMitemCatFitPlot(df, type = "residuals", fit = fit, parallel = FALSE)
  strips <- levels(p$data$item)
  expect_length(strips, 4L)
  expect_true(all(grepl("\n|<br>", strips)))
  expect_true(all(startsWith(strips, colnames(df))))
  expect_match(p$labels$caption, "RMitemCatFit")
})

test_that("RMitemCatFitPlot marks adjusted p < .05 in the strips", {
  skip_if_not_installed("ggplot2")
  df <- make_pcm(n = 400, k = 4, swap = TRUE)
  fit <- suppressMessages(RMitemCatFit(df, iterations = 40, parallel = FALSE, seed = 2,
                                       output = "list"))
  sig <- fit$table$padj < 0.05
  expect_true(sig[1L])
  p <- RMitemCatFitPlot(df, fit = fit)
  strips <- levels(p$data$item)
  if (requireNamespace("ggtext", quietly = TRUE)) {
    expect_identical(grepl("**p", strips, fixed = TRUE), sig)
    expect_match(p$labels$caption, "in bold when below .05")
    # Labels are escaped, not read as markdown.
    q <- RMitemCatFitPlot(df, fit = fit,
                          item_labels = c("a*b*", "c_d", "<e>", "f"))
    expect_match(levels(q$data$item)[1L], "^a&#42;b&#42;")
    expect_match(levels(q$data$item)[3L], "^&lt;e>")
    expect_no_error(ggplot2::ggplotGrob(q))
    # Labels that start like a list, heading or quote must still draw.
    # ggplot_build() does not draw the strips, so use ggplotGrob().
    b <- RMitemCatFitPlot(df, fit = fit,
                          item_labels = c("1. Feeling down", "- Worry",
                                          "# Sleep", "> [Pain](x) 2)"))
    expect_match(levels(b$data$item)[1L], "^1&#46; Feeling")
    expect_no_error(ggplot2::ggplotGrob(b))
  } else {
    expect_identical(endsWith(strips, " *"), sig)
  }
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("RMitemCatFitPlot stops when the fit comes from other data", {
  df <- make_pcm(n = 200, k = 4)
  fit <- suppressMessages(RMitemCatFit(df, iterations = 25, parallel = FALSE, seed = 1,
                                       output = "list"))
  expect_error(RMitemCatFitPlot(make_pcm(n = 200, k = 4, seed = 2L),
                                fit = fit),
               "different data")
})

test_that("residuals: impossible categories get no legend key and a caption note", {
  # Five items scored 0-3: in these data the top group is scores 13-14,
  # which rule out category 0, so z is NA there (zero variance).
  df <- as.data.frame(phq9[1:300, 1:5])
  tab <- RMitemCatFitPlot(df, type = "residuals", output = "dataframe")
  expect_true(any(is.na(tab$z)))
  p <- RMitemCatFitPlot(df, type = "residuals")
  fill <- ggplot2::ggplot_build(p)$plot$scales$get_scales("fill")
  expect_false(anyNA(fill$get_limits()))
  # The caption is wrapped with line breaks: collapse them before matching.
  flat <- function(x) gsub("\\s+", " ", x)
  expect_match(flat(p$labels$caption), "categories that cannot occur",
               fixed = TRUE)

  # Dichotomous items: both categories are possible at every non-extreme
  # score, so there are no empty cells and no note.
  set.seed(2)
  thr <- lapply(seq(-1, 1, length.out = 6), function(b) b)
  d2 <- as.data.frame(sim_partial_score(thr, stats::rnorm(300)))
  colnames(d2) <- paste0("I", seq_len(6))
  tab2 <- RMitemCatFitPlot(d2, type = "residuals", output = "dataframe")
  expect_false(anyNA(tab2$z))
  p2 <- RMitemCatFitPlot(d2, type = "residuals")
  expect_no_match(flat(p2$labels$caption), "categories that cannot occur",
                  fixed = TRUE)
})
