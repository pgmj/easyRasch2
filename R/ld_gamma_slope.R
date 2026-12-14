#' Does local dependence vary across the score range? (experimental)
#'
#' \strong{Experimental.} For an item pair already flagged by [RMlocdepQ3()]
#' or [RMlocdepGamma()], estimates whether the dependence is stronger at one
#' end of the score range than at the other. The partial gamma is computed
#' within each rest-score level, and the slope of these stratum coefficients
#' on the rest score is compared with the slope expected if the dependence
#' were equally strong across the whole range.
#'
#' Meant as a follow-up on flagged pairs, not as a screen over all pairs.
#'
#' @param data A data.frame or matrix of item responses, items scored from 0.
#'   Rows with missing responses are removed.
#' @param pairs The pair(s) to examine: a vector of two item names or column
#'   positions, or a list of such vectors.
#' @param direction One of `"auto"` (default), `"1"` or `"2"`. Partial gamma
#'   conditions on the total score minus one item of the pair, so each pair has
#'   two versions. `"1"` excludes the second item named in `pairs`, `"2"` the
#'   first. `"auto"` uses whichever gives the larger absolute partial gamma.
#' @param iterations Number of datasets simulated for the reference
#'   distribution. Default `500`. Raise it for interval limits that vary
#'   less between runs.
#' @param cal_iterations Number of datasets simulated at each of nine
#'   dependence strengths, to find the strength that reproduces the observed
#'   partial gamma. Default `50`.
#' @param conf_level Coverage of the interval and of the plot's reference
#'   band. Default `0.95`.
#' @param class_intervals Integer >= 2. Number of rest-score groups (quantile
#'   grouping) in the plot. Default `4`, as in [RMitemICCPlot()]. Fewer groups
#'   are formed when rest scores tie at the boundaries. Does not affect the
#'   slope, which uses every rest-score level.
#' @param error_band Logical. Draw the grey reference band in the plot.
#'   Default `TRUE`.
#' @param seed Optional integer for reproducible results.
#' @param output `"kable"` (default), `"dataframe"`, `"ggplot"`, or `"list"`
#'   for all results together.
#'
#' @details
#' \strong{The statistic.} Within each level of the rest score, partial gamma
#' is computed for the pair. The stratum coefficients are regressed on the rest
#' score by weighted least squares, weighting each stratum by its number of
#' concordant plus discordant response pairs, the same weights that pool them
#' into the partial gamma of [RMlocdepGamma()]. The slope is expressed per
#' standard deviation of the rest score, so it reads as the change in partial
#' gamma between respondents one SD apart. A positive slope means the
#' dependence is stronger among high scorers, a negative slope among low
#' scorers. The slope captures a steady increase or decrease across the score
#' range. Dependence that is stronger at both ends, or only in the middle,
#' leaves the slope close to its expected value; look at the plot for such
#' patterns.
#'
#' \strong{The reference.} Even when the dependence is equally strong
#' everywhere, the stratum coefficients are not flat, and the slope is
#' generally not zero. The simulation holds the odds ratio between adjacent
#' categories of the two items constant, but partial gamma also depends on
#' how many categories are in use within a stratum: the more categories, the
#' higher gamma at the same odds ratio. Toward the ends of the rest score
#' fewer categories are in use, because the first item is part of the rest
#' score, which limits its range, and because responses pile up at the floor
#' or ceiling, so gamma is lower there. In the sparsest strata, with only a
#' handful of comparable response pairs, gamma is mostly exactly 1 or -1, and
#' its sign can depend on a single respondent. The expected slope is therefore
#' simulated. Datasets are
#' drawn from the partial credit model fitted to `data` (CML item thresholds,
#' WLE person locations resampled), with response dependence added to the pair
#' at the strength that reproduces its observed partial gamma. The expected
#' slope is the median slope across these datasets. The difference between the
#' observed and expected slope estimates how much the dependence changes across
#' the score range beyond what constant dependence produces, and the interval
#' is formed from the quantiles of the simulated slopes around it.
#'
#' The reference is deliberately not drawn under local independence. That
#' would ask whether the pair is dependent at all, which the Q3 or partial
#' gamma analysis that flagged it has already answered.
#'
#' \strong{Reading the result.} An interval that excludes zero indicates that
#' the dependence is concentrated toward one end of the scale. That points at
#' a floor or ceiling effect, or a response process shared only among low or
#' high scorers, and suggests that a remedy assuming constant dependence (a
#' testlet, a polytomous super-item, a single loglinear interaction term) may
#' not fit the pair.
#'
#' An interval that includes zero is \strong{not} evidence that the dependence
#' is constant. Detecting that an association varies takes far more data than
#' detecting the association itself, and below several hundred respondents
#' only large changes are detectable. If the aim is to combine the pair into a
#' super-item, build it and check its fit directly with [RMitemCatFit()] and
#' the item fit and local dependence functions.
#'
#' \strong{Calibration.} In a simulation with partial credit data from the
#' [phq9] thresholds, 9 items, one dependent pair at partial gamma about .48,
#' 500 replications per condition, `iterations = 400` and
#' `cal_iterations = 40`, the 95% interval excluded zero in
#' 4.4% to 5.0% of replications when the dependence was constant (n = 300,
#' 600 and 1000). When the dependence was about 7 times stronger one SD above
#' the mean than one SD below, it excluded zero in 48%, 87% and 99% of
#' replications at the same sample sizes, and when it was about 2.7 times
#' stronger, in 18%, 37% and 65%.
#'
#' \strong{Why experimental.} That simulation generated constant dependence
#' with the same mechanism the reference uses, and examined a pre-specified
#' pair rather than one selected for being flagged. The interval assumes that the simulated slopes
#' vary about as much when the dependence changes across the range as when it
#' does not. The observed partial gamma of a flagged pair tends to be inflated
#' by selection, which makes the reference somewhat conservative. Dichotomous
#' items give few comparable pairs per stratum, so the interval is wide.
#'
#' \strong{The plot.} One panel per pair, in the style of [RMitemICCPlot()].
#' Diamonds show the observed partial gamma in each rest-score group, pooled
#' from the single rest-score levels in the group with the same weights as
#' the slope. A coefficient recomputed on the grouped data would pick up the
#' association that conditioning on the rest score removes. The black line is
#' the median of the same simulated datasets used for the expected slope, and
#' the grey band is a simultaneous band: in `conf_level` of the simulated
#' datasets the whole profile lies inside it. The line is not flat at the
#' pooled gamma, for the reasons given above. In a sparse group at either end,
#' most simulated datasets can give a gamma of exactly 1 or -1, so the line
#' bends toward that value and the band spans nearly the whole range. An
#' observed value of 1 in such a group is then typical under constant
#' dependence, which the `pairs` and `percentile` columns of the `profile`
#' output show. Groups without any comparable response pair are omitted. The plot shows where along the score
#' range a difference arises; the slope and its interval are the result.
#'
#' @return With `output = "kable"`, a `knitr_kable` table with one row per
#'   pair. With `output = "ggplot"`, a ggplot. With `output = "list"`, a list
#'   with `table` (the `"dataframe"` output), `profile` (one row per pair and
#'   rest-score group: `item1`, `item2`, `group`, `rest_mean`, `n`,
#'   `pairs` (comparable response pairs, the weight behind `gamma`), `gamma`,
#'   `expected`, `band_low`, `band_high`, and `percentile`, the percentage of
#'   simulated datasets with a lower gamma in that group, counting ties as
#'   half; pointwise, so with several groups an extreme value in one group is
#'   expected now and then, which the simultaneous band allows for),
#'   `ggplot` and `kable`.
#'   With `output = "dataframe"`, a data.frame with columns `item1`,
#'   `item2`, `rest_excludes` (the item left out of the rest score), `gamma`
#'   (pooled partial gamma), `slope` (observed slope per SD of rest score),
#'   `slope_expected` (median slope under constant dependence), `difference`,
#'   `ci_low`, `ci_high`, `n_strata` (strata contributing to the slope),
#'   `strength` (calibrated dependence strength in the simulation),
#'   `strength_clamped` (`TRUE` when the observed partial gamma lay beyond the
#'   calibration grid) and `iterations` (simulated datasets with an estimable
#'   slope).
#'
#' @seealso [RMlocdepGamma()], [RMlocdepQ3()]
#' @examples
#' \donttest{
#' items <- phq9[, paste0("q", 1:9)]
#' RMlocdepGammaSlope(items, pairs = list(c("q1", "q2"), c("q3", "q4")),
#'                    iterations = 100, seed = 1)
#'
#' # Table and plot together
#' res <- RMlocdepGammaSlope(items, pairs = c("q3", "q4"), iterations = 100,
#'                           seed = 1, output = "list")
#' res$ggplot
#' }
#' @export
RMlocdepGammaSlope <- function(
  data,
  pairs,
  direction = c("auto", "1", "2"),
  iterations = 500,
  cal_iterations = 50,
  conf_level = 0.95,
  class_intervals = 4,
  error_band = TRUE,
  seed = NULL,
  output = c("kable", "dataframe", "ggplot", "list")
) {
  direction <- match.arg(direction)
  output <- match.arg(output)
  .check_iterations(iterations, min = 20L)
  .check_iterations(cal_iterations, min = 5L)
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
        conf_level <= 0 || conf_level >= 1) {
    stop("`conf_level` must be a single number in (0, 1).", call. = FALSE)
  }
  if (!is.numeric(class_intervals) || length(class_intervals) != 1L ||
        class_intervals < 2 || class_intervals != round(class_intervals)) {
    stop("`class_intervals` must be a single integer >= 2.", call. = FALSE)
  }
  if (!is.logical(error_band) || length(error_band) != 1L ||
        is.na(error_band)) {
    stop("`error_band` must be TRUE or FALSE.", call. = FALSE)
  }

  validate_response_data(data)
  n_total <- nrow(data)
  has_na <- anyNA(data)
  data <- data[stats::complete.cases(data), , drop = FALSE]
  if (nrow(data) == 0L) {
    stop("No complete cases in data after removing rows with NA.",
         call. = FALSE)
  }

  X <- as.matrix(data)
  storage.mode(X) <- "integer"
  if (is.null(colnames(X))) colnames(X) <- paste0("V", seq_len(ncol(X)))
  item_names <- colnames(X)
  n <- nrow(X)
  pair_list <- .lgs_pairs(pairs, item_names)

  # `m` is held at the observed number of categories for every dataset, so
  # observed and simulated coefficients come from one code path.
  m <- max(X) + 1L
  G <- outer(seq_len(m), seq_len(m), function(a, b) as.numeric(b > a))
  tG <- t(G)

  if (!is.null(seed)) set.seed(seed)
  pool <- .wle_theta_pool(X)

  per_pair <- lapply(pair_list, function(pr) {
    a <- pr[1L]
    b <- pr[2L]
    # Direction 1: rest score excludes the second item (b).
    s1 <- .lgs_slope(X, a, b, m, G, tG)
    s2 <- .lgs_slope(X, b, a, m, G, tG)
    use_1 <- switch(direction,
      auto = isTRUE(abs(s1$gamma) >= abs(s2$gamma)) || !is.finite(s2$gamma),
      `1` = TRUE,
      `2` = FALSE
    )
    obs <- if (use_1) s1 else s2
    i <- if (use_1) a else b
    j <- if (use_1) b else a
    sd_z <- obs$sd_z

    # Rest-score groups for the plot, formed once on the observed rest score
    # and reused for every simulated dataset. Open outer breaks keep simulated
    # rest scores beyond the observed range.
    z <- rowSums(X) - X[, j]
    qs <- unique(stats::quantile(
      z, probs = seq(0, 1, length.out = class_intervals + 1L),
      type = 1L, names = FALSE
    ))
    brk <- if (length(qs) >= 3L) {
      c(-Inf, qs[-c(1L, length(qs))], Inf)
    } else {
      c(-Inf, Inf)
    }
    grp <- cut(z, breaks = brk, include.lowest = TRUE)
    labs <- levels(grp)
    prof <- data.frame(
      item1 = item_names[a], item2 = item_names[b],
      group = seq_along(labs),
      rest_mean = as.numeric(tapply(z, grp, mean)[labs]),
      n = as.integer(table(grp)[labs]),
      pairs = .lgs_bin(obs$strata, brk, labs, what = "pairs"),
      gamma = .lgs_bin(obs$strata, brk, labs),
      expected = NA_real_, band_low = NA_real_, band_high = NA_real_,
      percentile = NA_real_,
      stringsAsFactors = FALSE, row.names = NULL
    )

    res <- data.frame(
      item1 = item_names[a], item2 = item_names[b],
      rest_excludes = item_names[j],
      gamma = obs$gamma, slope = obs$slope,
      slope_expected = NA_real_, difference = NA_real_,
      ci_low = NA_real_, ci_high = NA_real_,
      n_strata = obs$n_strata, strength = NA_real_,
      strength_clamped = NA, iterations = 0L,
      stringsAsFactors = FALSE, row.names = NULL
    )
    if (!is.finite(obs$gamma) || !is.finite(obs$slope)) {
      warning("Pair ", item_names[a], " - ", item_names[b],
              ": too few strata with comparable response pairs to estimate ",
              "a slope.", call. = FALSE)
      return(list(res = res, prof = prof))
    }

    cal <- .lgs_calibrate(pool, n, i, j, m, G, tG,
                          target = obs$gamma, R = cal_iterations)
    if (cal$clamped) {
      warning("Pair ", item_names[a], " - ", item_names[b],
              ": the observed partial gamma (", round(obs$gamma, 3),
              ") lies beyond the strengths the simulation reached; the ",
              "nearest attainable strength is used.", call. = FALSE)
    }
    sims <- lapply(seq_len(iterations), function(r) {
      Xs <- .lgs_sim(pool, n, i, j, cal$d)
      ss <- .lgs_slope(Xs, i, j, m, G, tG, sd_z = sd_z)
      c(ss$slope, .lgs_bin(ss$strata, brk, labs))
    })
    sims <- do.call(rbind, sims)
    slopes <- sims[is.finite(sims[, 1L]), 1L]

    alpha <- 1 - conf_level
    q <- stats::quantile(slopes, c(alpha / 2, 0.5, 1 - alpha / 2),
                         names = FALSE)
    res$slope_expected <- q[2L]
    res$difference <- obs$slope - q[2L]
    res$ci_low <- obs$slope - q[3L]
    res$ci_high <- obs$slope - q[1L]
    res$strength <- cal$d
    res$strength_clamped <- cal$clamped
    res$iterations <- length(slopes)

    env <- .lgs_envelope(sims[, -1L, drop = FALSE], conf_level)
    prof$expected <- env$med
    prof$band_low <- env$lo
    prof$band_high <- env$hi
    # Mid-rank percentile, so a tie at exactly 1 or -1 (common in sparse
    # groups) counts as half below rather than all below or all above.
    prof$percentile <- vapply(seq_along(labs), function(k) {
      v <- sims[, k + 1L]
      v <- v[is.finite(v)]
      o <- prof$gamma[k]
      if (!is.finite(o) || !length(v)) return(NA_real_)
      100 * (sum(v < o) + 0.5 * sum(v == o)) / length(v)
    }, numeric(1L))
    list(res = res, prof = prof)
  })
  out <- do.call(rbind, lapply(per_pair, `[[`, "res"))
  rownames(out) <- NULL
  if (output == "dataframe") return(out)

  sample_clause <- .n_caption(n, n_total,
                              if (has_na) "complete cases" else character())

  make_kable <- function() {
    tab <- out[, c("item1", "item2", "rest_excludes", "gamma", "slope",
                   "slope_expected", "difference", "ci_low", "ci_high")]
    num <- vapply(tab, is.numeric, logical(1L))
    tab[num] <- lapply(tab[num], round, 3)
    knitr::kable(
      tab,
      format = "pipe",
      col.names = c("Item 1", "Item 2", "Rest score excludes",
                    "Partial gamma", "Slope", "Expected slope", "Difference",
                    "CI low", "CI high"),
      caption = paste0(
        "Experimental. Slope of stratum partial gamma per SD of rest score. ",
        "Expected slope: median of ", iterations, " datasets simulated with ",
        "constant local dependence at the pair's observed partial gamma. ",
        "Difference = slope - expected slope, ",
        round(100 * conf_level), "% interval. Positive: dependence stronger ",
        "among high scorers. An interval including zero does not show that ",
        "the dependence is constant. ", sample_clause, "."
      )
    )
  }
  if (output == "kable") return(make_kable())

  prof <- do.call(rbind, lapply(per_pair, `[[`, "prof"))
  rownames(prof) <- NULL
  p <- .lgs_plot(out, prof, error_band, conf_level, iterations,
                 sample_clause)
  if (output == "ggplot") return(p)
  list(table = out, profile = prof, ggplot = p, kable = make_kable())
}

# ---------------------------------------------------------------------------
# Internals
# ---------------------------------------------------------------------------

#' Normalise `pairs` to a list of column-index pairs
#' @noRd
.lgs_pairs <- function(pairs, item_names) {
  if (!is.list(pairs)) pairs <- list(pairs)
  lapply(pairs, function(p) {
    if (length(p) != 2L) {
      stop("Each pair must name exactly two items.", call. = FALSE)
    }
    idx <- if (is.character(p)) match(p, item_names) else as.integer(p)
    if (anyNA(idx) || any(idx < 1L) || any(idx > length(item_names))) {
      stop("Unknown item in pair: ", paste(p, collapse = ", "), call. = FALSE)
    }
    if (idx[1L] == idx[2L]) {
      stop("A pair must name two different items.", call. = FALSE)
    }
    idx
  })
}

#' Pooled partial gamma and weighted stratum slope for one direction
#'
#' The rest score excludes item `j` and includes item `i`. Strata are single
#' rest-score levels; nothing is binned. `sd_z` defaults to the SD of this
#' dataset's rest score; simulated datasets pass the observed one so that all
#' slopes share one scale.
#' @noRd
.lgs_slope <- function(X, i, j, m, G, tG, sd_z = NULL) {
  z <- rowSums(X) - X[, j]
  if (is.null(sd_z)) sd_z <- stats::sd(z)
  st <- .partgam_one(X[, i], X[, j], z, m, G, tG, strata = TRUE)
  rest <- seq.int(min(z), max(z))
  ok <- is.finite(st$gamma_k) & st$weight_k > 0
  slope <- NA_real_
  if (sum(ok) >= 3L) {
    w <- st$weight_k[ok]
    x <- rest[ok]
    y <- st$gamma_k[ok]
    xm <- sum(w * x) / sum(w)
    sxx <- sum(w * (x - xm)^2)
    if (sxx > 0) {
      slope <- sum(w * (x - xm) * (y - sum(w * y) / sum(w))) / sxx * sd_z
    }
  }
  list(gamma = st$gamma, slope = slope, n_strata = sum(ok), sd_z = sd_z,
       strata = data.frame(rest = rest, gamma_k = st$gamma_k,
                           weight_k = st$weight_k))
}

#' Pool stratum coefficients into rest-score groups
#'
#' The weighted form, never a coefficient recomputed on grouped data. A group
#' without any comparable response pair is `NA`. `what = "pairs"` returns the
#' number of comparable response pairs per group instead (0 when none).
#' @noRd
.lgs_bin <- function(strata, brk, labs, what = c("gamma", "pairs")) {
  what <- match.arg(what)
  ok <- is.finite(strata$gamma_k) & strata$weight_k > 0
  bin <- cut(strata$rest[ok], breaks = brk, include.lowest = TRUE)
  w <- strata$weight_k[ok]
  num <- tapply(strata$gamma_k[ok] * w, bin, sum)
  den <- tapply(w, bin, sum)
  if (what == "pairs") {
    den <- as.numeric(den[labs])
    den[is.na(den)] <- 0
    return(den)
  }
  g <- as.numeric(num[labs]) / as.numeric(den[labs])
  g[!is.finite(g)] <- NA_real_
  g
}

#' Simultaneous envelope over simulated profiles
#'
#' Pointwise quantiles are widened to a common level until `conf_level` of the
#' simulated profiles lie entirely inside, on the empirical CDF scale so the
#' band stays between -1 and 1 and can be asymmetric in sparse end groups.
#' @noRd
.lgs_envelope <- function(M, conf_level) {
  med <- apply(M, 2L, stats::median, na.rm = TRUE)
  U <- apply(M, 2L, function(v) {
    ok <- is.finite(v)
    u <- rep(NA_real_, length(v))
    if (any(ok)) u[ok] <- (rank(v[ok]) - 0.5) / sum(ok)
    u
  })
  U <- matrix(U, nrow = nrow(M))
  dev <- suppressWarnings(apply(abs(U - 0.5), 1L, max, na.rm = TRUE))
  dev <- dev[is.finite(dev)]
  q <- if (length(dev)) stats::quantile(dev, conf_level, names = FALSE) else 0.5
  qlo <- function(v, p) {
    if (any(is.finite(v))) {
      stats::quantile(v, p, na.rm = TRUE, names = FALSE)
    } else NA_real_
  }
  lo <- apply(M, 2L, qlo, p = max(0, 0.5 - q))
  hi <- apply(M, 2L, qlo, p = min(1, 0.5 + q))
  med[!is.finite(med)] <- NA_real_
  list(med = med, lo = lo, hi = hi)
}

#' Profile plot in the style of RMitemICCPlot()
#' @noRd
.lgs_plot <- function(out, prof, error_band, conf_level, iterations,
                      sample_clause) {
  key <- paste(out$item1, out$item2, sep = " - ")
  strip <- paste0(key, " (rest score excludes ", out$rest_excludes, ")")
  names(strip) <- key
  prof$panel <- factor(strip[paste(prof$item1, prof$item2, sep = " - ")],
                       levels = strip)
  obs <- prof[is.finite(prof$gamma), , drop = FALSE]
  ref <- prof[is.finite(prof$expected), , drop = FALSE]
  n_drop <- sum(!is.finite(prof$gamma))

  ann <- data.frame(
    panel = factor(strip, levels = strip),
    label = ifelse(
      is.finite(out$difference),
      sprintf("difference = %.2f [%.2f, %.2f]", out$difference, out$ci_low,
              out$ci_high),
      "difference not estimable"
    )
  )
  pct <- round(100 * conf_level)

  p <- ggplot2::ggplot()
  if (error_band && nrow(ref)) {
    p <- p + ggplot2::geom_ribbon(
      data = ref,
      ggplot2::aes(x = .data$rest_mean, ymin = .data$band_low,
                   ymax = .data$band_high),
      fill = "grey85", alpha = 0.6
    )
  }
  p <- p +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                        colour = "grey50", linewidth = 0.4) +
    ggplot2::geom_line(
      data = ref, ggplot2::aes(x = .data$rest_mean, y = .data$expected),
      colour = "black", linewidth = 0.8
    ) +
    ggplot2::geom_point(
      data = obs, ggplot2::aes(x = .data$rest_mean, y = .data$gamma),
      shape = 18, size = 2.9, colour = "sienna2"
    ) +
    ggplot2::geom_text(
      data = ann, ggplot2::aes(label = .data$label),
      x = -Inf, y = Inf, hjust = -0.05, vjust = 1.5, size = 3,
      colour = "grey20"
    ) +
    ggplot2::facet_wrap(~ panel) +
    ggplot2::coord_cartesian(ylim = c(-1, 1)) +
    ggplot2::labs(
      x = "Rest score", y = "Partial gamma",
      caption = er2_caption(paste0(
        "Experimental. Diamonds: observed partial gamma per rest-score ",
        "group, pooled from single rest-score levels. Black line: median of ",
        iterations, " datasets simulated with constant local dependence at ",
        "the pair's observed partial gamma",
        if (error_band) {
          paste0("; grey band: ", pct, "% simultaneous band")
        } else "",
        ". Difference: observed minus expected slope per SD of rest score, ",
        "with ", pct, "% interval. ",
        if (n_drop > 0L) {
          paste0(n_drop, " of ", nrow(prof), " groups omitted, holding no ",
                 "comparable response pair. ")
        } else "",
        sample_clause, "."
      ))
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      strip.background = ggplot2::element_rect(fill = "grey95",
                                               colour = "grey70"),
      strip.text = ggplot2::element_text(face = "bold")
    ) +
    er2_axis_margins() +
    er2_plot_caption()
  p
}

#' PCM draw by inverse transform with person-specific locations
#' @noRd
.lgs_pcm_draw <- function(theta, deltas) {
  k <- length(deltas)
  cd <- cumsum(deltas)
  num <- matrix(0, length(theta), k + 1L)
  for (x in seq_len(k)) num[, x + 1L] <- x * theta - cd[x]
  num <- exp(num - apply(num, 1L, max))
  cum <- num / rowSums(num)
  for (x in 2L:(k + 1L)) cum[, x] <- cum[, x - 1L] + cum[, x]
  as.integer(pmin(rowSums(cum < stats::runif(length(theta))), k))
}

#' One dataset with constant response dependence in the pair (i, j)
#'
#' Item j is answered at a location shifted by `d * z`, where `z` maps the
#' response to item i onto the range -1 to 1. The shift does not depend on theta, so the
#' dependence is constant across the score range. `d = 0` is the PCM itself.
#' @noRd
.lgs_sim <- function(pool, n, i, j, d) {
  thr <- pool$thr_list
  th <- sample(pool$thetas, n, replace = TRUE)
  X <- matrix(0L, n, length(thr))
  for (a in setdiff(seq_along(thr), j)) {
    X[, a] <- .lgs_pcm_draw(th, thr[[a]])
  }
  mi <- length(thr[[i]])
  X[, j] <- .lgs_pcm_draw(th + d * (2 * X[, i] - mi) / mi, thr[[j]])
  X
}

#' Dependence strength reproducing the observed partial gamma
#'
#' Mean partial gamma on a grid of strengths, made monotone with `isoreg()`
#' so Monte Carlo noise cannot break the inversion, then interpolated.
#' @noRd
.lgs_calibrate <- function(pool, n, i, j, m, G, tG, target, R,
                           max_d = 2.5, n_grid = 9L) {
  grid <- seq(-max_d, max_d, length.out = n_grid)
  means <- vapply(grid, function(d) {
    g <- vapply(seq_len(R), function(r) {
      Xs <- .lgs_sim(pool, n, i, j, d)
      .partgam_one(Xs[, i], Xs[, j], rowSums(Xs) - Xs[, j], m, G, tG)
    }, numeric(1L))
    mean(g, na.rm = TRUE)
  }, numeric(1L))
  yf <- stats::isoreg(grid, means)$yf
  if (target <= min(yf)) return(list(d = grid[1L], clamped = TRUE))
  if (target >= max(yf)) return(list(d = grid[n_grid], clamped = TRUE))
  keep <- !duplicated(yf)
  list(d = stats::approx(yf[keep], grid[keep], xout = target)$y,
       clamped = FALSE)
}
