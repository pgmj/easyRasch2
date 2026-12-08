#' S-X2 item fit given the total score
#'
#' Tests, for each item, whether its responses in each total-score group
#' follow the Rasch or partial credit model. The observed number of
#' respondents in each category at each total score is compared with the
#' number the model expects, by Pearson's S-X2 statistic (Orlando and
#' Thissen, 2000; Kang and Chen, 2008). The expected counts depend on the
#' item parameters alone, estimated by conditional maximum likelihood (CML),
#' so no person locations or latent distribution are estimated. The
#' p-values come from datasets simulated given each respondent's total
#' score, with the model refitted in each, and are corrected across items.
#'
#' @param data A data.frame or matrix of item responses, items scored from
#'   0. Respondents with missing responses are left out (complete cases),
#'   since the total score must cover the same items for everyone.
#' @param iterations Integer, at least 20. Number of datasets simulated
#'   from the model. Default `1000L`. Below 400 a notice is given. The
#'   smallest possible p is 1 / (`iterations_used` + 1).
#' @param correction Character. Correction of the item p-values across
#'   items: `"fwer"` (default, Westfall-Young step-down, controls the
#'   family-wise error rate), `"fdr_bh"` or `"fdr_by"` (Benjamini-Hochberg
#'   or Benjamini-Yekutieli, control the false discovery rate), or `"none"`.
#'   The FDR corrections need more iterations than `"fwer"`. A warning says
#'   when there are too few for a single item to reach .05 after
#'   correction.
#' @param item_labels Optional character vector of unique item labels, one
#'   per column of `data`. Default: column names.
#' @param parallel,n_cores Logical / integer. Run the simulations in
#'   parallel via \pkg{mirai} when available. Default `TRUE`. When
#'   `n_cores` is `NULL`, `getOption("mc.cores")` is used. If that is unset
#'   too, a warning is given and the simulations run sequentially.
#' @param seed Optional integer for reproducible simulations. See
#'   [easyRasch2-reproducibility].
#' @param output Character. `"kable"` (default), `"dataframe"`, or
#'   `"list"`.
#'
#' @details
#' **Data.** Respondents with the lowest or highest possible total score
#' are left out, since their responses are fixed by the score. Every
#' category of every item must be used by the remaining respondents. A
#' category that is empty, or used only by respondents with an extreme
#' total score, stops the function with an error that names the item,
#' since its threshold cannot be estimated.
#'
#' **Statistic.** For item i, let \eqn{O_{rx}} be the number of
#' respondents with total score r who answered in category x, and
#' \eqn{E_{rx} = N_r P(X_i = x \mid r)} the number the model expects, where
#' \eqn{N_r} is the number of respondents with score r. The conditional
#' probability is the item's category weight times the elementary symmetric
#' function of the other items at score \eqn{r - x}, divided by the
#' elementary symmetric function of all items at r, evaluated at the CML
#' threshold estimates (van den Wollenberg, 1982; Glas, 1988). After sparse
#' cells are merged (below), S-X2 is
#' \deqn{\sum_{c} \frac{(O_c - E_c)^2}{E_c}}{sum over c of (O_c - E_c)^2 / E_c}
#' over the merged cells c. For dichotomous items this is van den
#' Wollenberg's (1982) \eqn{q_i}. Because CML makes the
#' expected total of each category equal its observed total, an item fits
#' when its responses are spread over the score groups as the model
#' predicts: an item that discriminates more or less than the others, or
#' that also depends on another trait, gives too many or too few responses
#' in its higher categories at low and high scores.
#'
#' **Merging sparse cells.** Cells are merged until every merged cell has
#' an expected count of at least 1. Within a group of score groups,
#' adjacent categories are merged first, the smallest cell into its smaller
#' neighbour (Kang and Chen, 2008). A group of score groups in which this
#' leaves fewer than two cells, or a cell below 1, is merged with its
#' neighbour, from both ends of the score range toward the middle (Orlando
#' and Thissen, 2000). The merges are decided once from the observed data's
#' expected counts and kept in every simulated dataset, which has the same
#' score groups. An item whose score groups all end up merged into one
#' cannot be tested: CML then makes the observed and expected counts equal,
#' and S-X2 is 0. Its statistic and p-values are `NA`, it is left out of
#' the correction, and a message names it. In the simulations below this
#' happened only for very easy or very hard items at n = 150 (0.5% of items
#' spread over -4 to 4 logits).
#'
#' **Reference distribution.** Response patterns are simulated from the
#' model given each respondent's total score, at the CML threshold
#' estimates, and the thresholds are re-estimated in every simulated
#' dataset. The estimation of the item parameters and the dependence among
#' the items' tables are therefore part of the reference distribution, so
#' no degrees of freedom are needed. A simulated dataset in which some
#' category of some item is empty cannot be refitted. It is left out, and
#' `iterations_used` gives the number of simulated datasets that remain.
#'
#' **p-values.** For each item, p is the share of the observed S-X2 and the
#' simulated ones that lie at or above the observed value, that is
#' (1 + the number of simulated values at or above it) divided by
#' (`iterations_used` + 1). The corrected p (`padj`) adjusts it across
#' items. With `"fwer"` this is the Westfall-Young step-down on the
#' statistics studentised by their mean and SD (Ge et al., 2003; Ferreira,
#' 2024). With `"none"`, `padj` equals `p`. Westfall-Young flagged more
#' misfitting items than Holm's correction of the same p in the simulations,
#' since Holm's first step needs p below .05 divided by the number of items,
#' which the bootstrap p reaches only at its floor.
#'
#' **No RMSEA.** An RMSEA computed from S-X2 and its degrees of freedom is
#' not given. With a simulated reference it behaves like S-X2 itself, and a
#' fixed cutoff such as .05 fails in both directions, as the book chapter
#' linked below shows.
#'
#' **Calibration and power.** In a simulation study with 400 simulated
#' datasets per analysis, n = 150 to 2000, 20 dichotomous items (on -2 to 2
#' or -4 to 4 logits) or 5, 9 or 10 polytomous items with four or five
#' categories, and a normal or skewed latent distribution, the item p was
#' below .05 in .042 to .055 of items when the model held, and the
#' family-wise rate with Westfall-Young was .032 to .070 per condition
#' (Monte Carlo SE about .01). One misfitting item among 20 dichotomous
#' ones, which also depended on a second trait correlated .50 with the
#' first, was flagged in .60 of datasets at n = 150 and in .99 or more
#' from n = 500. At a correlation of .75 the rates were .48 at n = 500 and
#' .845 at n = 1000. Among 9 polytomous items with four categories, one item
#' with a slope of 0.55 was flagged in .685 of datasets at n = 500 and in
#' all from n = 1000, but one with a slope of 1.6 in .185 at n = 1000 and
#' .87 at n = 2000. The study is described at
#' \url{https://pgmj.github.io/rasch_book/chapters/sx2-infit.html#sec-sx2-cml}.
#'
#' **What a flag means.** Conditional infit with Westfall-Young, from
#' [RMitemInfit()], detected misfitting items at least as often in every
#' condition. When several items misfit, however, infit also flags items
#' that fit, since the misfitting items shift the estimates the others are
#' judged by. With 3 of 20 items on a second trait correlated .15 with the
#' first, a fitting item was flagged in .51 of datasets at n = 500 and .97
#' at n = 1000 by infit, and in .01 and .07 by S-X2, which found the
#' misfitting items in .99 and 1 of datasets. S-X2 is not immune (.48 at
#' n = 2000), but it is a useful second opinion at larger n. Read the two
#' together, and with local dependence, since an item's fit is judged
#' relative to the others.
#'
#' **What no flag does not rule out.** When the items fall into two halves
#' with the same item parameters, each measuring its own trait with the
#' same distribution, the total score distribution and every item's
#' expected counts are those of a unidimensional scale, so S-X2 cannot see
#' the second trait (van den Wollenberg, 1982). In the simulations (two
#' halves on traits correlated .50), S-X2 flagged any of 20 dichotomous
#' items in .075 and .03 of datasets at n = 500 and 2000, and any of 10
#' polytomous items with four categories in .075 and .13. Infit flagged
#' any item in .025 to .07. Residual correlations, from [RMlocdepQ3()], flagged a pair within
#' a half in .955 to 1 of the same datasets.
#'
#' @return
#' * `output = "kable"`: a `knitr::kable()` table, one row per item, with
#'   S-X2, its mean over the simulated datasets, the number of cells, the
#'   item p and the corrected item p.
#' * `output = "dataframe"`: a data.frame with columns `item`, `sx2`
#'   (observed S-X2), `sx2_sim` (mean of the simulated S-X2, about what the
#'   item would show if it fit), `groups` (groups of score groups after
#'   merging), `cells` (merged cells), `p` and `padj`. `sx2`, `sx2_sim`,
#'   `p` and `padj` are `NA` for an item that cannot be tested.
#' * `output = "list"`: a list of class `RMitemSX2` with `table` (the
#'   data.frame above), `correction`, `iterations` (requested),
#'   `iterations_used` (refitted), `n_used`, `n_total`, `qualifiers`,
#'   `item_labels`, `cells` (a list with one data.frame per item: the score
#'   range and categories of each merged cell with its observed and expected
#'   count), `sim` (the simulated S-X2, one row per refitted dataset, one
#'   column per item), and `kable` (the table from `output = "kable"`).
#'
#' @references
#' Ferreira, J. A. (2024). Methods of testing a 'small' or 'moderate' number
#' of hypotheses simultaneously. *Journal of Statistical Theory and Practice,
#' 19*(1), 6. \doi{10.1007/s42519-024-00412-4}
#'
#' Ge, Y., Dudoit, S., & Speed, T. P. (2003). Resampling-based multiple
#' testing for microarray data analysis. *Test, 12*(1), 1--77.
#' \doi{10.1007/BF02595811}
#'
#' Glas, C. A. W. (1988). The derivation of some tests for the Rasch model
#' from the multinomial distribution. *Psychometrika, 53*(4), 525--546.
#' \doi{10.1007/BF02294405}
#'
#' Kang, T., & Chen, T. T. (2008). Performance of the generalized S-X2 item
#' fit index for polytomous IRT models. *Journal of Educational Measurement,
#' 45*(4), 391--406. \doi{10.1111/j.1745-3984.2008.00071.x}
#'
#' Orlando, M., & Thissen, D. (2000). Likelihood-based item-fit indices for
#' dichotomous item response theory models. *Applied Psychological
#' Measurement, 24*(1), 50--64. \doi{10.1177/01466216000241003}
#'
#' van den Wollenberg, A. L. (1982). Two new test statistics for the Rasch
#' model. *Psychometrika, 47*(2), 123--140. \doi{10.1007/BF02296270}
#'
#' @seealso [RMitemInfit()] for conditional infit, [RMlocdepQ3()] for local
#'   dependence, [RMitemCatFit()] for category functioning.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("eRm", quietly = TRUE)) {
#'   data(pcmdat2, package = "eRm")
#'   RMitemSX2(pcmdat2, iterations = 200, parallel = FALSE, seed = 1)
#' }
#' }
#'
#' @export
RMitemSX2 <- function(
  data,
  iterations = 1000L,
  correction = c("fwer", "fdr_bh", "fdr_by", "none"),
  item_labels = NULL,
  parallel = TRUE,
  n_cores = NULL,
  seed = NULL,
  output = c("kable", "dataframe", "list")
) {
  correction <- match.arg(correction)
  output <- match.arg(output)
  .check_iterations(iterations, min = 20L)
  iterations <- as.integer(iterations)
  prep <- .catfit_prepare(data, who = "RMitemSX2()")
  item_labels <- .catfit_item_labels(item_labels, prep$item_names)
  if (!is.null(seed)) set.seed(seed)

  K <- sum(lengths(prep$thr))
  m <- lengths(prep$thr)
  Nr <- tabulate(prep$r, nbins = K - 1L)
  O <- .sx2_obs_tables(prep$X, prep$r, K, m)
  E <- .sx2_exp_tables(prep$P, Nr)
  maps <- lapply(E, .sx2_collapse_map, cmin = 1, Nr = Nr)
  obs <- .sx2_stat(O, E, maps)
  testable <- !is.na(obs)
  if (!any(testable)) {
    stop("No item can be tested: after merging sparse cells every item has ",
         "a single group of score groups. This happens with very few ",
         "respondents or score groups.", call. = FALSE)
  }
  if (any(!testable)) {
    message("Not tested (every score group merged into one, so S-X2 is 0 ",
            "by construction): ",
            paste(item_labels[!testable], collapse = ", "), ".")
  }

  sim <- .sx2_simulate(prep, maps, iterations, parallel, n_cores)
  b_used <- nrow(sim)
  if (b_used == 0L) {
    stop("None of the simulated datasets could be refitted, usually because ",
         "an item ended up with an empty category. Check for rarely used ",
         "categories.", call. = FALSE)
  }
  ids <- paste0("i", seq_along(obs))
  colnames(sim) <- ids
  pv <- .bootstrap_pvalues(stats::setNames(obs, ids), sim,
                           correction = correction, tail = "upper")

  tab <- data.frame(
    item = item_labels,
    sx2 = obs,
    sx2_sim = ifelse(testable, colMeans(sim), NA_real_),
    groups = vapply(maps, attr, integer(1L), "groups"),
    cells = vapply(maps, function(v) length(unique(v[!is.na(v)])),
                   integer(1L)),
    p = pv$p,
    padj = pv$padj,
    stringsAsFactors = FALSE, row.names = NULL
  )

  if (b_used < 400L) {
    .notify_low_iterations(b_used, iterations, fn = "RMitemSX2()",
                           id = "easyRasch2_sx2_low_iterations",
                           correction = correction)
  }
  .warn_fdr_floor(b_used, sum(testable), correction,
                  unit = "items", fn = "RMitemSX2()")

  if (output == "dataframe") return(tab)

  disp <- data.frame(
    Item = tab$item,
    `S-X2` = formatC(tab$sx2, format = "f", digits = 2),
    Expected = formatC(tab$sx2_sim, format = "f", digits = 2),
    Cells = tab$cells,
    p = .format_p_table(tab$p),
    `Adjusted p` = .format_p_table(tab$padj),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  disp$`S-X2`[is.na(tab$sx2)] <- ""
  disp$Expected[is.na(tab$sx2_sim)] <- ""
  caption <- paste0(
    "S-X2: observed against expected counts by total score and category, ",
    "with sparse cells merged. Expected: mean S-X2 in the simulated ",
    "datasets. p: share of simulated S-X2 at or above the observed. ",
    "Adjusted p: corrected across items with the ",
    .correction_label(correction), ". Reference: ", b_used,
    " datasets simulated given each respondent's total score, with item ",
    "parameters re-estimated in each. ",
    .n_caption(prep$n_used, prep$n_total, prep$quals), ".",
    if (any(!testable)) {
      paste0(" Not tested (one score group left after merging): ",
             paste(item_labels[!testable], collapse = ", "), ".")
    },
    .attrition_clause(b_used, iterations),
    .iteration_note(b_used, correction)
  )
  kbl <- knitr::kable(disp, format = "pipe", caption = caption)
  if (output == "kable") return(kbl)

  colnames(sim) <- item_labels
  structure(list(
    table = tab, correction = correction, iterations = iterations,
    iterations_used = b_used, n_used = prep$n_used,
    n_total = prep$n_total, qualifiers = prep$quals,
    item_labels = item_labels,
    cells = stats::setNames(
      lapply(seq_along(O), function(i) .sx2_cell_table(O[[i]], E[[i]],
                                                       maps[[i]])),
      item_labels),
    sim = sim, kable = kbl
  ), class = c("RMitemSX2", "list"))
}

# ---------------------------------------------------------------------
# Internal: tables, merging and the statistic
# ---------------------------------------------------------------------

#' Observed counts per item by score group and category
#' @param X Responses of respondents with a non-extreme total score.
#' @param r Their total scores (1 to K - 1).
#' @param K Maximum total score.
#' @param m Highest category of each item.
#' @return List of (K - 1) x (m_i + 1) count matrices, rows r = 1..K-1.
#' @keywords internal
#' @noRd
.sx2_obs_tables <- function(X, r, K, m) {
  lapply(seq_len(ncol(X)), function(i) {
    idx <- r + (K - 1L) * X[, i]          # column-major (r, x)
    matrix(tabulate(idx, nbins = (K - 1L) * (m[i] + 1L)), K - 1L, m[i] + 1L)
  })
}

#' Expected counts N_r P(X_i = x | r) in the layout of .sx2_obs_tables()
#' @param P `.cond_cat_probs()` output, rows r = 0..K.
#' @param Nr Respondents per score group 1..K-1.
#' @keywords internal
#' @noRd
.sx2_exp_tables <- function(P, Nr) {
  K <- length(Nr) + 1L
  lapply(P, function(Pi) Pi[2:K, , drop = FALSE] * Nr)
}

#' Merge adjacent categories until every merged cell reaches cmin
#'
#' The smallest cell goes into its smaller neighbour (Kang and Chen, 2008).
#' Categories with expected count 0 in the group are empty by construction
#' and left out. Comparisons use a relative tolerance, so that counts equal
#' in theory (symmetric items) merge the same way on every machine.
#' @param e Expected counts per category, summed over a group of score
#'   groups.
#' @return List of integer vectors, the categories (columns) of each merged
#'   cell.
#' @keywords internal
#' @noRd
.sx2_merge_categories <- function(e, cmin) {
  live <- which(e > 0)
  if (length(live) == 0L) return(list())
  grp <- as.list(live)               # categories with P > 0 are contiguous
  tot <- e[live]
  tol <- 1e-9 * max(1, sum(tot))
  while (length(grp) > 1L && any(tot < cmin - tol)) {
    j <- max(which(tot <= min(tot) + tol))
    nb <- if (j == 1L) 2L else if (j == length(grp)) j - 1L else
      if (tot[j - 1L] <= tot[j + 1L] + tol) j - 1L else j + 1L
    lo <- min(j, nb)
    grp[[lo]] <- sort(c(grp[[j]], grp[[nb]]))
    tot[lo] <- tot[j] + tot[nb]
    grp <- grp[-max(j, nb)]
    tot <- tot[-max(j, nb)]
  }
  grp
}

#' Collapse map of one item
#'
#' Groups of score groups that do not give at least two merged cells, all at
#' least cmin, are merged with a neighbour from both ends toward the middle
#' (Orlando and Thissen, 2000): the lowest group upward, the highest
#' downward, and a middle group into the neighbour with fewer respondents
#' (integer `Nr`, so ties break the same way on every machine). Categories
#' are then merged within each group by `.sx2_merge_categories()`.
#' @param E Expected counts, (K - 1) x (m + 1).
#' @param cmin Smallest expected count of a merged cell.
#' @param Nr Respondents per score group.
#' @return Integer vector over the cells of `E` in column-major order: the
#'   merged cell of each, or `NA` for a cell empty by construction. All `NA`
#'   when one group is left (the item cannot be tested: CML makes each
#'   category's expected total equal its observed total, so S-X2 is 0).
#'   Attribute `groups`: the number of groups of score groups.
#' @keywords internal
#' @noRd
.sx2_collapse_map <- function(E, cmin, Nr) {
  R <- nrow(E)
  rows <- as.list(seq_len(R))
  ok_group <- function(rs) {
    e <- colSums(E[rs, , drop = FALSE])
    g <- .sx2_merge_categories(e, cmin)
    tol <- 1e-9 * max(1, sum(e))
    length(g) >= 2L &&
      all(vapply(g, function(k) sum(e[k]), numeric(1L)) >= cmin - tol)
  }
  repeat {
    if (length(rows) == 1L) break
    ok <- vapply(rows, ok_group, logical(1L))
    if (all(ok)) break
    G <- length(rows)
    if (!ok[1L]) {
      rows[[2L]] <- c(rows[[1L]], rows[[2L]]); rows <- rows[-1L]
    } else if (!ok[G]) {
      rows[[G - 1L]] <- c(rows[[G - 1L]], rows[[G]]); rows <- rows[-G]
    } else {
      j <- which(!ok)[1L]
      n_lo <- sum(Nr[rows[[j - 1L]]]); n_hi <- sum(Nr[rows[[j + 1L]]])
      nb <- if (n_lo <= n_hi) j - 1L else j + 1L
      lo <- min(j, nb)
      rows[[lo]] <- sort(c(rows[[j]], rows[[nb]])); rows <- rows[-max(j, nb)]
    }
  }
  map <- matrix(NA_integer_, R, ncol(E))
  id <- 0L
  for (rs in rows) {
    e <- colSums(E[rs, , drop = FALSE])
    for (k in .sx2_merge_categories(e, cmin)) {
      id <- id + 1L
      map[rs, k] <- id
    }
  }
  if (length(rows) < 2L) map[] <- NA_integer_
  out <- as.vector(map)
  attr(out, "groups") <- length(rows)
  out
}

#' S-X2 of every item for given collapse maps
#' @return Numeric vector, `NA` for an item with an all-`NA` map.
#' @keywords internal
#' @noRd
.sx2_stat <- function(O, E, maps) {
  vapply(seq_along(O), function(i) {
    keep <- !is.na(maps[[i]])
    if (!any(keep)) return(NA_real_)
    o <- rowsum(as.vector(O[[i]])[keep], maps[[i]][keep], reorder = FALSE)
    e <- rowsum(as.vector(E[[i]])[keep], maps[[i]][keep], reorder = FALSE)
    if (length(e) < 2L) return(NA_real_)
    sum((o - e)^2 / e)
  }, numeric(1L))
}

#' Merged cells of one item: score range, categories, observed, expected
#' @keywords internal
#' @noRd
.sx2_cell_table <- function(O, E, map) {
  keep <- !is.na(map)
  empty <- data.frame(scores = character(), categories = character(),
                      observed = numeric(), expected = numeric(),
                      stringsAsFactors = FALSE)
  if (!any(keep)) return(empty)
  r <- as.vector(row(O))[keep]          # row j is total score j
  x <- as.vector(col(O))[keep] - 1L     # column k is category k - 1
  cell <- map[keep]
  rng <- function(v) {
    if (min(v) == max(v)) as.character(min(v)) else
      paste0(min(v), "\u2013", max(v))
  }
  ids <- unique(cell)
  data.frame(
    scores = vapply(ids, function(c) rng(r[cell == c]), character(1L)),
    categories = vapply(ids, function(c) rng(x[cell == c]), character(1L)),
    observed = vapply(ids, function(c) sum(as.vector(O)[keep][cell == c]),
                      numeric(1L)),
    expected = vapply(ids, function(c) sum(as.vector(E)[keep][cell == c]),
                      numeric(1L)),
    stringsAsFactors = FALSE, row.names = NULL
  )
}

#' Simulated S-X2 given the total scores, thresholds refitted in each draw
#'
#' One seed per draw with the generator pinned, so parallel and sequential
#' runs agree (as `.catfit_simulate()`). A draw with an empty category
#' cannot be refitted and is dropped.
#' @return Matrix of simulated S-X2, one row per refitted draw.
#' @keywords internal
#' @noRd
.sx2_simulate <- function(prep, maps, iterations, parallel, n_cores) {
  it_seeds <- sample.int(.Machine$integer.max, iterations)
  thr <- prep$thr
  r <- prep$r
  m <- lengths(thr)
  K <- sum(m)
  Nr <- tabulate(r, nbins = K - 1L)
  item_names <- prep$item_names
  one <- function(s) {
    set.seed(s, kind = "Mersenne-Twister", normal.kind = "Inversion",
             sample.kind = "Rejection")
    Xb <- .sim_given_totals(thr, r)
    colnames(Xb) <- item_names
    full <- all(vapply(seq_along(thr), function(i) {
      all(tabulate(Xb[, i] + 1L, nbins = m[i] + 1L) > 0L)
    }, logical(1L)))
    if (!full) return(NULL)
    tb <- tryCatch(.fit_cml_thresholds(Xb), error = function(e) NULL)
    if (is.null(tb)) return(NULL)
    .sx2_stat(.sx2_obs_tables(Xb, r, K, m),
              .sx2_exp_tables(.cond_cat_probs(tb), Nr), maps)
  }
  res <- .maybe_parallel_lapply(it_seeds, one, parallel, n_cores)
  # NULL for a draw that could not be refitted. A failed parallel worker
  # stops in .maybe_parallel_lapply() and never reaches this filter.
  ok <- vapply(res, function(z) is.numeric(z) && length(z) == length(thr),
               logical(1L))
  res <- res[ok]
  if (length(res) == 0L) {
    return(matrix(NA_real_, 0L, length(thr)))
  }
  do.call(rbind, res)
}
