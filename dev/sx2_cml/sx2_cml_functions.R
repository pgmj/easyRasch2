## Prototype functions for RMitemSX2(), shared by the calibration steps in
## dev/sx2_cml/PLAN.md. Uses easyRasch2 internals (.fit_cml_thresholds,
## .cond_cat_probs, .sim_given_totals, .bootstrap_pvalues), so source this
## after pkgload::load_all() of the package.

## ---- data generation -----------------------------------------------------

# Person locations: normal, or skewed with the same mean 0 and SD
# (standardised chi-square on 4 df, skewness 1.41).
gen_theta <- function(n, sd = 1.5, dist = c("normal", "skewed")) {
  dist <- match.arg(dist)
  if (dist == "normal") return(stats::rnorm(n, 0, sd))
  (stats::rchisq(n, df = 4) - 4) / sqrt(8) * sd
}

# PCM responses for a list of threshold vectors (a dichotomous item has one).
gen_pcm_thr <- function(theta, thr_list) {
  n <- length(theta)
  X <- vapply(thr_list, function(t) {
    w <- exp(outer(theta, 0:length(t)) -
               matrix(c(0, cumsum(t)), n, length(t) + 1L, byrow = TRUE))
    cp <- w / rowSums(w)
    cp <- t(apply(cp, 1L, cumsum))
    as.integer(rowSums(stats::runif(n) > cp[, -ncol(cp), drop = FALSE]))
  }, integer(n))
  X <- matrix(X, nrow = n)
  colnames(X) <- paste0("I", seq_along(thr_list))
  X
}

# Every category of every item used by a respondent with a non-extreme total
# score, which CML needs.
cml_estimable <- function(X, m) {
  K <- sum(m)
  r <- rowSums(X)
  inner <- r > 0 & r < K
  all(vapply(seq_len(ncol(X)), function(i) {
    all(tabulate(X[inner, i] + 1L, nbins = m[i] + 1L) > 0L)
  }, logical(1)))
}

## ---- tables --------------------------------------------------------------

# Observed counts per item, score groups 1..K-1 in rows, categories in
# columns (only respondents with a non-extreme score are passed in).
obs_tables <- function(X, r, K, m) {
  lapply(seq_len(ncol(X)), function(i) {
    idx <- r + (K - 1L) * X[, i]          # column-major (r, x), r in 1..K-1
    matrix(tabulate(idx, nbins = (K - 1L) * (m[i] + 1L)), K - 1L, m[i] + 1L)
  })
}

# Expected counts N_r * P(X_i = x | r) for the same layout.
exp_tables <- function(thr, Nr) {
  K <- sum(lengths(thr))
  lapply(.cond_cat_probs(thr), function(Pi) Pi[2:K, , drop = FALSE] * Nr)
}

## ---- collapsing ----------------------------------------------------------
# A collapse map assigns every cell of an item's (K-1) x (m+1) table, in
# column-major order, to a collapsed cell, or NA for a cell that is empty by
# construction. It is built once from the observed-data expected counts and
# reused in every bootstrap draw (the score-group sizes are fixed there).
#
# Rule OT(cmin), per item:
# * Within a group of score groups, adjacent categories are merged until every
#   merged cell has an expected count of at least cmin (Kang and Chen, 2008):
#   the smallest cell goes into its smaller neighbour. Categories with expected
#   count 0 in the whole group are empty by construction and left out.
# * A group of score groups is acceptable when this leaves at least two cells,
#   all at least cmin. Groups that are not are merged with a neighbour,
#   working from both ends of the score range toward the middle (Orlando and
#   Thissen, 2000): the lowest group upward, the highest downward, and a middle
#   group into the neighbour with fewer respondents.

# Comparisons of expected counts use a relative tolerance, so that counts
# equal in theory (symmetric items) but not in the last bits lead to the same
# merges on every machine.
merge_categories <- function(e, cmin) {
  live <- which(e > 0)
  if (length(live) == 0L) return(list())
  grp <- as.list(live)               # feasible categories are contiguous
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

# Nr: respondents per score group (integers). Group sizes are compared on
# these, not on row sums of E, which equal them only up to rounding error, so
# ties between equal-sized groups break the same way on every machine.
#
# groups_first = TRUE (rule OTc-g, optional step 2c): before the merging
# above, adjacent score groups are merged, in the same order, until every
# group has at least cmin respondents per category that is possible for the
# item (cmin * L, L = categories with a positive expected count in the
# table). The aim is to keep categories apart by pooling score groups first.
# The usual rule then runs on the pooled groups, so every cell still has an
# expected count of at least cmin. The default (FALSE) is the rule of steps
# 1 to 4.
merge_rows <- function(rows, ok_fun, Nr) {
  repeat {
    if (length(rows) == 1L) break
    ok <- vapply(rows, ok_fun, logical(1))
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
  rows
}

collapse_map <- function(E, cmin, Nr = round(rowSums(E)), groups_first = FALSE) {
  R <- nrow(E)
  rows <- as.list(seq_len(R))
  ok_group <- function(rs) {
    e <- colSums(E[rs, , drop = FALSE])
    g <- merge_categories(e, cmin)
    tol <- 1e-9 * max(1, sum(e))
    length(g) >= 2L &&
      all(vapply(g, function(k) sum(e[k]), numeric(1)) >= cmin - tol)
  }
  if (groups_first) {
    L <- sum(colSums(E) > 0)
    rows <- merge_rows(rows, function(rs) sum(Nr[rs]) >= cmin * L, Nr)
  }
  rows <- merge_rows(rows, ok_group, Nr)
  map <- matrix(NA_integer_, R, ncol(E))
  id <- 0L
  for (rs in rows) {
    e <- colSums(E[rs, , drop = FALSE])
    for (k in merge_categories(e, cmin)) {
      id <- id + 1L
      map[rs, k] <- id
    }
  }
  # Cells with P = 0 inside a merged group stay NA when their category is
  # empty by construction in the whole group, and otherwise join that
  # category's cell (their expected and observed counts are 0 anyway).
  # With one group left the item cannot be tested: the CML estimating
  # equations make each category's expected total over all score groups equal
  # its observed total, so S-X2 is 0 up to convergence error. Such an item
  # gets an all-NA map.
  if (length(rows) < 2L) map[] <- NA_integer_
  out <- as.vector(map)
  attr(out, "groups") <- length(rows)
  out
}

# S-X2 of every item for a set of collapse maps (one per item).
sx2_stat <- function(O, E, maps) {
  vapply(seq_along(O), function(i) {
    keep <- !is.na(maps[[i]])
    if (!any(keep)) return(NA_real_)
    o <- rowsum(as.vector(O[[i]])[keep], maps[[i]][keep], reorder = FALSE)
    e <- rowsum(as.vector(E[[i]])[keep], maps[[i]][keep], reorder = FALSE)
    if (length(e) < 2L) return(NA_real_)
    sum((o - e)^2 / e)
  }, numeric(1))
}

## ---- one analysis ----------------------------------------------------------
# Observed S-X2 per item and rule, and the conditional bootstrap reference.
# Returns one row per item and rule with the statistic, the number of cells,
# the marginal bootstrap p and the WY, Holm and BH corrected p, plus the number
# of draws that could not be refitted.
# groups_first = TRUE adds the rules OTc-g (see collapse_map()), named
# "OT1g" ... , computed from the same draws.
sx2_cml_analysis <- function(X, B, cmins, groups_first = FALSE) {
  m <- apply(X, 2L, max)
  K <- sum(m)
  thr <- unname(.fit_cml_thresholds(X))
  r_all <- rowSums(X)
  keep <- r_all > 0 & r_all < K
  Xk <- X[keep, , drop = FALSE]
  r <- r_all[keep]
  Nr <- tabulate(r, nbins = K - 1L)
  O <- obs_tables(Xk, r, K, m)
  E <- exp_tables(thr, Nr)
  maps <- lapply(cmins, function(cm) lapply(E, collapse_map, cmin = cm, Nr = Nr))
  names(maps) <- paste0("OT", cmins)
  if (groups_first) {
    maps_g <- lapply(cmins, function(cm) {
      lapply(E, collapse_map, cmin = cm, Nr = Nr, groups_first = TRUE)
    })
    names(maps_g) <- paste0("OT", cmins, "g")
    maps <- c(maps, maps_g)
  }
  cells <- lapply(maps, function(mp) vapply(mp, function(v) {
    length(unique(v[!is.na(v)]))
  }, integer(1)))
  groups <- lapply(maps, function(mp) vapply(mp, attr, integer(1), "groups"))
  obs <- lapply(maps, function(mp) sx2_stat(O, E, mp))

  item_names <- colnames(X)
  sim <- lapply(maps, function(mp) {
    matrix(NA_real_, B, ncol(X), dimnames = list(NULL, item_names))
  })
  dropped <- 0L
  for (b in seq_len(B)) {
    Xb <- .sim_given_totals(thr, r)
    colnames(Xb) <- item_names
    if (!cml_estimable(Xb, m)) { dropped <- dropped + 1L; next }
    tb <- tryCatch(unname(.fit_cml_thresholds(Xb)), error = function(e) NULL)
    if (is.null(tb)) { dropped <- dropped + 1L; next }
    Ob <- obs_tables(Xb, r, K, m)
    Eb <- exp_tables(tb, Nr)
    for (k in seq_along(maps)) sim[[k]][b, ] <- sx2_stat(Ob, Eb, maps[[k]])
  }

  do.call(rbind, lapply(names(maps), function(k) {
    o <- stats::setNames(obs[[k]], item_names)
    pv <- suppressMessages(
      .bootstrap_pvalues(o, sim[[k]], correction = "fwer", tail = "upper"))
    data.frame(
      rule = k, item = seq_along(item_names), sx2 = unname(o),
      groups = groups[[k]], cells = cells[[k]], p = pv$p, padj_wy = pv$padj,
      padj_holm = stats::p.adjust(pv$p, "holm"),
      padj_bh = stats::p.adjust(pv$p, "BH"),
      draws_dropped = dropped
    )
  }))
}
