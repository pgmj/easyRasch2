# Shared functions for the scripts in dev/rci_change_update/.
#
# The exact null needs three easyRasch2 internals: PCM category probabilities,
# the WLE score-to-location lookup, and the canonical response pattern for a
# score. They are bound here so that a change in the package surfaces in one
# place. The functions extend those of dev/rci_exact_null.qmd and
# dev/rci_crit_by_length.R, where they were validated against simulation, and
# are validated again against simulated response vectors in validation.R here.
# Source from the easyRasch2 dev/ folder:
#   source("rci_change_update/helpers.R")

NCORES <- 10L

.pcm_cat_probs <- easyRasch2:::.pcm_cat_probs
.theta_wle <- easyRasch2:::.theta_wle
.score_pattern <- easyRasch2:::.score_pattern

# ---- item sets ---------------------------------------------------------------
# k items over [-1.2, 1.2], ncat response categories, thresholds spread 0.9
# logits either side of each item location.
mk <- function(k, ncat) {
  lapply(seq(-1.2, 1.2, length.out = k),
         function(b) b + seq(-0.9, 0.9, length.out = ncat - 1L))
}
# Dichotomous items over the same range. mk(k, 2) would shift every item down
# by 0.9 logits and confound test length with targeting.
mk2 <- function(k) as.list(seq(-1.2, 1.2, length.out = k))

# ---- Lord-Wingersky: exact sum-score distribution given theta -----------------
# The loop runs over response categories, not over scores, so it stays fast at
# hundreds of items. Agrees with the score-wise loop of the dev note to 1e-16.
score_dist <- function(thr_list, theta) {
  d <- 1
  for (thr in thr_list) {
    p <- .pcm_cat_probs(theta, thr)
    n <- length(d)
    nd <- numeric(n + length(p) - 1L)
    for (x in seq_along(p)) {
      idx <- seq_len(n) + x - 1L
      nd[idx] <- nd[idx] + d * p[x]
    }
    d <- nd
  }
  d                                   # index is score + 1
}

# ---- score -> (theta, SE) lookup, WLE -----------------------------------------
score_lut <- function(thr_list) {
  steps <- vapply(thr_list, length, integer(1L))
  m <- vapply(0:sum(steps), function(r) {
    .theta_wle(.score_pattern(r, steps), thr_list, c(-10, 10))
  }, numeric(2L))
  list(theta = m[1L, ], se = m[2L, ])
}

# RCI value in every cell of the (score_1, score_2) grid
rci_grid <- function(lut) {
  outer(seq_along(lut$theta), seq_along(lut$theta), function(i, j) {
    (lut$theta[j] - lut$theta[i]) / sqrt(lut$se[i]^2 + lut$se[j]^2)
  })
}

# ---- exact null ----------------------------------------------------------------
# Weight on each cell, pooled over person locations. `thetas` are the
# locations and `wts` their weights: a sample with equal weights, or
# quadrature nodes with density weights.
null_weights <- function(thr_list, thetas, wts = rep(1, length(thetas))) {
  w <- Reduce(`+`, Map(function(t, wt) {
    d <- score_dist(thr_list, t)
    wt * outer(d, d)
  }, thetas, wts))
  w / sum(w)
}

# Two-sided exact critical values from a value grid and its weights
exact_quantiles <- function(vals, w, alpha = 0.05) {
  o <- order(as.numeric(vals))
  v <- as.numeric(vals)[o]
  cw <- cumsum(as.numeric(w)[o])
  c(lower = v[which(cw >= alpha / 2)[1L]],
    upper = v[which(cw >= 1 - alpha / 2)[1L]])
}

# Convenience wrapper: exact critical values for an item set under
# N(mu, sigma), integrated by quadrature so the result is deterministic.
exact_crit <- function(thr_list, mu = 0, sigma = 1.4, nq = 141L,
                       alpha = 0.05) {
  q <- seq(mu - 5 * sigma, mu + 5 * sigma, length.out = nq)
  lut <- score_lut(thr_list)
  exact_quantiles(rci_grid(lut),
                  null_weights(thr_list, q, dnorm(q, mu, sigma)), alpha)
}

# Probability under the null that the index lies strictly beyond +-crit. This
# is the decision rule RMpersonChange() uses (rci > upper, rci < lower), so the
# size of the exact test is at most alpha.
size_beyond <- function(vals, w, crit) {
  sum(w[abs(vals) > crit + 1e-12])
}

# Grid, weights and critical values for an item set under a latent density
# given on quadrature nodes q (density values g, normalised inside).
exact_null <- function(thr_list, q, g, alpha = 0.05) {
  lut <- score_lut(thr_list)
  vals <- rci_grid(lut)
  w <- null_weights(thr_list, q, g)
  list(lut = lut, vals = vals, w = w,
       crit = exact_quantiles(vals, w, alpha))
}

# Plug-in location of every score pair: the inverse-variance weighted mean of
# the two estimates, as in RMpersonChange() (.pc_theta_null).
plugin_theta <- function(lut) {
  w <- 1 / lut$se^2
  outer(seq_along(lut$theta), seq_along(lut$theta), function(i, j) {
    (lut$theta[i] * w[i] + lut$theta[j] * w[j]) / (w[i] + w[j])
  })
}

# Pooled null over plug-in locations. cell_w holds the weight of each score
# pair: observed counts for a sample, or the true cell probabilities for the
# large-sample limit. Each occupied cell contributes the null at its plug-in
# location, with its weight.
plugin_null_weights <- function(thr_list, lut, cell_w) {
  tn <- plugin_theta(lut)
  keep <- cell_w > 0
  null_weights(thr_list, tn[keep], cell_w[keep])
}

# Pooled critical value and the size of the 1.96 rule under N(mu, sigma)
crit_row <- function(thr_list, mu = 0, sigma = 1.4, nq = 141L) {
  q <- seq(mu - 5 * sigma, mu + 5 * sigma, length.out = nq)
  n <- exact_null(thr_list, q, dnorm(q, mu, sigma))
  c(crit = n$crit[["upper"]], size196 = size_beyond(n$vals, n$w, 1.96))
}

# Load a saved result, or stop and name the script that makes it. Rendering
# the dev note never recomputes anything that takes more than seconds.
cached <- function(name, script) {
  f <- file.path("rci_change_update", "results", paste0(name, ".rds"))
  if (!file.exists(f)) {
    stop("Missing ", f, ". Run ", script, " first.", call. = FALSE)
  }
  readRDS(f)
}

# ---- response dependence between occasions (carry-over) -------------------------
# Marais's (2009) model, generalised to polytomous items: at occasion 2 every
# threshold of item j is shifted by (1 - 2 x_j1 / m_j) d, where x_j1 is the
# occasion-1 response and m_j the item's maximum. A high response at occasion 1
# makes the item easier at occasion 2. Reduces to Marais's dichotomous form
# when m_j = 1. Shifting all thresholds by s equals shifting theta by -s.
#
# Given theta the item pairs (x_j1, x_j2) are still independent across items,
# so the joint distribution of the two sum scores follows from a
# two-dimensional Lord-Wingersky recursion. Nothing is simulated.
# `delta` is a true change added to theta at occasion 2.
joint_score_dist <- function(thr_list, theta, d = 0, delta = 0) {
  D <- matrix(1, 1L, 1L)
  for (thr in thr_list) {
    m <- length(thr)
    p1 <- .pcm_cat_probs(theta, thr)
    # P(x1 = a, x2 = b | theta): rows a, columns b
    P <- t(vapply(0:m, function(a) {
      p1[a + 1L] * .pcm_cat_probs(theta + delta - (1 - 2 * a / m) * d, thr)
    }, numeric(m + 1L)))
    nr <- nrow(D)
    nc <- ncol(D)
    ND <- matrix(0, nr + m, nc + m)
    for (a in 0:m) for (b in 0:m) {
      ND[a + seq_len(nr), b + seq_len(nc)] <-
        ND[a + seq_len(nr), b + seq_len(nc)] + D * P[a + 1L, b + 1L]
    }
    D <- ND
  }
  D                                   # [r1 + 1, r2 + 1]
}

# Pooled joint weights under a latent density on quadrature nodes q
joint_weights <- function(thr_list, q, g, d = 0, delta = 0) {
  g <- g / sum(g)
  Reduce(`+`, Map(function(t, wt) wt * joint_score_dist(thr_list, t, d, delta),
                  q, g))
}

# Item set used for the carry-over results: wider spread than mk(), following
# the [-2.5, 2.5] item range of Marais (2009)
mk_wide <- function(k, ncat) {
  lapply(seq(-2.5, 2.5, length.out = k),
         function(b) b + seq(-0.9, 0.9, length.out = ncat - 1L))
}

# ---- PCA/t-test protocol: the same statistic with item subtests ----------------
# Exact null of t = (theta_A - theta_B) / sqrt(SE_A^2 + SE_B^2) for a fixed split
# of the items into subtests A (idxA) and B (the rest), pooled over N(mu, sigma).
# Returns the size of the 1.96 rule, the share of respondents whose total score
# admits no split beyond +-1.96, and the pooled exact critical values.
ttest_null <- function(thr_all, idxA, mu = 0, sigma = 1.4, nq = 141L) {
  A <- thr_all[idxA]
  B <- thr_all[-idxA]
  lA <- score_lut(A)
  lB <- score_lut(B)
  tv <- outer(seq_along(lA$theta), seq_along(lB$theta), function(i, j) {
    (lA$theta[i] - lB$theta[j]) / sqrt(lA$se[i]^2 + lB$se[j]^2)
  })
  q <- seq(mu - 5 * sigma, mu + 5 * sigma, length.out = nq)
  g <- dnorm(q, mu, sigma)
  g <- g / sum(g)
  W <- Reduce(`+`, Map(function(t, wt) {
    wt * outer(score_dist(A, t), score_dist(B, t))
  }, q, g))
  W <- W / sum(W)
  tot <- outer(seq_len(nrow(W)), seq_len(ncol(W)), `+`)
  can_flag <- tapply(as.vector(abs(tv) > 1.96), as.vector(tot), any)
  unflag <- sum(W[as.vector(tot) %in% as.integer(names(can_flag)[!can_flag])])
  cr <- exact_quantiles(tv, W)
  c(size196 = size_beyond(tv, W, 1.96), unflaggable = unflag,
    lower = cr[["lower"]], upper = cr[["upper"]])
}

# ---- null conditional on the two-occasion total -----------------------------
# Under the Rasch model P(r1 | r1 + r2 = s) = gamma(r1) gamma(s - r1) / gamma_2(s)
# is free of theta. It is evaluated as P(r1 | theta) P(s - r1 | theta) at any
# convenient theta and normalised within each total. Adapted from
# dev/conditional_total_null.R.
cond_total_null <- function(thr_list, theta_eval = 0) {
  vals <- rci_grid(score_lut(thr_list))
  d <- score_dist(thr_list, theta_eval)
  M <- length(d) - 1L
  lapply(0:(2L * M), function(s) {
    a <- max(0L, s - M):min(M, s)
    w <- d[a + 1L] * d[s - a + 1L]
    list(a = a, p = w / sum(w), rci = vals[cbind(a + 1L, s - a + 1L)])
  })
}

# Conditional two-sided p-value for every score pair. midp = TRUE counts half
# of the probability tied with the observed |RCI|.
cond_total_p <- function(thr_list, midp = FALSE) {
  cn <- cond_total_null(thr_list)
  M <- (length(cn) - 1L) / 2L
  P <- matrix(NA_real_, M + 1L, M + 1L)
  for (si in seq_along(cn)) {
    x <- cn[[si]]
    ax <- abs(x$rci)
    for (u in seq_along(x$a)) {
      gt <- sum(x$p[ax > ax[u] + 1e-12])
      eq <- sum(x$p[abs(ax - ax[u]) <= 1e-12])
      P[x$a[u] + 1L, (si - 1L) - x$a[u] + 1L] <- if (midp) gt + eq / 2 else gt + eq
    }
  }
  P
}

# Flags of the per-respondent null of RMpersonChange(conditional_crit = TRUE)
# for every score pair: critical values from the null at the inverse-variance
# weighted mean of the two estimates, flagged strictly beyond them.
# The tolerance matters: the WLE lookup is symmetric only to about 1e-15, so
# mirror-image score pairs whose |RCI| equals the critical value would
# otherwise be split arbitrarily, one flagged and one not.
plugin_flags <- function(thr_list, alpha = 0.05) {
  lut <- score_lut(thr_list)
  vals <- rci_grid(lut)
  M <- length(lut$theta) - 1L
  w <- 1 / lut$se^2
  tn <- outer(seq_len(M + 1L), seq_len(M + 1L), function(i, j) {
    (lut$theta[i] * w[i] + lut$theta[j] * w[j]) / (w[i] + w[j])
  })
  fl <- matrix(FALSE, M + 1L, M + 1L)
  for (k in seq_along(tn)) {
    d <- score_dist(thr_list, tn[k])
    cr <- exact_quantiles(vals, outer(d, d), alpha)
    fl[k] <- vals[k] < cr[["lower"]] - 1e-12 || vals[k] > cr[["upper"]] + 1e-12
  }
  fl
}

# Exact rejection rate for one respondent at true location t0 with true change
# delta, for a logical matrix of flagged score pairs
flag_rate <- function(thr_list, flags, t0, delta = 0) {
  sum(outer(score_dist(thr_list, t0), score_dist(thr_list, t0 + delta))[flags])
}

# Fixed splits for the PCA/t-test protocol: label, item set, items in
# subset A, latent mean. Append new rows at the end.
tt_configs <- function() {
  list(
    list("12 items, 6/6", mk(12, 4), seq(1, 12, by = 2), 0),
    list("20 items, 10/10", mk(20, 4), seq(1, 20, by = 2), 0),
    list("40 items, 20/20", mk(40, 4), seq(1, 40, by = 2), 0),
    list("20 items (2 cat), 10/10", mk2(20), seq(1, 20, by = 2), 0),
    list("20 items, 4/16", mk(20, 4), seq(1, 20, by = 5), 0),
    list("20 items, easy/hard", mk(20, 4), 1:10, 0),
    list("20 items, 10/10, off target", mk(20, 4),
         seq(1, 20, by = 2), -2),
    list("4 items, 2/2", mk(4, 4), c(1, 3), 0),
    # 12 items with four left out (loadings between the cutoffs), rest 4/4
    list("12 items, 4/4, 4 unused", mk(12, 4)[-c(3, 6, 9, 12)],
         c(1, 3, 5, 7), 0))
}
