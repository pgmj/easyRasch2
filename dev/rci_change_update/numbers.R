# Exact quantities behind the 2026-12 update of RMpersonChange() and its help
# page. Nothing here is simulated: every value is a sum over score pairs, with
# the latent distribution integrated by quadrature.
#
# Run from the easyRasch2 dev/ folder (under a minute):
#   LANG=C.UTF-8 LC_ALL=C.UTF-8 Rscript rci_change_update/numbers.R
#
# Output: rci_change_update/results/numbers.rds, a list of data frames:
#   $length     pooled critical value, 1.96 rate and marginal reliability by
#               test length
#   $cats       pooled critical value and marginal reliability by categories
#   $targeting  pooled critical value by latent distribution (6 and 20 items)
#   $one        rates for one respondent at a known location, five rules
#   $curve      Type I error rate by location, five rules, 6 and 12 items
#   $max_rate   largest per-respondent and mid-P rate over a grid of locations
#   $power_avg  power against a 1-logit change, averaged over N(0, 1.4^2)
#   $carryover  Type I error rate, null SD and power under carry-over
#   $drift      expected estimated change by location under carry-over
#   $ordering   the two-respondent example of RCI against change
#   $ttest      PCA/t-test protocol: 1.96 rate, unflaggable share, exact crit
#   $mechanisms why the null is not N(0, 1): SE vs sampling SD, null SD of
#               the RCI, rescaled and constant-SE critical values, and the
#               per-respondent critical value at the centre (added 2026-12-07)
#   $info       versions and date

source("rci_change_update/helpers.R")
dir.create("rci_change_update/results", showWarnings = FALSE)

q <- seq(-7, 7, length.out = 141L)          # +-5 SD of N(0, 1.4^2)
g <- dnorm(q, 0, 1.4)

# ---- critical value by test length (four categories) ---------------------------
length_tab <- do.call(rbind, lapply(c(4, 6, 10, 20, 40), function(k) {
  data.frame(items = k, t(crit_row(mk(k, 4))),
             reliability = easyRasch2:::.marginal_summaries(mk(k, 4), 1.4, mu = 0)$ratio)
}))

# ---- by response categories, six items ----------------------------------------
cats_tab <- do.call(rbind, lapply(c(2, 3, 4, 5, 7), function(nc) {
  thr <- if (nc == 2) mk2(6) else mk(6, nc)
  data.frame(categories = nc, t(crit_row(thr)),
             reliability = easyRasch2:::.marginal_summaries(thr, 1.4, mu = 0)$ratio)
}))

# ---- targeting ------------------------------------------------------------------
# Shifted normals and a right-skewed distribution with the same mean and SD as
# N(0, 1.4^2): a standardised gamma with shape 4 (skewness 1). Wide nodes so
# every distribution is covered by the same grid.
tq <- seq(-10, 10, length.out = 281L)
dens <- list("N(0, 1.4^2)" = dnorm(tq, 0, 1.4),
             "N(-1, 1.4^2)" = dnorm(tq, -1, 1.4),
             "N(-2, 1.4^2)" = dnorm(tq, -2, 1.4),
             "N(-3, 1.4^2)" = dnorm(tq, -3, 1.4),
             "Right-skewed" = dgamma(4 + tq / 1.4 * 2, shape = 4))
extreme_share <- function(w) {
  M <- nrow(w)
  sum(w[c(1L, M), ]) + sum(w[-c(1L, M), c(1L, M)])
}
targeting_tab <- do.call(rbind, lapply(c(6, 20), function(k) {
  thr <- mk(k, 4)
  ref <- NULL
  do.call(rbind, lapply(names(dens), function(nm) {
    n <- exact_null(thr, tq, dens[[nm]])
    cr <- n$crit[["upper"]]
    if (is.null(ref)) ref <<- cr
    data.frame(items = k, dist = nm, extreme = extreme_share(n$w), crit = cr,
               size = size_beyond(n$vals, n$w, cr),
               size_ref = size_beyond(n$vals, n$w, ref),
               size196 = size_beyond(n$vals, n$w, 1.96))
  }))
}))

# ---- one respondent at a known location ----------------------------------------
# Flagged score pairs under five rules: the pooled critical value for
# N(0, 1.4^2), 1.96, the per-respondent null at the plug-in location, and the
# test conditional on the two-occasion total with the strict and the mid-P
# p-value. Rates are exact given the true location and true change.
ref_flags <- function(thr) {
  n <- exact_null(thr, q, g)
  # Strictly beyond the critical value, with the same 1e-12 tolerance as
  # size_beyond(), so tied mirror-image cells are treated alike.
  list(pooled = n$vals > n$crit[["upper"]] + 1e-12 |
         n$vals < n$crit[["lower"]] - 1e-12,
       z196 = abs(n$vals) > 1.96,
       plugin = plugin_flags(thr),
       strict = cond_total_p(thr) <= 0.05,
       midp = cond_total_p(thr, midp = TRUE) <= 0.05)
}
one_rates <- function(thr, fl, t0, dl = 0) {
  vapply(fl, function(f) flag_rate(thr, f, t0, dl), numeric(1L))
}
sets <- list("6" = mk(6, 4), "12" = mk(12, 4), "20" = mk(20, 4))
flags <- lapply(sets, ref_flags)
one_tab <- do.call(rbind, lapply(names(sets), function(k) {
  rbind(
    do.call(rbind, lapply(0:3, function(t0) {
      data.frame(items = as.integer(k), what = "type1", theta = t0, delta = 0,
                 t(one_rates(sets[[k]], flags[[k]], t0)))
    })),
    do.call(rbind, lapply(0:2, function(t0) {
      data.frame(items = as.integer(k), what = "power", theta = t0, delta = 1,
                 t(one_rates(sets[[k]], flags[[k]], t0, 1)))
    })))
}))

# Largest Type I error rate over a fine grid of locations, per-respondent null
# and mid-P conditional test, four to twenty items
grid_th <- seq(-5, 5, by = 0.05)
max_tab <- do.call(rbind, lapply(c(4, 6, 12, 20), function(k) {
  thr <- mk(k, 4)
  fl <- if (as.character(k) %in% names(flags)) flags[[as.character(k)]] else
    list(plugin = plugin_flags(thr), midp = cond_total_p(thr, midp = TRUE) <= 0.05)
  r <- vapply(c("plugin", "midp"), function(rule) {
    rr <- vapply(grid_th, function(t) flag_rate(thr, fl[[rule]], t), numeric(1L))
    c(max = max(rr), at = grid_th[which.max(rr)])
  }, numeric(2L))
  data.frame(items = k, plugin_max = r["max", "plugin"], plugin_at = r["at", "plugin"],
             midp_max = r["max", "midp"], midp_at = r["at", "midp"])
}))

# Type I error rate by location for the figure in the dev note, 6 and 12 items
curve_th <- seq(-4, 4, by = 0.1)
curve_tab <- do.call(rbind, lapply(c("6", "12"), function(k) {
  do.call(rbind, lapply(names(flags[[k]]), function(rule) {
    data.frame(items = as.integer(k), rule = rule, theta = curve_th,
               rate = vapply(curve_th, function(t)
                 flag_rate(sets[[k]], flags[[k]][[rule]], t), numeric(1L)))
  }))
}))

# Power against a true change of 1 logit, averaged over N(0, 1.4^2)
gw <- g / sum(g)
power_avg <- do.call(rbind, lapply(names(sets), function(k) {
  data.frame(items = as.integer(k), t(vapply(flags[[k]], function(f) {
    sum(gw * vapply(q, function(t) flag_rate(sets[[k]], f, t, 1), numeric(1L)))
  }, numeric(1L))))
}))

# ---- carry-over (Marais, 2009, generalised to polytomous items) ----------------
# Critical values are calibrated under independence, as a user would.
co_ds <- c(0, 0.5, 1)
co_sets <- list("20 items" = mk_wide(20, 4), "6 items" = mk(6, 4))
carry_tab <- do.call(rbind, lapply(names(co_sets), function(nm) {
  thr <- co_sets[[nm]]
  n0 <- exact_null(thr, q, g)
  cu <- n0$crit[["upper"]]
  cl <- n0$crit[["lower"]]
  do.call(rbind, lapply(co_ds, function(d) {
    J <- lapply(q, function(t) joint_score_dist(thr, t, d))
    W <- Reduce(`+`, Map(`*`, J, gw))
    up <- vapply(J, function(x) sum(x[n0$vals > cu + 1e-12]), numeric(1L))
    dn <- vapply(J, function(x) sum(x[n0$vals < cl - 1e-12]), numeric(1L))
    hi <- q > 0
    Wc <- joint_weights(thr, q, g, d, delta = 0.5)
    data.frame(items = nm, d = d,
               size = size_beyond(n0$vals, W, cu),
               sd = sqrt(sum(W * n0$vals^2)),
               up_share_hi = sum(gw[hi] * up[hi]) /
                 sum(gw[hi] * (up[hi] + dn[hi])),
               power = sum(Wc[n0$vals > cu + 1e-12]))
  }))
}))

co_thr <- co_sets[["20 items"]]
co_lut <- score_lut(co_thr)
co_diff <- outer(co_lut$theta, co_lut$theta, function(a, b) b - a)
drift <- expand.grid(theta = seq(-3, 3, by = 0.5), d = co_ds,
                     delta = c(0, 0.5))
drift$change <- mapply(function(t, d, dl) {
  sum(joint_score_dist(co_thr, t, d, dl) * co_diff)
}, drift$theta, drift$d, drift$delta)

# ---- the RCI does not order respondents by change --------------------------------
ord_lut <- score_lut(mk(6, 4))
ord_g <- rci_grid(ord_lut)
ordering <- data.frame(
  pair = c("0 -> 18", "3 -> 15"),
  change = c(ord_lut$theta[19] - ord_lut$theta[1], ord_lut$theta[16] - ord_lut$theta[4]),
  rci = c(ord_g[1, 19], ord_g[4, 16]),
  se_min = min(ord_lut$se), se_max = max(ord_lut$se))

# ---- PCA/t-test protocol: size of the 1.96 rule for fixed splits ------------------
ttest <- do.call(rbind, lapply(tt_configs(), function(cf) {
  data.frame(split = cf[[1]], t(ttest_null(cf[[2]], cf[[3]], mu = cf[[4]])))
}))

# ---- why the null is not N(0, 1) --------------------------------------------------
# For each item set and latent mean: the pooled critical value; the SD of the
# RCI under the null and the critical value of RCI / SD (what is left once the
# overstated standard errors are rescaled away); the critical value when the
# same differences are divided by one constant SE with the same mean square
# (what self-normalisation adds); and, at the centre, the reported SE against
# the sampling SD of the estimate at theta = 0 and theta = 3, and the
# per-respondent critical value for a respondent at theta = 0.
mech <- do.call(rbind, lapply(list(list(6, 0), list(12, 0), list(20, 0),
                                   list(6, -2)), function(cf) {
  thr <- mk(cf[[1]], 4)
  qq <- seq(cf[[2]] - 7, cf[[2]] + 7, length.out = 141L)
  n <- exact_null(thr, qq, dnorm(qq, cf[[2]], 1.4))
  sdv <- sqrt(sum(n$w * n$vals^2))
  dif <- outer(n$lut$theta, n$lut$theta, function(a, b) b - a)
  s2 <- outer(n$lut$se^2, n$lut$se^2, `+`)
  const <- sqrt(sum(n$w * s2))
  se_vs_sd <- function(t) {
    d <- score_dist(thr, t)
    m <- sum(d * n$lut$theta)
    c(se = sum(d * n$lut$se), sd = sqrt(sum(d * (n$lut$theta - m)^2)))
  }
  d0 <- score_dist(thr, 0)
  data.frame(items = cf[[1]], mu = cf[[2]], crit = n$crit[["upper"]],
             null_sd = sdv,
             crit_rescaled = exact_quantiles(n$vals / sdv, n$w)[["upper"]],
             crit_const_se = exact_quantiles(dif / const, n$w)[["upper"]],
             se_t0 = se_vs_sd(0)[["se"]], sd_t0 = se_vs_sd(0)[["sd"]],
             se_t3 = se_vs_sd(3)[["se"]], sd_t3 = se_vs_sd(3)[["sd"]],
             crit_at_0 = exact_quantiles(n$vals, outer(d0, d0))[["upper"]])
}))

# ---- save -------------------------------------------------------------------------
res <- list(length = length_tab, cats = cats_tab, targeting = targeting_tab,
            one = one_tab, curve = curve_tab, max_rate = max_tab, power_avg = power_avg, carryover = carry_tab,
            drift = drift, ordering = ordering, ttest = ttest,
            mechanisms = mech,
            info = list(date = Sys.Date(),
                        easyRasch2 = as.character(packageVersion("easyRasch2")),
                        R = R.version.string))
saveRDS(res, "rci_change_update/results/numbers.rds")
print(res[setdiff(names(res), c("info", "curve", "drift"))], digits = 4)
