# Finite-sample behaviour of the exact references when the latent
# distribution and the item parameters are not known.
#
# Each replication draws n respondents from N(0, 1.4^2), two response vectors
# each under the null of no change, and estimates the item parameters by CML
# on the stacked data, as RMpersonChange() does by default (anchor = "stack",
# estimator = "CML", thresholds centred). Four references are then built:
#
#   plugin_true   true items, pooled over the sample's plug-in locations
#   dens_est      estimated items, pooled over the known latent density
#   plugin_est    estimated items, pooled over plug-in locations
#                 (the default of RMpersonChange)
#   perresp_est   estimated items, per-respondent null at the plug-in location
#   cond_est      estimated items, test conditional on the two-occasion total
#                 with mid-P p-values (RMpersonChange(critical = "conditional"))
#
# For each, the Type I error rate it actually has, given that replication's
# estimates, is computed exactly: the probability under the TRUE items and
# latent density that the index, computed from the estimated score-to-location
# table, lies beyond the critical value (or is flagged, for perresp_est). The
# spread over replications is the sample-to-sample variation a user faces. The
# reference with true items and known density is computed once per
# configuration.
#
# Run on the HOST from the easyRasch2 dev/ folder (about 10 min on 10 cores; the
# container smoke run of 72 tasks took 10 s on 4 cores):
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript rci_change_update/plugin_itemest.R \
#     > rci_change_update/results/plugin_itemest.log 2>&1 &
#
# Smoke test (container, 4 cores, few replications):
#   LANG=C.UTF-8 LC_ALL=C.UTF-8 RCI_SIM_SMOKE=1 Rscript rci_change_update/plugin_itemest.R
#
# Output: rci_change_update/results/plugin_itemest.rds (+ dated copy), a list with
#   $reps     one row per replication (slim, a few thousand rows)
#   $ref      true items + known density, one row per configuration
#   $info     seed, replications, versions, cores, run time
# Smoke runs write plugin_itemest_smoke.rds, which is never read by the
# dev note.
#
# Added 2026-12-07: the cond_est arm (column size_cond_est in $reps, and
# size_cond in $ref for the true items). It uses no random numbers, so the
# other columns reproduce the 2026-12-06 run exactly.
#
# The saved results in results/ were produced on the host on 2026-12-06
# (easyRasch2 1.4.0.9013) by an identical copy of this script kept outside the
# package, so only the paths above differ. Rerunning reproduces them.
# One change since then: plugin_flags() in helpers.R now flags with a 1e-12
# tolerance, so mirror-image score pairs tied at the critical value are
# treated alike. Estimated thresholds are not symmetric, so such ties do not
# arise here. A 72-replication smoke run gave identical size_perresp_est
# with and without the tolerance (2026-12-06).

source("rci_change_update/helpers.R")
dir.create("rci_change_update/results", showWarnings = FALSE)

smoke <- nzchar(Sys.getenv("RCI_SIM_SMOKE"))
n_cores <- if (smoke) 4L else NCORES
n_rep <- if (smoke) 8L else 1000L
seed <- 20261207L
t_start <- Sys.time()

RNGkind("L'Ecuyer-CMRG")
set.seed(seed)
rng_kind <- RNGkind()

q <- seq(-7, 7, length.out = 141L)
g <- dnorm(q, 0, 1.4)
alpha <- 0.05

configs <- list(
  list(items = "6 items, 4 categories", thr = mk(6, 4)),
  list(items = "12 items, 4 categories", thr = mk(12, 4)),
  list(items = "20 items, 4 categories", thr = mk(20, 4))
)
ns <- c(100L, 200L, 500L)

# ---- reference per configuration: true items, known density -------------------
ref_parts <- lapply(configs, function(cf) {
  ex <- exact_null(cf$thr, q, g, alpha)
  list(items = cf$items, vals = ex$vals, w = ex$w, crit = ex$crit[["upper"]],
       size = size_beyond(ex$vals, ex$w, ex$crit[["upper"]]),
       size_cond = sum(ex$w[cond_total_p(cf$thr, midp = TRUE) <= alpha]),
       lut = ex$lut)
})
ref <- do.call(rbind, lapply(ref_parts, function(r) {
  data.frame(items = r$items, crit = r$crit, size = r$size,
             size_cond = r$size_cond)
}))

# ---- simulation helpers ---------------------------------------------------------
sim_responses <- function(thr_list, theta) {
  vapply(thr_list, function(thr) {
    p <- t(vapply(theta, .pcm_cat_probs, numeric(length(thr) + 1L), thr = thr))
    cum <- p %*% upper.tri(diag(ncol(p)), diag = TRUE)
    rowSums(runif(length(theta)) > cum[, -ncol(p), drop = FALSE])
  }, numeric(length(theta)))
}

# Estimated thresholds as RMpersonChange() computes them by default
fit_items <- function(x1, x2) {
  cal <- as.data.frame(rbind(x1, x2))
  colnames(cal) <- paste0("I", seq_len(ncol(cal)))
  easyRasch2:::.center_thresholds(
    easyRasch2:::.rasch_fit_cml(cal, se = FALSE)$thr_list)
}

# Size of a reference given the estimated items: probability under the true
# cell weights that the estimated-table index lies beyond +-crit.
true_size <- function(vals_est, w_true, crit) sum(w_true[abs(vals_est) > crit + 1e-12])

one_rep <- function(j, n, task_seed) {
  assign(".Random.seed", task_seed, envir = .GlobalEnv)
  cf <- configs[[j]]
  rp <- ref_parts[[j]]
  M1 <- nrow(rp$vals)
  theta <- rnorm(n, 0, 1.4)
  x1 <- sim_responses(cf$thr, theta)
  x2 <- sim_responses(cf$thr, theta)
  r1 <- rowSums(x1); r2 <- rowSums(x2)
  counts <- matrix(tabulate((r2) * M1 + r1 + 1L, M1 * M1), M1, M1)

  # true items, plug-in locations
  w_pt <- plugin_null_weights(cf$thr, rp$lut, counts)
  c_pt <- exact_quantiles(rp$vals, w_pt, alpha)[["upper"]]

  # estimated items
  thr_est <- tryCatch(fit_items(x1, x2), error = function(e) NULL)
  if (is.null(thr_est) || any(lengths(thr_est) != lengths(cf$thr))) {
    return(data.frame(items = cf$items, n = n, ok = FALSE,
                      crit_plugin_true = c_pt,
                      size_plugin_true = true_size(rp$vals, rp$w, c_pt),
                      crit_dens_est = NA, size_dens_est = NA,
                      crit_plugin_est = NA, size_plugin_est = NA,
                      size_perresp_est = NA, size_cond_est = NA))
  }
  lut_est <- score_lut(thr_est)
  vals_est <- rci_grid(lut_est)
  c_de <- exact_quantiles(vals_est, null_weights(thr_est, q, g), alpha)[["upper"]]
  c_pe <- exact_quantiles(vals_est,
                          plugin_null_weights(thr_est, lut_est, counts),
                          alpha)[["upper"]]
  fl_est <- plugin_flags(thr_est, alpha)
  # Conditional flags from the estimated items, rated under the true items
  fl_cond <- cond_total_p(thr_est, midp = TRUE) <= alpha

  data.frame(items = cf$items, n = n, ok = TRUE,
             crit_plugin_true = c_pt,
             size_plugin_true = true_size(rp$vals, rp$w, c_pt),
             crit_dens_est = c_de,
             size_dens_est = true_size(vals_est, rp$w, c_de),
             crit_plugin_est = c_pe,
             size_plugin_est = true_size(vals_est, rp$w, c_pe),
             size_perresp_est = sum(rp$w[fl_est]),
             size_cond_est = sum(rp$w[fl_cond]))
}

# ---- run --------------------------------------------------------------------------
# One independent L'Ecuyer stream per task, assigned before the parallel call,
# so results do not depend on the number of cores.
tasks <- expand.grid(rep = seq_len(n_rep), n = ns, j = seq_along(configs))
streams <- vector("list", nrow(tasks))
s <- .Random.seed
for (i in seq_len(nrow(tasks))) {
  s <- parallel::nextRNGStream(s)
  streams[[i]] <- s
}

reps <- do.call(rbind, parallel::mclapply(seq_len(nrow(tasks)), function(i) {
  one_rep(tasks$j[i], tasks$n[i], streams[[i]])
}, mc.cores = n_cores, mc.preschedule = FALSE))
reps$rep <- tasks$rep

# Progress summary in the log
for (cf in unique(reps$items)) for (n in ns) {
  r <- reps[reps$items == cf & reps$n == n & reps$ok, ]
  message(sprintf("%s, n = %d: ok %d | mean size plugin_true %.4f dens_est %.4f plugin_est %.4f perresp_est %.4f cond_est %.4f | crit plugin_est 2.5-97.5%% %.3f-%.3f",
                  cf, n, nrow(r), mean(r$size_plugin_true), mean(r$size_dens_est),
                  mean(r$size_plugin_est), mean(r$size_perresp_est),
                  mean(r$size_cond_est),
                  quantile(r$crit_plugin_est, 0.025), quantile(r$crit_plugin_est, 0.975)))
}

# ---- save ---------------------------------------------------------------------------
info <- list(seed = seed, rng = rng_kind, n_rep = n_rep, ns = ns,
             n_cores = n_cores, smoke = smoke, date = Sys.Date(),
             easyRasch2 = as.character(packageVersion("easyRasch2")),
             R = R.version.string,
             minutes = as.numeric(difftime(Sys.time(), t_start, units = "mins")))
res <- list(reps = reps, ref = ref, info = info)

name <- if (smoke) "plugin_itemest_smoke" else "plugin_itemest"
saveRDS(res, file.path("rci_change_update/results", paste0(name, ".rds")))
if (!smoke) {
  saveRDS(res, file.path("rci_change_update/results",
                         paste0(name, Sys.Date(), ".rds")))
}
message("Done in ", round(info$minutes, 1), " min.")
