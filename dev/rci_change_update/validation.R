# Validation of the exact null of the Rasch RCI against Monte Carlo.
#
# Part A (pooled null, known item parameters). For each configuration,
# person locations are drawn from the latent distribution, and two response
# vectors are drawn per person from the model with no change. A WLE location
# and SE are then estimated from each full response vector. The lookup table,
# the Lord-Wingersky recursion and quadrature are not used, so the Monte Carlo
# path does not rely on sufficiency. Its rejection rates and quantiles are
# compared with the exact values from R/helpers.R.
#
# Part B (one data set, the package's two reference paths). On one simulated
# data set, item parameters are estimated by CML, and per-respondent p-values,
# classifications and run times are compared between the exact reference and
# a 4000-iteration Monte Carlo reference. Both paths run on a single core, so
# the timing is a like-for-like comparison.
#
# Run on the HOST from the easyRasch2 dev/ folder (roughly 15-30 min on 10 cores; the
# container smoke run of 4000 per configuration took 12 s on 4 cores):
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript rci_change_update/validation.R \
#     > rci_change_update/results/validation.log 2>&1 &
#
# Smoke test (container, 4 cores, small n):
#   LANG=C.UTF-8 LC_ALL=C.UTF-8 RCI_VAL_SMOKE=1 Rscript rci_change_update/validation.R
#
# Output: rci_change_update/results/validation.rds (+ dated copy), a list with
#   $pooled  one row per configuration (Part A)
#   $single  one-row comparison of the two reference paths (Part B)
#   $info    seed, n, versions, cores, run time
# Smoke runs write validation_smoke.rds, which is never read by the dev note.
#
# The saved results in results/ were produced on the host on 2026-12-06
# (easyRasch2 1.4.0.9013) by an identical copy of this script kept outside the
# package, so only the paths above differ. Rerunning reproduces them.

source("rci_change_update/helpers.R")
dir.create("rci_change_update/results", showWarnings = FALSE)

smoke <- nzchar(Sys.getenv("RCI_VAL_SMOKE"))
n_cores <- if (smoke) 4L else NCORES
n_pers <- if (smoke) 4000L else 1000000L   # respondents per configuration
n_single <- 200L                            # Part B sample size
sim_iter <- if (smoke) 200L else 4000L      # Part B Monte Carlo iterations
seed <- 20261206L
t_start <- Sys.time()

RNGkind("L'Ecuyer-CMRG")
set.seed(seed)
# Recorded now: the package call in Part B resets the generator kind.
rng_kind <- RNGkind()

# ---- latent distributions ------------------------------------------------------
# Each has a sampler and a density on quadrature nodes, so the exact and the
# simulated nulls integrate over the same distribution. The skewed one is a
# standardised Gamma(4) (skewness 1), rescaled to the requested mean and SD.
lat_normal <- function(mu, sigma) {
  list(label = sprintf("Normal, mean %g, SD %g", mu, sigma),
       draw = function(n) rnorm(n, mu, sigma),
       nodes = function(nq = 141L) {
         q <- seq(mu - 5 * sigma, mu + 5 * sigma, length.out = nq)
         list(q = q, g = dnorm(q, mu, sigma))
       })
}
lat_skew <- function(mu, sigma, shape = 4) {
  to_theta <- function(x) mu + sigma * (x - shape) / sqrt(shape)
  list(label = sprintf("Right-skewed (skewness %.1f), mean %g, SD %g",
                       2 / sqrt(shape), mu, sigma),
       draw = function(n) to_theta(rgamma(n, shape)),
       nodes = function(nq = 401L) {
         x <- seq(0, qgamma(1 - 1e-10, shape), length.out = nq)
         list(q = to_theta(x), g = dgamma(x, shape))
       })
}

# ---- item sets -------------------------------------------------------------------
# Nine items over [-1.2, 1.2] with 2, 3 and 4 categories in turn.
mk_mixed <- function(k = 9) {
  ncat <- rep(c(2L, 3L, 4L), length.out = k)
  Map(function(b, m) {
    if (m == 2L) b else b + seq(-0.9, 0.9, length.out = m - 1L)
  }, seq(-1.2, 1.2, length.out = k), ncat)
}

configs <- list(
  list(items = "6 items, 4 categories", thr = mk(6, 4), lat = lat_normal(0, 1.4)),
  list(items = "6 items, 4 categories", thr = mk(6, 4), lat = lat_skew(0, 1.4)),
  list(items = "6 items, 4 categories", thr = mk(6, 4), lat = lat_normal(-2, 1.4)),
  list(items = "6 items, 4 categories", thr = mk(6, 4), lat = lat_skew(-2, 1.4)),
  list(items = "9 items, 2/3/4 categories", thr = mk_mixed(9), lat = lat_normal(0, 1.4)),
  list(items = "12 items, 4 categories", thr = mk(12, 4), lat = lat_normal(0, 1.4)),
  list(items = "20 items, 2 categories", thr = mk2(20), lat = lat_normal(0, 1.4)),
  list(items = "20 items, 2 categories", thr = mk2(20), lat = lat_skew(0, 1.4)),
  list(items = "40 items, 4 categories", thr = mk(40, 4), lat = lat_normal(0, 1.4))
)

# ---- simulation helpers ------------------------------------------------------------
# Responses to every item for every person, n x k integer matrix.
sim_responses <- function(thr_list, theta) {
  vapply(thr_list, function(thr) {
    p <- t(vapply(theta, .pcm_cat_probs, numeric(length(thr) + 1L), thr = thr))
    cum <- p %*% upper.tri(diag(ncol(p)), diag = TRUE)
    rowSums(runif(length(theta)) > cum[, -ncol(p), drop = FALSE])
  }, numeric(length(theta)))
}

# WLE and SE from each full response vector, in parallel chunks.
wle_rows <- function(resp, thr_list) {
  idx <- parallel::splitIndices(nrow(resp), n_cores * 4L)
  out <- parallel::mclapply(idx, function(ii) {
    t(vapply(ii, function(i) .theta_wle(resp[i, ], thr_list, c(-10, 10)),
             numeric(2L)))
  }, mc.cores = n_cores)
  do.call(rbind, out)
}

# Monte Carlo standard error of a proportion
mcse <- function(p, n) sqrt(p * (1 - p) / n)

# ---- Part A: pooled null ------------------------------------------------------------
pooled <- do.call(rbind, lapply(seq_along(configs), function(j) {
  cf <- configs[[j]]
  t0 <- Sys.time()

  nd <- cf$lat$nodes()
  ex <- exact_null(cf$thr, nd$q, nd$g)
  crit <- ex$crit[["upper"]]
  stopifnot(isTRUE(all.equal(-ex$crit[["lower"]], crit)))

  theta <- cf$lat$draw(n_pers)
  e1 <- wle_rows(sim_responses(cf$thr, theta), cf$thr)
  e2 <- wle_rows(sim_responses(cf$thr, theta), cf$thr)
  rci <- (e2[, 1] - e1[, 1]) / sqrt(e1[, 2]^2 + e2[, 2]^2)

  # Same strict rule as the exact size: beyond the critical value.
  sim_exact <- mean(abs(rci) > crit + 1e-12)
  sim_196 <- mean(abs(rci) > 1.96)
  ex_exact <- size_beyond(ex$vals, ex$w, crit)
  ex_196 <- size_beyond(ex$vals, ex$w, 1.96)

  # Largest gap between the exact and the empirical CDF over the attainable
  # values, as a single summary of agreement across the whole null.
  v <- as.numeric(ex$vals); w <- as.numeric(ex$w)
  o <- order(v); v <- v[o]; w <- w[o]
  keep <- c(diff(v) > 1e-9, TRUE)
  cdf_ex <- cumsum(w)[keep]
  cdf_sim <- ecdf(rci)(v[keep] + 1e-9)
  q_sim <- unname(quantile(rci, c(0.025, 0.975), type = 1))

  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  message(sprintf("%d/%d %s | %s: exact %.3f, sim %.3f/%.3f, size %.4f vs %.4f (%.0f s)",
                  j, length(configs), cf$items, cf$lat$label, crit,
                  q_sim[1], q_sim[2], ex_exact, sim_exact, secs))

  data.frame(items = cf$items, latent = cf$lat$label,
             crit_exact = crit, q_sim_lower = q_sim[1], q_sim_upper = q_sim[2],
             size_exact = ex_exact, size_sim = sim_exact,
             size_sim_mcse = mcse(sim_exact, n_pers),
             size196_exact = ex_196, size196_sim = sim_196,
             size196_sim_mcse = mcse(sim_196, n_pers),
             max_cdf_gap = max(abs(cdf_ex - cdf_sim)),
             n = n_pers, seconds = secs)
}))

# ---- Part B: the two reference paths on one data set -------------------------------
thr_b <- mk(6, 4)
theta_b <- rnorm(n_single, 0, 1.4)
t1 <- as.data.frame(sim_responses(thr_b, theta_b))
t2 <- as.data.frame(sim_responses(thr_b, theta_b))
colnames(t1) <- colnames(t2) <- paste0("I", seq_along(thr_b))

tm_ex <- system.time(
  r_ex <- easyRasch2::RMpersonChange(t1, t2, critical = "exact")
)[["elapsed"]]
tm_sim <- system.time(
  r_sim <- easyRasch2::RMpersonChange(t1, t2, critical = "simulate",
                                      sim_iter = sim_iter, parallel = FALSE,
                                      seed = seed)
)[["elapsed"]]

single <- data.frame(
  n = n_single, sim_iter = sim_iter,
  crit_exact_lower = r_ex$crit_lower[1], crit_exact_upper = r_ex$crit_upper[1],
  crit_sim_lower = r_sim$crit_lower[1], crit_sim_upper = r_sim$crit_upper[1],
  p_cor = cor(r_ex$p_value, r_sim$p_value, use = "complete.obs"),
  p_max_abs_diff = max(abs(r_ex$p_value - r_sim$p_value), na.rm = TRUE),
  class_agree = mean(as.character(r_ex$change_class) ==
                       as.character(r_sim$change_class)),
  seconds_exact = tm_ex, seconds_sim = tm_sim)
message(sprintf("Part B: p cor %.4f, classes agree %.3f, %.2f s vs %.1f s",
                single$p_cor, single$class_agree, tm_ex, tm_sim))

# ---- save ---------------------------------------------------------------------------
info <- list(seed = seed, rng = rng_kind, n_pers = n_pers, n_cores = n_cores,
             smoke = smoke, date = Sys.Date(),
             easyRasch2 = as.character(packageVersion("easyRasch2")),
             R = R.version.string,
             minutes = as.numeric(difftime(Sys.time(), t_start, units = "mins")))
res <- list(pooled = pooled, single = single, info = info)

name <- if (smoke) "validation_smoke" else "validation"
saveRDS(res, file.path("rci_change_update/results", paste0(name, ".rds")))
if (!smoke) {
  saveRDS(res, file.path("rci_change_update/results",
                         paste0(name, Sys.Date(), ".rds")))
}
message("Done in ", round(info$minutes, 1), " min.")
