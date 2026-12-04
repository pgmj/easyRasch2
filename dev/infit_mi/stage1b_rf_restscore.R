# Stage 1b of dev/infit_mi/PLAN.md: two more imputation methods in the Stage 1
# grid, compared with pmm and polr on how much of the complete-data infit
# survives imputation. No bootstrap.
#
# Methods added (2026-12-02):
#   rf     mice's random-forest imputation (method = "rf", ranger, the mice
#          default of 10 trees), on the numeric item scores. Prompted by
#          Yanarates (2026, APM), where rf came closest to complete-data CFA
#          results. Its ordinal arm showed no difference and left out polr.
#   rspmm  restscore pmm: each item is imputed by pmm with one predictor, the
#          sum of the other items (their current imputed values). Under the
#          Rasch model an item depends on the other items only through that
#          restscore, so this imputation model matches the analysis model.
#          pmm with one predictor matches donors on the restscore. Defined
#          below as mice.impute.rspmm().
#
# Criterion: paired agreement with the complete-data infit T0, which governs
# how much detection power survives imputation (Stage 3a lost 17-23 points
# at 25% MCAR with pmm or polr). Per item: cor(T0, Tbar), RMSE of Tbar - T0,
# shift, sd(Tbar) / sd(T0), Rubin SE / sd(Tbar), and the paired MSE difference
# against Stage 1 pmm on the same replicate.
#
# Pairing: the seed of each replicate is the one Stage 1 used for its pmm cell
# with the same arm and n, so the complete data, T0 and the mask are identical
# to stage1_cells/*_pmm.rds rep for rep (checked in the summary). Stage 1's
# polr cells used different seeds, so polr enters the comparison unpaired.
#
# Grid: arm (phq9, dich20) x n (250, 500) x method (rf, rspmm), 25% MCAR on
# items 2..k, m = 5, maxit = 10, as Stage 1. The mice run time per replicate is
# recorded, since rf cost decides whether it is usable under Option C.
#
# Output: one rds per cell in stage1b_cells/ (restarts skip finished cells),
# then stage1b_summary.rds (+ dated copy). Covered by .gitignore except the
# undated summary.
#
# Run from the package root. Smoke test (container, 4 workers, 4 reps):
#   MI1B_SMOKE=1 LANG=C.UTF-8 LC_ALL=C.UTF-8 Rscript dev/infit_mi/stage1b_rf_restscore.R
# Full run on the host (10 workers, 500 reps):
#   MI1B_WORKERS=10 LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 \
#     nohup Rscript dev/infit_mi/stage1b_rf_restscore.R > dev/infit_mi/stage1b_run.log 2>&1 &

SMOKE <- nzchar(Sys.getenv("MI1B_SMOKE"))
WORKERS <- as.integer(Sys.getenv("MI1B_WORKERS", if (SMOKE) "4" else "10"))
REPS <- if (SMOKE) 4L else 500L
M_IMP <- 5L
MAXIT <- 10L

out_dir <- "dev/infit_mi"
cell_dir <- file.path(out_dir, if (SMOKE) "stage1b_smoke_cells" else "stage1b_cells")
stage1_dir <- file.path(out_dir, "stage1_cells")
dir.create(cell_dir, recursive = TRUE, showWarnings = FALSE)

pkgload::load_all(".", quiet = TRUE)

# --- Generating parameters (identical to Stage 1) ----------------------------
phq9_mat <- as.matrix(phq9[, 1:9])
phq9_thr <- .fit_cml_thresholds(phq9_mat)
phq9_lat <- .latent_moments(phq9_mat, phq9_thr)
ARMS <- list(
  phq9 = list(thr = unname(phq9_thr), mu = phq9_lat$mean, sd = phq9_lat$sd),
  dich20 = list(thr = as.list(seq(-2, 2, length.out = 20)), mu = 0, sd = 1)
)

# Stage 1 design order: arm fastest, then n, then imp (pmm = cells 1-4).
stage1_design <- expand.grid(
  arm = names(ARMS), n = c(250L, 500L), rate = 0.25,
  mech = "MCAR", imp = c("pmm", "polr"),
  stringsAsFactors = FALSE
)
stage1_design$cell <- seq_len(nrow(stage1_design))

design <- expand.grid(
  arm = names(ARMS), n = c(250L, 500L), rate = 0.25,
  mech = "MCAR", imp = c("rf", "rspmm"),
  stringsAsFactors = FALSE
)
# seed_cell: the Stage 1 pmm cell with the same arm and n.
design$seed_cell <- vapply(seq_len(nrow(design)), function(i) {
  with(stage1_design, cell[arm == design$arm[i] & n == design$n[i] & imp == "pmm"])
}, integer(1))
design$id <- with(design, sprintf("%s_n%d_r%02d_%s_%s", arm, n,
                                  round(100 * rate), mech, imp))
design$pmm_id <- with(design, sprintf("%s_n%d_r%02d_%s_pmm", arm, n,
                                      round(100 * rate), mech))

# --- Worker functions (sim, mask, infit as in Stage 1) -------------------------
sim_pcm <- function(theta, thr) {
  n <- length(theta)
  sapply(thr, function(d) {
    m <- length(d)
    eta <- outer(theta, 0:m) - matrix(c(0, cumsum(d)), n, m + 1, byrow = TRUE)
    p <- exp(eta - apply(eta, 1, max))
    p <- p / rowSums(p)
    cp <- p %*% upper.tri(diag(m + 1), diag = TRUE)
    rowSums(stats::runif(n) > cp)
  })
}

make_complete <- function(par, n) {
  n_cat <- lengths(par$thr) + 1L
  repeat {
    d <- sim_pcm(stats::rnorm(n, par$mu, par$sd), par$thr)
    ok <- vapply(seq_len(ncol(d)), function(j) {
      all(tabulate(d[, j] + 1L, n_cat[j]) > 0L)
    }, logical(1))
    if (all(ok)) break
  }
  colnames(d) <- paste0("I", seq_len(ncol(d)))
  d
}

make_mask <- function(d, rate, mech) {
  n <- nrow(d)
  k <- ncol(d)
  mask <- matrix(FALSE, n, k)
  if (mech == "MCAR") {
    mask[, -1] <- stats::runif(n * (k - 1)) < rate
  } else {
    z <- as.numeric(scale(d[, 1]))
    a <- stats::uniroot(function(a) mean(stats::plogis(a + z)) - rate,
                        c(-20, 20))$root
    mask[, -1] <- stats::runif(n * (k - 1)) < stats::plogis(a + z)
  }
  mask
}

infit_of <- function(d) {
  fit <- .cml_fit(as.data.frame(d))
  cf <- iarm::out_infit(fit)
  list(t = as.numeric(cf$Infit), se = as.numeric(cf$Infit.se))
}

# Restscore pmm. x holds the current values of the other items. rs_k is the
# number of other items: mice must not drop any predictor, or the sum would
# not be the restscore, so the run sets eps = 0 and remove.collinear = FALSE
# and this check stops the replicate if a column is missing anyway.
mice.impute.rspmm <- function(y, ry, x, wy = NULL, rs_k, ...) {
  if (ncol(x) != rs_k) {
    stop("rspmm: expected ", rs_k, " predictor columns, got ", ncol(x))
  }
  mice::mice.impute.pmm(y, ry, x = cbind(rs = rowSums(x)), wy = wy, ...)
}

one_rep <- function(rep, seed_cell, arm, n, rate, mech, imp, m_imp, maxit, arms) {
  set.seed(1e6 * seed_cell + rep, kind = "Mersenne-Twister",
           normal.kind = "Inversion", sample.kind = "Rejection")
  par <- arms[[arm]]
  d <- make_complete(par, n)
  k <- ncol(d)
  t0 <- tryCatch(infit_of(d), error = function(e) NULL)
  if (is.null(t0)) return(NULL)

  mask <- make_mask(d, rate, mech)
  dm <- d
  dm[mask] <- NA
  keep <- rowSums(!is.na(dm)) > 0
  dm <- as.data.frame(dm[keep, , drop = FALSE])

  t_mice <- NA_real_
  t_imp <- tryCatch({
    t1 <- proc.time()[["elapsed"]]
    mids <- if (imp == "rspmm") {
      mice::mice(dm, m = m_imp, method = "rspmm", maxit = maxit,
                 printFlag = FALSE, seed = 1e6 * seed_cell + rep,
                 remove.collinear = FALSE, eps = 0, rs_k = k - 1L)
    } else {
      mice::mice(dm, m = m_imp, method = imp, maxit = maxit,
                 printFlag = FALSE, seed = 1e6 * seed_cell + rep)
    }
    t_mice <- proc.time()[["elapsed"]] - t1
    lapply(seq_len(m_imp), function(j) {
      cd <- .mi_completed_to_numeric(mice::complete(mids, j))
      tryCatch(infit_of(cd), error = function(e) NULL)
    })
  }, error = function(e) NULL)
  if (is.null(t_imp)) return(NULL)
  ok <- !vapply(t_imp, is.null, logical(1))
  if (sum(ok) < 2L) return(NULL)

  Tm <- vapply(t_imp[ok], `[[`, numeric(k), "t")
  Sm <- vapply(t_imp[ok], `[[`, numeric(k), "se")
  m_ok <- sum(ok)
  within <- rowMeans(Sm^2)
  between <- apply(Tm, 1, stats::var)
  data.frame(
    rep = rep, item = colnames(d),
    imputed_share = colMeans(mask[keep, , drop = FALSE]),
    T0 = t0$t, SE0 = t0$se,
    T1 = Tm[, 1], SE1 = Sm[, 1],
    Tbar = rowMeans(Tm),
    within = within, between = between,
    rubin_se = sqrt(within + (1 + 1 / m_ok) * between),
    m_ok = m_ok, mice_sec = t_mice,
    stringsAsFactors = FALSE
  )
}

# --- Run -------------------------------------------------------------------------
mirai::daemons(WORKERS)
on.exit(mirai::daemons(0), add = TRUE)
mirai::everywhere(
  {
    suppressMessages(pkgload::load_all(".", quiet = TRUE))
    options(rgl.useNULL = TRUE, ranger.num.threads = 1L)
  },
  sim_pcm = sim_pcm, make_complete = make_complete, make_mask = make_mask,
  infit_of = infit_of, mice.impute.rspmm = mice.impute.rspmm
)

for (i in seq_len(nrow(design))) {
  g <- design[i, ]
  f <- file.path(cell_dir, paste0(g$id, ".rds"))
  if (file.exists(f)) next
  t_start <- Sys.time()
  res <- mirai::mirai_map(
    seq_len(REPS), one_rep,
    .args = list(seed_cell = g$seed_cell, arm = g$arm, n = g$n, rate = g$rate,
                 mech = g$mech, imp = g$imp, m_imp = M_IMP, maxit = MAXIT,
                 arms = ARMS)
  )[]
  errs <- vapply(res, mirai::is_error_value, logical(1))
  n_fail <- sum(errs) + sum(vapply(res[!errs], is.null, logical(1)))
  out <- do.call(rbind, res[!errs & !vapply(res, is.null, logical(1))])
  saveRDS(list(design = g, reps = out, n_fail = n_fail,
               first_error = if (any(errs)) as.character(res[[which(errs)[1]]])),
          f)
  message(sprintf("%s  %d/%d  %s  failed %d  %.1f min  median mice %.1f s",
                  format(Sys.time(), "%H:%M"), i, nrow(design), g$id, n_fail,
                  as.numeric(difftime(Sys.time(), t_start, units = "mins")),
                  if (is.null(out)) NA else stats::median(out$mice_sec[!duplicated(out$rep)])))
}

# --- Summary ---------------------------------------------------------------------
item_stats <- function(z) {
  data.frame(
    item = z$item[1], reps = nrow(z),
    imputed_share = mean(z$imputed_share),
    shift_Tbar = mean(z$Tbar - z$T0),
    shift_Tbar_se = stats::sd(z$Tbar - z$T0) / sqrt(nrow(z)),
    sd_T0 = stats::sd(z$T0), sd_Tbar = stats::sd(z$Tbar),
    ratio_sd_Tbar_T0 = stats::sd(z$Tbar) / stats::sd(z$T0),
    cor_Tbar_T0 = stats::cor(z$Tbar, z$T0),
    cor_T1_T0 = stats::cor(z$T1, z$T0),
    rmse_Tbar = sqrt(mean((z$Tbar - z$T0)^2)),
    rubin_cal = mean(z$rubin_se) / stats::sd(z$Tbar),
    stringsAsFactors = FALSE
  )
}

# Stage 1 cells (pmm, polr) and the new cells, item 1 dropped (never imputed).
load_cell <- function(path) {
  x <- readRDS(path)
  x$reps <- x$reps[x$reps$item != "I1", ]
  x
}
new_cells <- lapply(design$id, function(id) load_cell(file.path(cell_dir, paste0(id, ".rds"))))
old_ids <- with(stage1_design, sprintf("%s_n%d_r%02d_%s_%s", arm, n,
                                       round(100 * rate), mech, imp))
old_cells <- lapply(old_ids, function(id) load_cell(file.path(stage1_dir, paste0(id, ".rds"))))

summ <- do.call(rbind, lapply(c(old_cells, new_cells), function(x) {
  r <- x$reps
  if (is.null(r) || !nrow(r)) return(NULL)
  s <- do.call(rbind, lapply(split(r, r$item), item_stats))
  cbind(x$design[rep(1, nrow(s)), c("arm", "n", "rate", "mech", "imp")],
        s, n_fail = x$n_fail,
        mice_sec = if ("mice_sec" %in% names(r)) stats::median(r$mice_sec[!duplicated(r$rep)]) else NA_real_,
        row.names = NULL)
}))

# Paired comparison with Stage 1 pmm: same replicate, same T0. Reps of the
# Stage 1 pmm cell are restricted to those present in the new cell.
paired <- do.call(rbind, lapply(seq_along(new_cells), function(i) {
  nw <- new_cells[[i]]$reps
  if (is.null(nw) || !nrow(nw)) return(NULL)
  pm <- old_cells[[match(design$pmm_id[i], old_ids)]]$reps
  mg <- merge(nw, pm, by = c("rep", "item"), suffixes = c("", "_pmm"))
  t0_maxdiff <- max(abs(mg$T0 - mg$T0_pmm))
  do.call(rbind, lapply(split(mg, mg$item), function(z) {
    dse <- (z$Tbar - z$T0)^2 - (z$Tbar_pmm - z$T0)^2
    data.frame(
      id = design$id[i], arm = design$arm[i], n = design$n[i], imp = design$imp[i],
      item = z$item[1], reps = nrow(z),
      mse_diff = mean(dse), mse_diff_se = stats::sd(dse) / sqrt(nrow(z)),
      mse_pmm = mean((z$Tbar_pmm - z$T0)^2),
      cor_diff = stats::cor(z$Tbar, z$T0) - stats::cor(z$Tbar_pmm, z$T0),
      t0_maxdiff = t0_maxdiff,
      stringsAsFactors = FALSE
    )
  }))
}))

result <- list(items = summ, paired_vs_pmm = paired, design = design)
if (SMOKE) {
  saveRDS(result, file.path(out_dir, "stage1b_smoke_summary.rds"))
} else {
  saveRDS(result, file.path(out_dir, "stage1b_summary.rds"))
  saveRDS(result, file.path(out_dir, paste0("stage1b_summary_", format(Sys.Date(), "%Y%m%d"), ".rds")))
}

# Console digest: medians over items per cell.
agg <- do.call(rbind, lapply(split(summ, list(summ$arm, summ$n, summ$imp), drop = TRUE), function(z) {
  data.frame(arm = z$arm[1], n = z$n[1], imp = z$imp[1], reps = min(z$reps),
             cor_Tbar_T0 = median(z$cor_Tbar_T0), rmse = median(z$rmse_Tbar),
             max_abs_shift = max(abs(z$shift_Tbar)),
             sd_ratio = median(z$ratio_sd_Tbar_T0), rubin_cal = median(z$rubin_cal),
             mice_sec = z$mice_sec[1])
}))
print(format(agg[order(agg$arm, agg$n, agg$imp), ], digits = 3), row.names = FALSE)
if (!is.null(paired)) {
  message("Max |T0 - T0 of Stage 1 pmm| over paired rows: ",
          signif(max(paired$t0_maxdiff), 3), " (should be ~0)")
}
message("Done.")
