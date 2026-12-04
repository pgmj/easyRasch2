# Stage 3c of dev/infit_mi/PLAN.md: random-forest imputation under misfit,
# and a descriptive comparison of all four imputation methods (pmm, polr, rf,
# rspmm) on the same replicates. No decision rule (user, 2026-12-02): the
# point is how the methods compare in signal, noise and power, not a verdict.
#
# Design: Stage 3a's cells, seeds and misfit (phq9 parameters, I5 misfitting,
# 25% MCAR on items 2..9, m = 5, maxit = 10). Only the rf imputation is run
# here (mice "rf", ranger, the mice default of 10 trees, one thread per
# worker). pmm and polr come from stage3a_reps.rds, rspmm from
# stage3b_reps.rds, all paired rep for rep (the script stops if T0 differs).
#
# Oracle nulls (500 pooled-infit vectors each, same generating parameters):
# pmm and polr from stage1_cells/, rf and rspmm from stage1b_cells/. The
# complete-data reference null is Stage 1's T0, as in Stage 3a. All tests are
# recomputed here with .bootstrap_pvalues() (Westfall-Young), so every method
# is scored the same way.
#
# What is compared, per cell and method, for the misfitting item I5:
#   signal     mean(Tbar) - 1, and retention = (mean Tbar - 1) / (mean T0 - 1),
#              the share of the complete-data misfit that survives imputation
#              (bootstrap SE over replicates)
#   noise      sd(Tbar) across replicates, sd(Tbar - T0) (what imputation
#              adds on top of sampling), cor(T0, Tbar)
#   null       sd and 2.5 / 97.5% quantiles of the null I5 distribution
#   separation (mean Tbar - mean null) / sd(null), a rough z for the item
#   power      corrected and uncorrected, binomial SE, and the paired
#              difference against pmm with its SE
#   cascade    any of the other eight items flagged at corrected p < .05
#   cost       median mice time per run
# Long tables of I5 under misfit and under the null are saved for plots.
#
# Needs: stage1_cells/phq9_*.rds, stage1b_cells/phq9_*.rds, stage3a_reps.rds,
# stage3b_reps.rds (all from host runs).
# Output: stage3c_cells/ (one rds per block), stage3c_reps.rds (local,
# .gitignore), stage3c_summary.rds (tracked), dated copies (ignored).
#
# Run from the package root. Smoke test (container, 4 workers, 4 reps):
#   MI3C_SMOKE=1 LANG=C.UTF-8 LC_ALL=C.UTF-8 Rscript dev/infit_mi/stage3c_power_rf.R
# Full run on the host (10 workers):
#   MI3C_WORKERS=10 LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 \
#     nohup Rscript dev/infit_mi/stage3c_power_rf.R > dev/infit_mi/stage3c_run.log 2>&1 &

SMOKE <- nzchar(Sys.getenv("MI3C_SMOKE"))
WORKERS <- as.integer(Sys.getenv("MI3C_WORKERS", if (SMOKE) "4" else "10"))
REPS <- if (SMOKE) 4L else 500L
BLOCK <- if (SMOKE) 4L else 50L
M_IMP <- 5L
MAXIT <- 10L
RATE <- 0.25
MIS_ITEM <- 5L
RHO <- 0.85
SLOPE <- 1.6
ALPHA <- 0.05
N_BOOT <- 2000L

out_dir <- "dev/infit_mi"
s1_dir <- file.path(out_dir, "stage1_cells")
s1b_dir <- file.path(out_dir, "stage1b_cells")
cell_dir <- file.path(out_dir, if (SMOKE) "stage3c_smoke_cells" else "stage3c_cells")
dir.create(cell_dir, recursive = TRUE, showWarnings = FALSE)

pkgload::load_all(".", quiet = TRUE)

# --- Generating parameters (as Stage 3a) --------------------------------------
phq9_mat <- as.matrix(phq9[, 1:9])
phq9_thr <- .fit_cml_thresholds(phq9_mat)
phq9_lat <- .latent_moments(phq9_mat, phq9_thr)
PAR <- list(thr = unname(phq9_thr), mu = phq9_lat$mean, sd = phq9_lat$sd)

design <- expand.grid(direction = c("underfit", "overfit"), n = c(250L, 500L),
                      stringsAsFactors = FALSE)
design$cell <- seq_len(nrow(design))
design$id <- sprintf("phq9_n%d_%s", design$n, design$direction)

METHODS <- c("pmm", "polr", "rf", "rspmm")
ARMS <- c("ref", METHODS)

# --- Oracle nulls ------------------------------------------------------------------
items <- paste0("I", 1:9)
mis_nm <- items[MIS_ITEM]
null_wide <- function(reps, col) {
  m <- tapply(reps[[col]], list(reps$rep, reps$item), function(x) x[1L])
  m[, items, drop = FALSE]
}
read_cell <- function(dir, n, imp) {
  readRDS(file.path(dir, sprintf("phq9_n%d_r25_MCAR_%s.rds", n, imp)))$reps
}
NULLS <- lapply(c(250L, 500L), function(n) {
  r <- list(pmm = read_cell(s1_dir, n, "pmm"), polr = read_cell(s1_dir, n, "polr"),
            rf = read_cell(s1b_dir, n, "rf"), rspmm = read_cell(s1b_dir, n, "rspmm"))
  t0 <- rbind(null_wide(r$pmm, "T0"), null_wide(r$polr, "T0"))
  rownames(t0) <- NULL
  c(list(ref = t0), lapply(r, null_wide, col = "Tbar"))
})
names(NULLS) <- c("n250", "n500")
stopifnot(all(vapply(NULLS, function(x) all(vapply(x[METHODS], nrow, integer(1)) == 500L),
                     logical(1))))

# Earlier stages, same replicates.
S3A <- readRDS(file.path(out_dir, "stage3a_reps.rds"))[, c("id", "rep", "item", "T0",
                                                          "Tbar_pmm", "Tbar_polr")]
S3B <- readRDS(file.path(out_dir, "stage3b_reps.rds"))[, c("id", "rep", "item", "T0",
                                                          "Tbar_rspmm")]
names(S3A)[names(S3A) == "T0"] <- "T0_3a"
names(S3B)[names(S3B) == "T0"] <- "T0_3b"

# --- Worker functions (data generation identical to Stage 3a) ----------------------
sim_item <- function(theta, d, a = 1) {
  n <- length(theta)
  m <- length(d)
  eta <- a * (outer(theta, 0:m) - matrix(c(0, cumsum(d)), n, m + 1, byrow = TRUE))
  p <- exp(eta - apply(eta, 1, max))
  p <- p / rowSums(p)
  cp <- p %*% upper.tri(diag(m + 1), diag = TRUE)
  rowSums(stats::runif(n) > cp)
}

make_misfit <- function(par, n, direction, mis, rho, slope) {
  n_cat <- lengths(par$thr) + 1L
  repeat {
    th1 <- stats::rnorm(n, par$mu, par$sd)
    th2 <- par$mu + rho * (th1 - par$mu) +
      sqrt(1 - rho^2) * stats::rnorm(n, 0, par$sd)
    d <- sapply(seq_along(par$thr), function(j) {
      if (j != mis) return(sim_item(th1, par$thr[[j]]))
      if (direction == "underfit") sim_item(th2, par$thr[[j]])
      else sim_item(th1, par$thr[[j]], slope)
    })
    ok <- vapply(seq_len(ncol(d)), function(j) {
      all(tabulate(d[, j] + 1L, n_cat[j]) > 0L)
    }, logical(1))
    if (all(ok)) break
  }
  colnames(d) <- paste0("I", seq_len(ncol(d)))
  d
}

infit_of <- function(d) {
  as.numeric(iarm::out_infit(.cml_fit(as.data.frame(d)))$Infit)
}

one_rep <- function(rep, cell, direction, n, par, rate, mis, rho, slope,
                    m_imp, maxit) {
  seed <- 2e6 + 1e5 * cell + rep  # the Stage 3a seed
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  d <- make_misfit(par, n, direction, mis, rho, slope)
  k <- ncol(d)
  mask <- matrix(FALSE, n, k)
  mask[, -1] <- stats::runif(n * (k - 1)) < rate
  t0 <- tryCatch(infit_of(d), error = function(e) NULL)
  if (is.null(t0)) return(NULL)
  dm <- d
  dm[mask] <- NA
  dm <- as.data.frame(dm[rowSums(!is.na(dm)) > 0, , drop = FALSE])
  t1 <- proc.time()[["elapsed"]]
  mids <- tryCatch(
    mice::mice(dm, m = m_imp, method = "rf", maxit = maxit,
               printFlag = FALSE, seed = seed),
    error = function(e) NULL)
  if (is.null(mids)) return(NULL)
  t_mice <- proc.time()[["elapsed"]] - t1
  t <- lapply(seq_len(m_imp), function(j) {
    tryCatch(infit_of(.mi_completed_to_numeric(mice::complete(mids, j))),
             error = function(e) NULL)
  })
  ok <- !vapply(t, is.null, logical(1))
  if (sum(ok) < 2L) return(NULL)
  data.frame(rep = rep, item = colnames(d), T0 = t0,
             Tbar_rf = rowMeans(vapply(t[ok], identity, numeric(k))),
             m_ok_rf = sum(ok), mice_sec = t_mice,
             stringsAsFactors = FALSE)
}

# --- Run -------------------------------------------------------------------------
mirai::daemons(WORKERS)
on.exit(mirai::daemons(0), add = TRUE)
mirai::everywhere(
  {
    suppressMessages(pkgload::load_all(".", quiet = TRUE))
    options(rgl.useNULL = TRUE, ranger.num.threads = 1L)
  },
  sim_item = sim_item, make_misfit = make_misfit, infit_of = infit_of
)

blocks <- split(seq_len(REPS), ceiling(seq_len(REPS) / BLOCK))
for (i in seq_len(nrow(design))) {
  g <- design[i, ]
  for (b in seq_along(blocks)) {
    f <- file.path(cell_dir, sprintf("%s_b%02d.rds", g$id, b))
    if (file.exists(f)) next
    t_start <- Sys.time()
    res <- mirai::mirai_map(
      blocks[[b]], one_rep,
      .args = list(cell = g$cell, direction = g$direction, n = g$n, par = PAR,
                   rate = RATE, mis = MIS_ITEM, rho = RHO, slope = SLOPE,
                   m_imp = M_IMP, maxit = MAXIT)
    )[]
    errs <- vapply(res, mirai::is_error_value, logical(1))
    nul <- vapply(res, is.null, logical(1))
    saveRDS(list(design = g, reps = do.call(rbind, res[!errs & !nul]),
                 n_fail = sum(errs | nul),
                 first_error = if (any(errs)) as.character(res[[which(errs)[1]]])),
            f)
    message(sprintf("%s  cell %d/%d %s  block %d/%d  failed %d  %.1f min",
                    format(Sys.time(), "%H:%M"), i, nrow(design), g$id, b,
                    length(blocks), sum(errs | nul),
                    as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  }
}

# --- Pair all four methods and test against the oracle nulls -----------------------
reps <- do.call(rbind, lapply(seq_len(nrow(design)), function(i) {
  g <- design[i, ]
  fs <- file.path(cell_dir, sprintf("%s_b%02d.rds", g$id, seq_along(blocks)))
  r <- do.call(rbind, lapply(fs, function(f) readRDS(f)$reps))
  if (is.null(r)) return(NULL)
  r$id <- g$id
  r <- merge(r, S3A, by = c("id", "rep", "item"))
  r <- merge(r, S3B, by = c("id", "rep", "item"))
  nl <- NULLS[[paste0("n", g$n)]]
  tested <- lapply(split(r, r$rep), function(z) {
    z <- z[match(items, z$item), ]
    for (arm in ARMS) {
      col <- if (arm == "ref") "T0" else paste0("Tbar_", arm)
      pv <- suppressMessages(.bootstrap_pvalues(
        stats::setNames(z[[col]], items), nl[[arm]], correction = "fwer"))
      z[[paste0("p_", arm)]] <- pv$p
      z[[paste0("padj_", arm)]] <- pv$padj
    }
    z
  })
  cbind(g[rep(1, nrow(r)), c("direction", "n")],
        do.call(rbind, tested), row.names = NULL)
}))
t0_maxdiff <- max(abs(c(reps$T0 - reps$T0_3a, reps$T0 - reps$T0_3b)))
if (t0_maxdiff > 1e-6) {
  stop("T0 differs from Stage 3a/3b by ", signif(t0_maxdiff, 3),
       ": the replicates are not paired")
}
n_fail <- vapply(design$id, function(id) {
  fs <- file.path(cell_dir, sprintf("%s_b%02d.rds", id, seq_along(blocks)))
  sum(vapply(fs, function(f) readRDS(f)$n_fail, numeric(1)))
}, numeric(1))

# --- Descriptive comparison --------------------------------------------------------
hit <- function(z, arm, col) {
  p <- z[[paste0(col, "_", arm)]] < ALPHA
  t <- if (arm == "ref") z$T0 else z[[paste0("Tbar_", arm)]]
  right <- if (z$direction[1] == "underfit") t > 1 else t < 1
  p & right
}
set.seed(20261202)
compare <- do.call(rbind, lapply(split(reps, reps$id), function(z) {
  zm <- z[z$item == mis_nm, ]
  zm <- zm[order(zm$rep), ]
  nl <- NULLS[[paste0("n", zm$n[1])]]
  h_pmm <- hit(zm, "pmm", "padj")
  boot_idx <- replicate(N_BOOT, sample.int(nrow(zm), replace = TRUE))
  do.call(rbind, lapply(ARMS, function(a) {
    t <- if (a == "ref") zm$T0 else zm[[paste0("Tbar_", a)]]
    h <- hit(zm, a, "padj")
    hu <- hit(zm, a, "p")
    other <- tapply(z[[paste0("padj_", a)]][z$item != mis_nm] < ALPHA,
                    z$rep[z$item != mis_nm], any)
    retention <- (mean(t) - 1) / (mean(zm$T0) - 1)
    retention_boot <- apply(boot_idx, 2, function(b) {
      (mean(t[b]) - 1) / (mean(zm$T0[b]) - 1)
    })
    null_i5 <- nl[[a]][, mis_nm]
    d <- h - h_pmm
    data.frame(
      id = zm$id[1], direction = zm$direction[1], n = zm$n[1], method = a,
      reps = nrow(zm),
      mean_I5 = mean(t), signal = mean(t) - 1,
      retention = retention, retention_se = stats::sd(retention_boot),
      sd_I5 = stats::sd(t),
      sd_imp_noise = if (a == "ref") 0 else stats::sd(t - zm$T0),
      cor_T0 = if (a == "ref") 1 else stats::cor(t, zm$T0),
      null_mean = mean(null_i5), null_sd = stats::sd(null_i5),
      null_q025 = unname(stats::quantile(null_i5, 0.025)),
      null_q975 = unname(stats::quantile(null_i5, 0.975)),
      separation = (mean(t) - mean(null_i5)) / stats::sd(null_i5),
      power = mean(h), power_se = sqrt(mean(h) * (1 - mean(h)) / length(h)),
      power_unadj = mean(hu),
      diff_vs_pmm = if (a == "pmm") 0 else mean(d),
      diff_vs_pmm_se = if (a == "pmm") 0 else stats::sd(d) / sqrt(length(d)),
      other_flag = mean(other),
      median_mice_sec = if (a == "rf") stats::median(zm$mice_sec) else NA_real_,
      stringsAsFactors = FALSE)
  }))
}))
rownames(compare) <- NULL
compare$n_fail_rf <- n_fail[match(compare$id, design$id)]

# Long tables for plots: I5 under misfit (per rep and method) and under the null.
i5_misfit <- do.call(rbind, lapply(ARMS, function(a) {
  zm <- reps[reps$item == mis_nm, ]
  data.frame(id = zm$id, direction = zm$direction, n = zm$n, rep = zm$rep,
             method = a, T0 = zm$T0,
             infit = if (a == "ref") zm$T0 else zm[[paste0("Tbar_", a)]],
             padj = zm[[paste0("padj_", a)]], stringsAsFactors = FALSE)
}))
i5_null <- do.call(rbind, lapply(names(NULLS), function(nn) {
  do.call(rbind, lapply(ARMS, function(a) {
    data.frame(n = as.integer(sub("n", "", nn)), method = a,
               infit = NULLS[[nn]][[a]][, mis_nm], stringsAsFactors = FALSE)
  }))
}))

summ <- list(compare = compare, i5_misfit = i5_misfit, i5_null = i5_null,
             alpha = ALPHA, reps = REPS, rho = RHO, slope = SLOPE,
             mis_item = MIS_ITEM, rate = RATE, m = M_IMP, n_boot = N_BOOT,
             t0_maxdiff = t0_maxdiff)

tag <- if (SMOKE) "_smoke" else ""
saveRDS(reps, file.path(out_dir, paste0("stage3c_reps", tag, ".rds")))
saveRDS(summ, file.path(out_dir, paste0("stage3c_summary", tag, ".rds")))
if (!SMOKE) {
  d8 <- format(Sys.Date(), "%Y%m%d")
  saveRDS(reps, file.path(out_dir, paste0("stage3c_reps_", d8, ".rds")))
  saveRDS(summ, file.path(out_dir, paste0("stage3c_summary_", d8, ".rds")))
}
print(compare[, c("id", "method", "reps", "mean_I5", "retention", "sd_I5",
                  "sd_imp_noise", "null_sd", "separation", "power",
                  "diff_vs_pmm", "diff_vs_pmm_se", "other_flag")],
      row.names = FALSE, digits = 3)
message("Paired with Stage 3a/3b: max |T0 diff| = ", signif(t0_maxdiff, 3))
if (SMOKE) message("[smoke run: numbers are meaningless]")
