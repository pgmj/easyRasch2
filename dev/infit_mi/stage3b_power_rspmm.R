# Stage 3b of dev/infit_mi/PLAN.md: restscore pmm (rspmm) vs pmm, detection
# power of the pooled infit with an oracle null. Stage 1b found that rspmm
# adds less spread than pmm under the null (sd(Tbar)/sd(T0) 1.11-1.15 vs
# 1.20-1.24) with no shift, but runs under the null only. A narrower null
# helps only if the misfit survives imputation, and an imputation model built
# on the Rasch restscore could dilute misfit. The underfit arm (I5 on a second
# dimension) is the case the restscore cannot see.
#
# Design: Stage 3a exactly, with rspmm added. Same seeds, cells and misfit
# (phq9 parameters, I5 misfitting, 25% MCAR on items 2..9, m = 5, maxit = 10),
# so each replicate's complete data, T0, mask and mice seed are identical to
# Stage 3a. Only the rspmm imputation is new. pmm's pooled infit is read from
# stage3a_reps.rds and paired rep for rep (the T0 match is checked).
#
# Oracle nulls: pmm from stage1_cells/phq9_*_pmm.rds, rspmm from
# stage1b_cells/phq9_*_rspmm.rds (500 null pooled-infit vectors each, same
# generating parameters), complete-data reference as in Stage 3a. Tests are
# Westfall-Young via .bootstrap_pvalues(), as in Stage 3a.
#
# Decision rule, PROPOSED 2026-12-02, to be confirmed by the user before the
# host run: power = I5 flagged in the right direction at corrected p < .05.
# Adopt rspmm only if it beats pmm by more than 3 points in at least one cell
# AND is no more than 3 points behind in any cell. Otherwise keep pmm. The
# margin leans towards pmm because rspmm means exporting a custom mice method.
#
# Needs: stage1_cells/phq9_*_pmm.rds, stage1b_cells/phq9_*_rspmm.rds,
# stage3a_reps.rds (all from host runs).
# Output: stage3b_cells/ (one rds per block), stage3b_reps.rds (local,
# .gitignore), stage3b_summary.rds (tracked), dated copies (ignored).
#
# Run from the package root. Smoke test (container, 4 workers, 4 reps):
#   MI3B_SMOKE=1 LANG=C.UTF-8 LC_ALL=C.UTF-8 Rscript dev/infit_mi/stage3b_power_rspmm.R
# Full run on the host (10 workers):
#   MI3B_WORKERS=10 LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 \
#     nohup Rscript dev/infit_mi/stage3b_power_rspmm.R > dev/infit_mi/stage3b_run.log 2>&1 &

SMOKE <- nzchar(Sys.getenv("MI3B_SMOKE"))
WORKERS <- as.integer(Sys.getenv("MI3B_WORKERS", if (SMOKE) "4" else "10"))
REPS <- if (SMOKE) 4L else 500L
BLOCK <- if (SMOKE) 4L else 50L
M_IMP <- 5L
MAXIT <- 10L
RATE <- 0.25
MIS_ITEM <- 5L
RHO <- 0.85
SLOPE <- 1.6
ALPHA <- 0.05
MARGIN <- 0.03

out_dir <- "dev/infit_mi"
s1_dir <- file.path(out_dir, "stage1_cells")
s1b_dir <- file.path(out_dir, "stage1b_cells")
cell_dir <- file.path(out_dir, if (SMOKE) "stage3b_smoke_cells" else "stage3b_cells")
dir.create(cell_dir, recursive = TRUE, showWarnings = FALSE)

pkgload::load_all(".", quiet = TRUE)

# --- Generating parameters (as Stage 3a) --------------------------------------
phq9_mat <- as.matrix(phq9[, 1:9])
phq9_thr <- .fit_cml_thresholds(phq9_mat)
phq9_lat <- .latent_moments(phq9_mat, phq9_thr)
PAR <- list(thr = unname(phq9_thr), mu = phq9_lat$mean, sd = phq9_lat$sd)

# Same order as Stage 3a, so cell numbers (and seeds) match.
design <- expand.grid(direction = c("underfit", "overfit"), n = c(250L, 500L),
                      stringsAsFactors = FALSE)
design$cell <- seq_len(nrow(design))
design$id <- sprintf("phq9_n%d_%s", design$n, design$direction)

# --- Oracle nulls ------------------------------------------------------------------
items <- paste0("I", 1:9)
null_wide <- function(reps, col) {
  m <- tapply(reps[[col]], list(reps$rep, reps$item), function(x) x[1L])
  m[, items, drop = FALSE]
}
NULLS <- lapply(c(250L, 500L), function(n) {
  pmm <- readRDS(file.path(s1_dir, sprintf("phq9_n%d_r25_MCAR_pmm.rds", n)))$reps
  polr <- readRDS(file.path(s1_dir, sprintf("phq9_n%d_r25_MCAR_polr.rds", n)))$reps
  rs <- readRDS(file.path(s1b_dir, sprintf("phq9_n%d_r25_MCAR_rspmm.rds", n)))$reps
  t0 <- rbind(null_wide(pmm, "T0"), null_wide(polr, "T0"))
  rownames(t0) <- NULL
  list(ref = t0, pmm = null_wide(pmm, "Tbar"), rspmm = null_wide(rs, "Tbar"))
})
names(NULLS) <- c("n250", "n500")
stopifnot(all(vapply(NULLS, function(x) nrow(x$rspmm), integer(1)) == 500L))

S3A <- readRDS(file.path(out_dir, "stage3a_reps.rds"))
S3A <- S3A[, c("id", "rep", "item", "T0", "Tbar_pmm")]
names(S3A)[names(S3A) == "T0"] <- "T0_3a"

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

# Restscore pmm, as in Stage 1b.
mice.impute.rspmm <- function(y, ry, x, wy = NULL, rs_k, ...) {
  if (ncol(x) != rs_k) {
    stop("rspmm: expected ", rs_k, " predictor columns, got ", ncol(x))
  }
  mice::mice.impute.pmm(y, ry, x = cbind(rs = rowSums(x)), wy = wy, ...)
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
    mice::mice(dm, m = m_imp, method = "rspmm", maxit = maxit,
               printFlag = FALSE, seed = seed,
               remove.collinear = FALSE, eps = 0, rs_k = k - 1L),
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
             Tbar_rspmm = rowMeans(vapply(t[ok], identity, numeric(k))),
             m_ok_rspmm = sum(ok), mice_sec = t_mice,
             stringsAsFactors = FALSE)
}

# --- Run -------------------------------------------------------------------------
mirai::daemons(WORKERS)
on.exit(mirai::daemons(0), add = TRUE)
mirai::everywhere(
  {
    suppressMessages(pkgload::load_all(".", quiet = TRUE))
    options(rgl.useNULL = TRUE)
  },
  sim_item = sim_item, make_misfit = make_misfit, infit_of = infit_of,
  mice.impute.rspmm = mice.impute.rspmm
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

# --- Pair with Stage 3a and test against the oracle nulls --------------------------
mis_nm <- items[MIS_ITEM]
reps <- do.call(rbind, lapply(seq_len(nrow(design)), function(i) {
  g <- design[i, ]
  fs <- file.path(cell_dir, sprintf("%s_b%02d.rds", g$id, seq_along(blocks)))
  r <- do.call(rbind, lapply(fs, function(f) readRDS(f)$reps))
  if (is.null(r)) return(NULL)
  r$id <- g$id
  r <- merge(r, S3A, by = c("id", "rep", "item"))
  nl <- NULLS[[paste0("n", g$n)]]
  tested <- lapply(split(r, r$rep), function(z) {
    z <- z[match(items, z$item), ]
    for (arm in c("ref", "pmm", "rspmm")) {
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
t0_maxdiff <- max(abs(reps$T0 - reps$T0_3a))
if (t0_maxdiff > 1e-6) {
  stop("T0 differs from Stage 3a by ", signif(t0_maxdiff, 3),
       ": the replicates are not paired")
}
n_fail <- vapply(design$id, function(id) {
  fs <- file.path(cell_dir, sprintf("%s_b%02d.rds", id, seq_along(blocks)))
  sum(vapply(fs, function(f) readRDS(f)$n_fail, numeric(1)))
}, numeric(1))

# Power as in Stage 3a: I5 flagged in the right direction at corrected
# p < ALPHA. Paired difference rspmm - pmm with its SE, uncorrected power, and
# the rate of any false flag among the other eight items (the cascade).
hit <- function(z, arm, col) {
  p <- z[[paste0(col, "_", arm)]] < ALPHA
  t <- if (arm == "ref") z$T0 else z[[paste0("Tbar_", arm)]]
  right <- if (z$direction[1] == "underfit") t > 1 else t < 1
  p & right
}
arms <- c("ref", "pmm", "rspmm")
power <- do.call(rbind, lapply(split(reps, reps$id), function(z) {
  zm <- z[z$item == mis_nm, ]
  zm <- zm[order(zm$rep), ]
  h <- sapply(arms, function(a) hit(zm, a, "padj"))
  hu <- sapply(arms, function(a) hit(zm, a, "p"))
  other <- sapply(arms, function(a) {
    tapply(z[[paste0("padj_", a)]][z$item != mis_nm] < ALPHA,
           z$rep[z$item != mis_nm], any)
  })
  diff <- h[, "rspmm"] - h[, "pmm"]
  data.frame(id = z$id[1], direction = z$direction[1], n = z$n[1],
             reps = nrow(zm),
             mean_T0 = mean(zm$T0), mean_Tbar_pmm = mean(zm$Tbar_pmm),
             mean_Tbar_rspmm = mean(zm$Tbar_rspmm),
             null_sd_pmm = stats::sd(NULLS[[paste0("n", z$n[1])]]$pmm[, mis_nm]),
             null_sd_rspmm = stats::sd(NULLS[[paste0("n", z$n[1])]]$rspmm[, mis_nm]),
             power_ref = mean(h[, "ref"]), power_pmm = mean(h[, "pmm"]),
             power_rspmm = mean(h[, "rspmm"]),
             diff_rspmm_pmm = mean(diff),
             diff_se = stats::sd(diff) / sqrt(length(diff)),
             power_unadj_ref = mean(hu[, "ref"]), power_unadj_pmm = mean(hu[, "pmm"]),
             power_unadj_rspmm = mean(hu[, "rspmm"]),
             other_flag_ref = mean(other[, "ref"]),
             other_flag_pmm = mean(other[, "pmm"]),
             other_flag_rspmm = mean(other[, "rspmm"]),
             median_mice_sec = stats::median(zm$mice_sec),
             stringsAsFactors = FALSE)
}))
rownames(power) <- NULL
power$n_fail <- n_fail[match(power$id, design$id)]

decision <- if (any(power$diff_rspmm_pmm > MARGIN) &&
                all(power$diff_rspmm_pmm >= -MARGIN)) "rspmm" else "pmm"
summ <- list(power = power, decision = decision, margin = MARGIN,
             alpha = ALPHA, reps = REPS, rho = RHO, slope = SLOPE,
             mis_item = MIS_ITEM, rate = RATE, m = M_IMP,
             t0_maxdiff = t0_maxdiff)

tag <- if (SMOKE) "_smoke" else ""
saveRDS(reps, file.path(out_dir, paste0("stage3b_reps", tag, ".rds")))
saveRDS(summ, file.path(out_dir, paste0("stage3b_summary", tag, ".rds")))
if (!SMOKE) {
  d8 <- format(Sys.Date(), "%Y%m%d")
  saveRDS(reps, file.path(out_dir, paste0("stage3b_reps_", d8, ".rds")))
  saveRDS(summ, file.path(out_dir, paste0("stage3b_summary_", d8, ".rds")))
}
print(power[, c("id", "reps", "mean_Tbar_pmm", "mean_Tbar_rspmm", "power_ref",
                "power_pmm", "power_rspmm", "diff_rspmm_pmm", "diff_se",
                "other_flag_pmm", "other_flag_rspmm")],
      row.names = FALSE, digits = 3)
message("Paired with Stage 3a: max |T0 diff| = ", signif(t0_maxdiff, 3))
message("Decision rule (margin ", MARGIN, "): ", decision,
        if (SMOKE) " [smoke run, meaningless]" else "")
