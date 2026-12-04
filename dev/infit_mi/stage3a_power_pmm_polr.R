# Stage 3a of dev/infit_mi/PLAN.md: pmm vs polr, detection power of the
# pooled infit under Option C, with an oracle null. Decides the imputation
# method before the expensive Option C calibration.
#
# Why power and not calibration: under Option C the null re-imputes with the
# analyst's own method, so whatever a method does to infit (polr's shift on
# I4, I8, I9 in Stage 1) is in both the observed value and the null. Under
# MCAR both methods are then calibrated by construction. What separates them
# is how much imputation dilutes misfit, and cost (polr about 10x pmm).
#
# Oracle null: Stage 1's phq9 cells hold 500 null pooled-infit vectors per
# method and n, from the same generating parameters. Testing each misfit
# replicate against the null of its own method (Westfall-Young, as
# .bootstrap_pvalues()) gives the power C would have with the true
# parameters. Real C estimates its null from the misfitting data and will
# have somewhat less power, for both methods.
#
# Per replicate (paired): simulate phq9-parameter data with I5 misfitting,
# compute complete-data infit (T0), mask 25% MCAR (item 1 always observed),
# impute the SAME masked data with pmm and with polr (m = 5, maxit = 10, same
# mice seed), pool. Tests: T0 against the Stage 1 complete-data null
# (reference), Tbar_pmm against the pmm null, Tbar_polr against the polr null.
#
# Misfit on I5 (q5), the levels of the earlier infit studies:
#   underfit: I5 responds to a second dimension correlated rho = 0.85 with
#             the first (same mean and SD), as in Johansson (2025, 2026).
#   overfit:  I5 follows the GPCM with slope 1.6 on the first dimension
#             (phq9 calibration: infit about 0.80).
# Grid: direction x n (250, 500) = 4 cells, 500 replicates each. Paired SE of
# a power difference about 1-2 points.
#
# Decision rule, agreed with the user 2026-11-30 BEFORE the run: power = I5
# flagged in the right direction at Westfall-Young corrected p < .05. If
# polr's power is at most 3 points above pmm's in every cell, use pmm (equal
# power at a tenth of the cost). If polr is ahead by more than 3 points in
# any cell, use polr.
#
# Needs dev/infit_mi/stage1_cells/phq9_*.rds (the Stage 1 host run).
# Output: one rds per block in stage3a_cells/, then stage3a_reps.rds (local,
# .gitignore) and stage3a_summary.rds (tracked), each with a dated copy.
#
# Run from the package root. Smoke test (container, 4 workers, 4 reps):
#   MI3_SMOKE=1 LANG=C.UTF-8 LC_ALL=C.UTF-8 Rscript dev/infit_mi/stage3a_power_pmm_polr.R
# Full run on the host (10 workers, about 30-45 min):
#   MI3_WORKERS=10 LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 \
#     nohup Rscript dev/infit_mi/stage3a_power_pmm_polr.R > dev/infit_mi/stage3a_run.log 2>&1 &

SMOKE <- nzchar(Sys.getenv("MI3_SMOKE"))
WORKERS <- as.integer(Sys.getenv("MI3_WORKERS", if (SMOKE) "4" else "10"))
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
cell_dir <- file.path(out_dir, if (SMOKE) "stage3a_smoke_cells" else "stage3a_cells")
dir.create(cell_dir, recursive = TRUE, showWarnings = FALSE)

pkgload::load_all(".", quiet = TRUE)

# --- Generating parameters (the Stage 1 phq9 arm) ----------------------------
phq9_mat <- as.matrix(phq9[, 1:9])
phq9_thr <- .fit_cml_thresholds(phq9_mat)
phq9_lat <- .latent_moments(phq9_mat, phq9_thr)
PAR <- list(thr = unname(phq9_thr), mu = phq9_lat$mean, sd = phq9_lat$sd)

design <- expand.grid(direction = c("underfit", "overfit"), n = c(250L, 500L),
                      stringsAsFactors = FALSE)
design$cell <- seq_len(nrow(design))
design$id <- sprintf("phq9_n%d_%s", design$n, design$direction)

# --- Oracle nulls from Stage 1 --------------------------------------------------
# Per n: the pooled-infit null of each method (500 x 9) and the complete-data
# null (T0 from both methods' cells, independent replicates, 1000 x 9).
null_wide <- function(reps, col) {
  m <- tapply(reps[[col]], list(reps$rep, reps$item), function(x) x[1L])
  m[, paste0("I", 1:9), drop = FALSE]
}
NULLS <- lapply(c(250L, 500L), function(n) {
  r <- lapply(c("pmm", "polr"), function(imp) {
    readRDS(file.path(s1_dir, sprintf("phq9_n%d_r25_MCAR_%s.rds", n, imp)))$reps
  })
  names(r) <- c("pmm", "polr")
  t0 <- rbind(null_wide(r$pmm, "T0"), null_wide(r$polr, "T0"))
  rownames(t0) <- NULL
  list(ref = t0, pmm = null_wide(r$pmm, "Tbar"), polr = null_wide(r$polr, "Tbar"))
})
names(NULLS) <- c("n250", "n500")

# --- Worker functions -------------------------------------------------------------
# Generalised partial credit responses for one item; slope 1 is the PCM.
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

pooled_infit <- function(dm, imp, m_imp, maxit, seed, k) {
  if (imp == "polr") dm[] <- lapply(dm, factor, ordered = TRUE)
  mids <- mice::mice(dm, m = m_imp, method = imp, maxit = maxit,
                     printFlag = FALSE, seed = seed)
  t <- lapply(seq_len(m_imp), function(j) {
    tryCatch(infit_of(.mi_completed_to_numeric(mice::complete(mids, j))),
             error = function(e) NULL)
  })
  ok <- !vapply(t, is.null, logical(1))
  if (sum(ok) < 2L) stop("fewer than 2 usable imputations")
  list(Tbar = rowMeans(vapply(t[ok], identity, numeric(k))), m_ok = sum(ok))
}

one_rep <- function(rep, cell, direction, n, par, rate, mis, rho, slope,
                    m_imp, maxit) {
  seed <- 2e6 + 1e5 * cell + rep  # disjoint from Stage 1 and 2 seeds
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
  res <- lapply(c(pmm = "pmm", polr = "polr"), function(imp) {
    tryCatch(pooled_infit(dm, imp, m_imp, maxit, seed, k),
             error = function(e) NULL)
  })
  if (any(vapply(res, is.null, logical(1)))) return(NULL)
  data.frame(rep = rep, item = colnames(d), T0 = t0,
             Tbar_pmm = res$pmm$Tbar, Tbar_polr = res$polr$Tbar,
             m_ok_pmm = res$pmm$m_ok, m_ok_polr = res$polr$m_ok,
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
  pooled_infit = pooled_infit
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

# --- Tests against the oracle nulls -------------------------------------------------
items <- paste0("I", 1:9)
mis_nm <- items[MIS_ITEM]
reps <- do.call(rbind, lapply(seq_len(nrow(design)), function(i) {
  g <- design[i, ]
  fs <- file.path(cell_dir, sprintf("%s_b%02d.rds", g$id, seq_along(blocks)))
  r <- do.call(rbind, lapply(fs, function(f) readRDS(f)$reps))
  if (is.null(r)) return(NULL)
  nl <- NULLS[[paste0("n", g$n)]]
  tested <- lapply(split(r, r$rep), function(z) {
    z <- z[match(items, z$item), ]
    for (arm in c("ref", "pmm", "polr")) {
      col <- if (arm == "ref") "T0" else paste0("Tbar_", arm)
      pv <- suppressMessages(.bootstrap_pvalues(
        stats::setNames(z[[col]], items), nl[[arm]], correction = "fwer"))
      z[[paste0("p_", arm)]] <- pv$p
      z[[paste0("padj_", arm)]] <- pv$padj
    }
    z
  })
  cbind(g[rep(1, nrow(r)), c("id", "direction", "n")],
        do.call(rbind, tested), row.names = NULL)
}))
n_fail <- vapply(design$id, function(id) {
  fs <- file.path(cell_dir, sprintf("%s_b%02d.rds", id, seq_along(blocks)))
  sum(vapply(fs, function(f) readRDS(f)$n_fail, numeric(1)))
}, numeric(1))

# Power: I5 flagged in the right direction (RMitemInfit() coding: infit above
# 1 is underfit) at corrected p < ALPHA. Paired difference polr - pmm with its
# SE. Also the uncorrected power and the rate of false flags on I1-I4, I6-I9
# (any of them flagged at corrected p < ALPHA, the cascade).
hit <- function(z, arm, col) {
  p <- z[[paste0(col, "_", arm)]] < ALPHA
  t <- if (arm == "ref") z$T0 else z[[paste0("Tbar_", arm)]]
  right <- if (z$direction[1] == "underfit") t > 1 else t < 1
  p & right
}
power <- do.call(rbind, lapply(split(reps, reps$id), function(z) {
  zm <- z[z$item == mis_nm, ]
  zm <- zm[order(zm$rep), ]
  h <- sapply(c("ref", "pmm", "polr"), function(a) hit(zm, a, "padj"))
  hu <- sapply(c("ref", "pmm", "polr"), function(a) hit(zm, a, "p"))
  other <- sapply(c("ref", "pmm", "polr"), function(a) {
    tapply(z[[paste0("padj_", a)]][z$item != mis_nm] < ALPHA,
           z$rep[z$item != mis_nm], any)
  })
  diff <- h[, "polr"] - h[, "pmm"]
  data.frame(id = z$id[1], direction = z$direction[1], n = z$n[1],
             reps = nrow(zm),
             mean_T0 = mean(zm$T0), mean_Tbar_pmm = mean(zm$Tbar_pmm),
             mean_Tbar_polr = mean(zm$Tbar_polr),
             power_ref = mean(h[, "ref"]), power_pmm = mean(h[, "pmm"]),
             power_polr = mean(h[, "polr"]),
             diff_polr_pmm = mean(diff),
             diff_se = stats::sd(diff) / sqrt(length(diff)),
             power_unadj_ref = mean(hu[, "ref"]), power_unadj_pmm = mean(hu[, "pmm"]),
             power_unadj_polr = mean(hu[, "polr"]),
             other_flag_ref = mean(other[, "ref"]),
             other_flag_pmm = mean(other[, "pmm"]),
             other_flag_polr = mean(other[, "polr"]),
             stringsAsFactors = FALSE)
}))
rownames(power) <- NULL
power$n_fail <- n_fail[match(power$id, design$id)]

decision <- if (all(power$diff_polr_pmm <= MARGIN)) "pmm" else "polr"
summ <- list(power = power, decision = decision, margin = MARGIN,
             alpha = ALPHA, reps = REPS, rho = RHO, slope = SLOPE,
             mis_item = MIS_ITEM, rate = RATE, m = M_IMP)

tag <- if (SMOKE) "_smoke" else ""
saveRDS(reps, file.path(out_dir, paste0("stage3a_reps", tag, ".rds")))
saveRDS(summ, file.path(out_dir, paste0("stage3a_summary", tag, ".rds")))
if (!SMOKE) {
  d8 <- format(Sys.Date(), "%Y%m%d")
  saveRDS(reps, file.path(out_dir, paste0("stage3a_reps_", d8, ".rds")))
  saveRDS(summ, file.path(out_dir, paste0("stage3a_summary_", d8, ".rds")))
}
print(power[, c("id", "reps", "power_ref", "power_pmm", "power_polr",
                "diff_polr_pmm", "diff_se")], row.names = FALSE, digits = 3)
message("Decision rule (margin ", MARGIN, "): ", decision,
        if (SMOKE) " [smoke run, meaningless]" else "")
