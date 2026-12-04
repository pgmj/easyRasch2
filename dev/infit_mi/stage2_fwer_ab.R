# Stage 2 of dev/infit_mi/PLAN.md: familywise error of Options A and B under
# the null, against the complete-data test as reference.
#
# Per replicate (data generated exactly as in Stage 1, so the same cell and rep
# reproduce Stage 1's complete data, mask and imputations):
#   1. Simulate complete PCM / Rasch data and compute infit / outfit (T0).
#   2. Reference: the complete-data test, as RMitemInfit(p_value = TRUE) does
#      it. RMitemInfitCutoff() on the complete data (B_REF iterations), then
#      .bootstrap_pvalues() with Westfall-Young.
#   3. Delete 25% of cells (MCAR, item 1 always observed), impute with mice
#      (m = 5, maxit = 10). In each completed dataset j, compute T_j and run
#      RMitemInfitCutoff() with B_IMP iterations, as RMitemInfitCutoffMI()
#      does now (default 500 total = 100 per imputation).
#   4. Option A: the pooled statistic (mean of T_j, as RMitemInfitMI()
#      reports) against the stacked m x B_IMP simulations, rows keyed by
#      (imputation, iteration), so Step 0 does not apply here.
#   5. Option B: T_j against completed dataset j's own simulations, giving m
#      corrected p-values per item. Stored per imputation. The analysis
#      combines them (median, twice the median).
#
# Both statistics (infit and outfit) are tested from the same simulations,
# since outfit costs only one extra .bootstrap_pvalues() call. Raw and
# corrected p-values are stored for every item, so any alpha and per-item
# rejection rates can be computed afterwards.
#
# Grid (8 cells, the Stage 1 grid): arm (phq9, dich20) x n (250, 500) x
# imputation (pmm, polr), 25% MCAR. polr is included because it is the
# preferred method and Stage 1 found a shift with polr on phq9 that neither
# A nor B can model. 500 replicates per cell: Monte Carlo SE of a 5% FWER
# about 1 point.
#
# Output: one rds per block of BLOCK replicates in stage2_cells/ (restarts
# skip finished blocks), then stage2_reps.rds (all replicates, item rows,
# local only, in .gitignore) and stage2_summary.rds (FWER per cell, option and
# statistic, plus per-item uncorrected rejection rates), each with a dated copy.
#
# Run from the package root. Smoke test (container, 4 workers, 4 reps, small B):
#   MI2_SMOKE=1 LANG=C.UTF-8 LC_ALL=C.UTF-8 Rscript dev/infit_mi/stage2_fwer_ab.R
# Full run on the host (10 workers; time estimate in PLAN.md):
#   MI2_WORKERS=10 LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 \
#     nohup Rscript dev/infit_mi/stage2_fwer_ab.R > dev/infit_mi/stage2_run.log 2>&1 &

SMOKE <- nzchar(Sys.getenv("MI2_SMOKE"))
WORKERS <- as.integer(Sys.getenv("MI2_WORKERS", if (SMOKE) "4" else "10"))
REPS <- if (SMOKE) 4L else 500L
BLOCK <- if (SMOKE) 4L else 50L
B_REF <- if (SMOKE) 20L else 100L
B_IMP <- if (SMOKE) 20L else 100L
M_IMP <- 5L
MAXIT <- 10L

out_dir <- "dev/infit_mi"
cell_dir <- file.path(out_dir, if (SMOKE) "stage2_smoke_cells" else "stage2_cells")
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

# Same grid and order as Stage 1, so `cell` (and with it every seed) matches.
design <- expand.grid(
  arm = names(ARMS), n = c(250L, 500L), rate = 0.25,
  mech = "MCAR", imp = c("pmm", "polr"),
  stringsAsFactors = FALSE
)
design$cell <- seq_len(nrow(design))
design$id <- with(design, sprintf("%s_n%d_r%02d_%s_%s", arm, n,
                                  round(100 * rate), mech, imp))

# --- Worker functions (sim_pcm, make_complete, make_mask as in Stage 1) -------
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

# Observed statistics, unrounded as in RMitemInfit().
observed_fit <- function(d) {
  cf <- iarm::out_infit(.cml_fit(as.data.frame(d)))
  list(infit = as.numeric(cf$Infit), outfit = as.numeric(cf$Outfit))
}

# Simulated null for one dataset, as RMitemInfitCutoff() builds it, reshaped
# to iteration x item matrices (as RMitemInfit() does before testing).
null_mats <- function(d, B, seed) {
  cut <- suppressMessages(suppressWarnings(RMitemInfitCutoff(
    as.data.frame(d), iterations = B, parallel = FALSE, verbose = FALSE,
    seed = seed, cutoff_method = "quantile"
  )))
  r <- cut$results
  mk <- function(col) {
    tapply(r[[col]], list(r$iteration, r$Item), function(x) x[1L])[
      , colnames(d), drop = FALSE]
  }
  list(infit = mk("InfitMSQ"), outfit = mk("OutfitMSQ"), b = cut$actual_iterations)
}

wy <- function(obs, sim, items) {
  pv <- suppressMessages(.bootstrap_pvalues(stats::setNames(obs, items), sim,
                                            correction = "fwer"))
  pv[match(items, pv$name), c("p", "padj")]
}

one_rep <- function(rep, cell, arm, n, rate, mech, imp, m_imp, maxit, arms,
                    b_ref, b_imp) {
  set.seed(1e6 * cell + rep, kind = "Mersenne-Twister",
           normal.kind = "Inversion", sample.kind = "Rejection")
  par <- arms[[arm]]
  d <- make_complete(par, n)
  items <- colnames(d)
  k <- ncol(d)
  mask <- make_mask(d, rate, mech)
  # Drawn after the mask, so data and mask match Stage 1 rep for rep.
  sim_seeds <- sample.int(.Machine$integer.max, m_imp + 1L)

  t0 <- tryCatch(observed_fit(d), error = function(e) NULL)
  ref <- tryCatch(null_mats(d, b_ref, sim_seeds[1]), error = function(e) NULL)
  if (is.null(t0) || is.null(ref)) return(NULL)

  dm <- d
  dm[mask] <- NA
  keep <- rowSums(!is.na(dm)) > 0
  dm <- as.data.frame(dm[keep, , drop = FALSE])
  if (imp == "polr") dm[] <- lapply(dm, factor, ordered = TRUE)

  per_imp <- tryCatch({
    mids <- mice::mice(dm, m = m_imp, method = imp, maxit = maxit,
                       printFlag = FALSE, seed = 1e6 * cell + rep)
    lapply(seq_len(m_imp), function(j) {
      cd <- .mi_completed_to_numeric(mice::complete(mids, j))
      tryCatch(list(obs = observed_fit(cd),
                    null = null_mats(cd, b_imp, sim_seeds[j + 1L])),
               error = function(e) NULL)
    })
  }, error = function(e) NULL)
  if (is.null(per_imp)) return(NULL)
  ok <- !vapply(per_imp, is.null, logical(1))
  if (sum(ok) < 2L) return(NULL)
  per_imp <- per_imp[ok]

  out <- data.frame(rep = rep, item = items, m_ok = sum(ok),
                    b_ref = ref$b, stringsAsFactors = FALSE)
  out$b_imp_min <- min(vapply(per_imp, function(x) x$null$b, numeric(1)))
  for (st in c("infit", "outfit")) {
    Tm <- vapply(per_imp, function(x) x$obs[[st]], numeric(k))
    Tbar <- rowMeans(Tm)
    out[[paste0(st, "_T0")]] <- t0[[st]]
    out[[paste0(st, "_Tbar")]] <- Tbar

    r <- wy(t0[[st]], ref[[st]], items)
    out[[paste0(st, "_p_ref")]] <- r$p
    out[[paste0(st, "_padj_ref")]] <- r$padj

    stacked <- do.call(rbind, lapply(seq_along(per_imp), function(j) {
      s <- per_imp[[j]]$null[[st]]
      rownames(s) <- paste(j, rownames(s), sep = "_")
      s
    }))
    a <- wy(Tbar, stacked, items)
    out[[paste0(st, "_p_A")]] <- a$p
    out[[paste0(st, "_padj_A")]] <- a$padj

    for (j in seq_along(per_imp)) {
      b <- wy(Tm[, j], per_imp[[j]]$null[[st]], items)
      out[[sprintf("%s_p_B%d", st, j)]] <- b$p
      out[[sprintf("%s_padj_B%d", st, j)]] <- b$padj
    }
  }
  out
}

# --- Run -------------------------------------------------------------------------
mirai::daemons(WORKERS)
on.exit(mirai::daemons(0), add = TRUE)
mirai::everywhere(
  {
    suppressMessages(pkgload::load_all(".", quiet = TRUE))
    options(rgl.useNULL = TRUE)
  },
  sim_pcm = sim_pcm, make_complete = make_complete, make_mask = make_mask,
  observed_fit = observed_fit, null_mats = null_mats, wy = wy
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
      .args = list(cell = g$cell, arm = g$arm, n = g$n, rate = g$rate,
                   mech = g$mech, imp = g$imp, m_imp = M_IMP, maxit = MAXIT,
                   arms = ARMS, b_ref = B_REF, b_imp = B_IMP)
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

# --- Combine and summarise --------------------------------------------------------
reps <- do.call(rbind, lapply(seq_len(nrow(design)), function(i) {
  g <- design[i, ]
  fs <- file.path(cell_dir, sprintf("%s_b%02d.rds", g$id, seq_along(blocks)))
  x <- lapply(fs, readRDS)
  r <- do.call(rbind, lapply(x, `[[`, "reps"))
  if (is.null(r)) return(NULL)
  cbind(g[rep(1, nrow(r)), c("id", "arm", "n", "rate", "mech", "imp")], r,
        row.names = NULL)
}))
n_fail <- vapply(seq_len(nrow(design)), function(i) {
  fs <- file.path(cell_dir, sprintf("%s_b%02d.rds", design$id[i], seq_along(blocks)))
  sum(vapply(fs, function(f) readRDS(f)$n_fail, numeric(1)))
}, numeric(1))

# Option B combinations per item: median and twice the median of the m
# corrected p-values (twice the median capped at 1).
for (st in c("infit", "outfit")) {
  pb <- as.matrix(reps[, grep(sprintf("^%s_padj_B[0-9]+$", st), names(reps))])
  med <- apply(pb, 1, stats::median, na.rm = TRUE)
  reps[[paste0(st, "_padj_Bmed")]] <- med
  reps[[paste0(st, "_padj_B2med")]] <- pmin(1, 2 * med)
}

alpha <- 0.05
opts <- c("ref", "A", "Bmed", "B2med")
summ <- do.call(rbind, lapply(split(reps, reps$id), function(z) {
  do.call(rbind, lapply(c("infit", "outfit"), function(st) {
    do.call(rbind, lapply(opts, function(o) {
      # FWER: any item rejected in a replicate.
      any_rej <- tapply(z[[sprintf("%s_padj_%s", st, o)]] < alpha, z$rep, any)
      nr <- length(any_rej)
      fwer <- mean(any_rej, na.rm = TRUE)
      data.frame(id = z$id[1], arm = z$arm[1], n = z$n[1], imp = z$imp[1],
                 statistic = st, option = o, reps = nr, fwer = fwer,
                 fwer_mcse = sqrt(fwer * (1 - fwer) / nr),
                 stringsAsFactors = FALSE)
    }))
  }))
}))
rownames(summ) <- NULL
summ$n_fail <- n_fail[match(summ$id, design$id)]

# Per-item rejection rate of the uncorrected test (p < alpha), for the
# reference, Option A and a single imputed dataset (B1). Compares with the
# Stage 1 normal approximation (about 11% at a nominal 5%).
items <- do.call(rbind, lapply(split(reps, list(reps$id, reps$item), drop = TRUE),
                               function(z) {
  do.call(rbind, lapply(c("infit", "outfit"), function(st) {
    data.frame(id = z$id[1], item = z$item[1], statistic = st,
               reps = nrow(z),
               rej_ref = mean(z[[paste0(st, "_p_ref")]] < alpha, na.rm = TRUE),
               rej_A = mean(z[[paste0(st, "_p_A")]] < alpha, na.rm = TRUE),
               rej_B1 = mean(z[[paste0(st, "_p_B1")]] < alpha, na.rm = TRUE),
               stringsAsFactors = FALSE)
  }))
}))
rownames(items) <- NULL
summ <- list(fwer = summ, items = items, alpha = alpha, b_ref = B_REF,
             b_imp = B_IMP, m = M_IMP, reps = REPS)

tag <- if (SMOKE) "_smoke" else ""
saveRDS(reps, file.path(out_dir, paste0("stage2_reps", tag, ".rds")))
saveRDS(summ, file.path(out_dir, paste0("stage2_summary", tag, ".rds")))
if (!SMOKE) {
  d8 <- format(Sys.Date(), "%Y%m%d")
  saveRDS(reps, file.path(out_dir, paste0("stage2_reps_", d8, ".rds")))
  saveRDS(summ, file.path(out_dir, paste0("stage2_summary_", d8, ".rds")))
}
print(summ$fwer[summ$fwer$statistic == "infit",
                c("id", "option", "reps", "fwer", "fwer_mcse")], row.names = FALSE)
message("Done. ", nrow(reps), " item x replicate rows.")
