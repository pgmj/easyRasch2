# Stage 4 of dev/infit_mi/PLAN.md: Option C calibration. The null of the
# pooled infit is built by repeating the whole pipeline: simulate from the
# fitted model, re-apply the missingness pattern of the mids object, re-impute
# with the analyst's mice settings, and pool. pmm only (Stage 3 chose it).
#
# Per outer replicate (the model holds):
#   1. Complete data and mask as Stage 1 (same seeds for MCAR, so the complete
#      data and T0 equal Stage 1's and Stage 2's). Imputation with pmm and
#      maxit = 5 (the mice default, user 2026-12-02, to halve the cost), so
#      the pooled infit differs from Stage 1, which used maxit = 10.
#   2. Option C null, B = 400 pipeline replicates (pipeline_null()):
#      pick one completed dataset at random, take its CML thresholds and WLE
#      locations (.wle_theta_pool(), as RMitemInfitCutoff()), simulate n
#      respondents by resampling the locations, check every category is
#      present (as RMitemInfitCutoff()), set the cells in mids$where to NA,
#      re-impute with the mids settings (method, predictorMatrix,
#      visitSequence, blocks, post, m, maxit = iterations), pool infit and
#      outfit over the m imputations.
#   3. Westfall-Young p-values of the observed pooled infit against that null
#      (.bootstrap_pvalues(), as RMitemInfit()).
#   4. Reference: the complete-data test on the data before deletion,
#      RMitemInfitCutoff() with 400 iterations, so both use the same B.
# The null values are unrounded (RMitemInfitCutoff() rounds to 3 decimals).
#
# Grid per run (user, 2026-12-02, "row 4" of the cost table): phq9 (9 items,
# 4 categories) at n = 250 and 500, dich20 (20 dichotomous) at n = 250, 300
# outer replicates, 25% missing on items 2..k, m = 5, maxit = 5. dich20 at
# n = 500 alone was 58% of the cost (mice grows with the square of the number
# of items). MI4_ALL_CELLS=1 adds it back. MI4_REPS overrides 300.
# MI4_MECH = MCAR (default, the first run) or MAR (missingness depends on the
# always-observed item 1, as make_mask() in Stage 1). Under MAR the fixed
# missingness pattern no longer carries the link between who is missing and
# their values, which is what that run tests. MAR cells use new seeds.
#
# Saved per outer replicate: p and corrected p per item for infit and outfit
# (Option C and reference), the observed statistics, the number of usable
# pipeline replicates, and the null matrices themselves (4 decimals) in the
# cell files, so FWER at smaller B can be recomputed from subsets.
#
# Output: stage4_cells/ (one rds per block, .gitignore), stage4_reps_<mech>.rds
# (local, .gitignore), stage4_summary_<mech>.rds (tracked), dated copies
# (ignored).
#
# Run from the package root. Smoke test (container, 4 workers, 4 reps, B = 20):
#   MI4_SMOKE=1 LANG=C.UTF-8 LC_ALL=C.UTF-8 Rscript dev/infit_mi/stage4_optionC.R
# Full MCAR run on the host (10 workers, roughly 5 h):
#   MI4_WORKERS=10 MI4_MECH=MCAR LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 \
#     nohup Rscript dev/infit_mi/stage4_optionC.R > dev/infit_mi/stage4_MCAR_run.log 2>&1 &

SMOKE <- nzchar(Sys.getenv("MI4_SMOKE"))
WORKERS <- as.integer(Sys.getenv("MI4_WORKERS", if (SMOKE) "4" else "10"))
MECH <- toupper(Sys.getenv("MI4_MECH", "MCAR"))
stopifnot(MECH %in% c("MCAR", "MAR"))
ALL_CELLS <- nzchar(Sys.getenv("MI4_ALL_CELLS"))
REPS <- if (SMOKE) 4L else as.integer(Sys.getenv("MI4_REPS", "300"))
BLOCK <- if (SMOKE) 4L else 10L
B_C <- if (SMOKE) 20L else 400L   # Option C pipeline replicates
B_REF <- if (SMOKE) 20L else 400L # complete-data reference
B_SUB <- c(100L, 200L)            # FWER also recomputed from the first B rows
M_IMP <- 5L
MAXIT <- 5L
RATE <- 0.25
ALPHA <- 0.05

out_dir <- "dev/infit_mi"
cell_dir <- file.path(out_dir, if (SMOKE) "stage4_smoke_cells" else "stage4_cells")
s1_dir <- file.path(out_dir, "stage1_cells")
dir.create(cell_dir, recursive = TRUE, showWarnings = FALSE)

pkgload::load_all(".", quiet = TRUE)

# --- Generating parameters (as Stage 1) ----------------------------------------
phq9_mat <- as.matrix(phq9[, 1:9])
phq9_thr <- .fit_cml_thresholds(phq9_mat)
phq9_lat <- .latent_moments(phq9_mat, phq9_thr)
ARMS <- list(
  phq9 = list(thr = unname(phq9_thr), mu = phq9_lat$mean, sd = phq9_lat$sd),
  dich20 = list(thr = as.list(seq(-2, 2, length.out = 20)), mu = 0, sd = 1)
)

design <- expand.grid(arm = names(ARMS), n = c(250L, 500L), rate = RATE,
                      mech = MECH, stringsAsFactors = FALSE)
# MCAR: the Stage 1 pmm cell numbers (1-4), so data, mask and imputation are
# Stage 1's. MAR: cells 9-12, unused by Stages 1-3.
design$seed_cell <- seq_len(nrow(design)) + if (MECH == "MCAR") 0L else 8L
design$id <- with(design, sprintf("%s_n%d_r%02d_%s_pmm", arm, n,
                                  round(100 * rate), mech))
if (!ALL_CELLS) design <- design[!(design$arm == "dich20" & design$n == 500L), ]

# --- Data generation (identical to Stage 1) -------------------------------------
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

fit_stats <- function(d) {
  cf <- iarm::out_infit(.cml_fit(as.data.frame(d)))
  list(infit = as.numeric(cf$Infit), outfit = as.numeric(cf$Outfit))
}

# Pooled infit and outfit over the completed datasets of a mids object.
pooled_stats <- function(mids, k) {
  r <- lapply(seq_len(mids$m), function(j) {
    tryCatch(fit_stats(.mi_completed_to_numeric(mice::complete(mids, j))),
             error = function(e) NULL)
  })
  ok <- !vapply(r, is.null, logical(1))
  if (sum(ok) < 2L) return(NULL)
  list(infit = rowMeans(vapply(r[ok], `[[`, numeric(k), "infit")),
       outfit = rowMeans(vapply(r[ok], `[[`, numeric(k), "outfit")),
       m_ok = sum(ok))
}

# --- Option C null -----------------------------------------------------------------
# Written to need only the mids object, as a package version would.
pipeline_null <- function(mids, B, seed) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  where <- mids$where
  items <- colnames(where)
  n <- nrow(where)
  k <- length(items)
  m <- mids$m
  pools <- lapply(seq_len(m), function(j) {
    tryCatch(.wle_theta_pool(as.matrix(
      .mi_completed_to_numeric(mice::complete(mids, j)))),
      error = function(e) NULL)
  })
  usable <- which(!vapply(pools, is.null, logical(1)))
  if (!length(usable)) stop("no completed dataset gave a generating model")
  n_cat <- lengths(pools[[usable[1]]]$thr_list) + 1L
  dich <- all(n_cat == 2L)
  fac <- vapply(mids$data, is.factor, logical(1))
  seeds <- sample.int(.Machine$integer.max, B)
  infit <- outfit <- matrix(NA_real_, B, k, dimnames = list(NULL, items))
  fail <- character(B)
  for (b in seq_len(B)) {
    set.seed(seeds[b], kind = "Mersenne-Twister", normal.kind = "Inversion",
             sample.kind = "Rejection")
    pool <- pools[[usable[sample.int(length(usable), 1L)]]]
    th <- sample(pool$thetas, n, replace = TRUE)
    sim <- if (dich) {
      psychotools::rrm(theta = th, beta = unlist(pool$thr_list))$data
    } else {
      sim_partial_score(pool$thr_list, th)
    }
    sim <- as.matrix(sim)
    colnames(sim) <- items
    valid <- if (dich) all(colSums(sim) >= 8L) else {
      all(vapply(seq_len(k), function(j) all(tabulate(sim[, j] + 1L, n_cat[j]) > 0L),
                 logical(1)))
    }
    if (!valid) { fail[b] <- "validation"; next }
    sim[where] <- NA
    sim <- as.data.frame(sim)
    for (j in which(fac)) {
      sim[[j]] <- factor(sim[[j]], levels = levels(mids$data[[j]]),
                         ordered = is.ordered(mids$data[[j]]))
    }
    mb <- tryCatch(
      mice::mice(sim, m = m, method = mids$method,
                 predictorMatrix = mids$predictorMatrix,
                 visitSequence = mids$visitSequence, blocks = mids$blocks,
                 post = mids$post, maxit = mids$iteration,
                 printFlag = FALSE, seed = seeds[b]),
      error = function(e) NULL)
    if (is.null(mb)) { fail[b] <- "mice"; next }
    ps <- pooled_stats(mb, k)
    if (is.null(ps)) { fail[b] <- "fit"; next }
    infit[b, ] <- ps$infit
    outfit[b, ] <- ps$outfit
  }
  keep <- fail == ""
  list(infit = infit[keep, , drop = FALSE], outfit = outfit[keep, , drop = FALSE],
       b_ok = sum(keep), fail = table(fail[!keep]))
}

# Complete-data reference null, as RMitemInfit() builds it.
reference_null <- function(d, B, seed) {
  cut <- suppressMessages(suppressWarnings(RMitemInfitCutoff(
    as.data.frame(d), iterations = B, parallel = FALSE, verbose = FALSE,
    seed = seed, cutoff_method = "quantile")))
  r <- cut$results
  mk <- function(col) {
    tapply(r[[col]], list(r$iteration, r$Item), function(x) x[1L])[
      , colnames(d), drop = FALSE]
  }
  list(infit = mk("InfitMSQ"), outfit = mk("OutfitMSQ"), b_ok = cut$actual_iterations)
}

wy <- function(obs, sim) {
  pv <- suppressMessages(.bootstrap_pvalues(obs, sim, correction = "fwer"))
  pv[match(names(obs), pv$name), c("p", "padj")]
}

one_rep <- function(rep, seed_cell, arm, n, rate, mech, m_imp, maxit, arms,
                    b_c, b_ref) {
  # Steps up to the imputation are Stage 1's, in the same RNG order.
  set.seed(1e6 * seed_cell + rep, kind = "Mersenne-Twister",
           normal.kind = "Inversion", sample.kind = "Rejection")
  d <- make_complete(arms[[arm]], n)
  k <- ncol(d)
  items <- colnames(d)
  t0 <- tryCatch(fit_stats(d), error = function(e) NULL)
  if (is.null(t0)) return(NULL)
  mask <- make_mask(d, rate, mech)
  dm <- d
  dm[mask] <- NA
  dm <- as.data.frame(dm[rowSums(!is.na(dm)) > 0, , drop = FALSE])
  mids <- tryCatch(mice::mice(dm, m = m_imp, method = "pmm", maxit = maxit,
                              printFlag = FALSE, seed = 1e6 * seed_cell + rep),
                   error = function(e) NULL)
  if (is.null(mids)) return(NULL)
  obs <- pooled_stats(mids, k)
  if (is.null(obs)) return(NULL)

  t1 <- proc.time()[["elapsed"]]
  nullC <- tryCatch(pipeline_null(mids, b_c, 5e6 + 1e5 * seed_cell + rep),
                    error = function(e) NULL)
  t_c <- proc.time()[["elapsed"]] - t1
  if (is.null(nullC) || nullC$b_ok < 10L) return(NULL)
  t1 <- proc.time()[["elapsed"]]
  nullR <- tryCatch(reference_null(d, b_ref, 6e6 + 1e5 * seed_cell + rep),
                    error = function(e) NULL)
  t_r <- proc.time()[["elapsed"]] - t1
  if (is.null(nullR)) return(NULL)

  res <- data.frame(rep = rep, item = items, T0 = t0$infit, O0 = t0$outfit,
                    Tbar = obs$infit, Obar = obs$outfit, m_ok = obs$m_ok,
                    b_c = nullC$b_ok, b_ref = nullR$b_ok,
                    sec_c = t_c, sec_ref = t_r, stringsAsFactors = FALSE)
  for (st in c("infit", "outfit")) {
    o_imp <- stats::setNames(if (st == "infit") obs$infit else obs$outfit, items)
    o_ref <- stats::setNames(t0[[st]], items)
    pc <- wy(o_imp, nullC[[st]])
    pr <- wy(o_ref, nullR[[st]])
    res[[paste0("p_C_", st)]] <- pc$p
    res[[paste0("padj_C_", st)]] <- pc$padj
    res[[paste0("p_ref_", st)]] <- pr$p
    res[[paste0("padj_ref_", st)]] <- pr$padj
  }
  list(res = res,
       null_C = lapply(nullC[c("infit", "outfit")], round, 4),
       null_ref = lapply(nullR[c("infit", "outfit")], round, 4),
       fail_C = nullC$fail)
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
  fit_stats = fit_stats, pooled_stats = pooled_stats,
  pipeline_null = pipeline_null, reference_null = reference_null, wy = wy
)

blocks <- split(seq_len(REPS), ceiling(seq_len(REPS) / BLOCK))
for (i in seq_len(nrow(design))) {
  g <- design[i, ]
  for (b in seq_along(blocks)) {
    f <- file.path(cell_dir, sprintf("%s_b%03d.rds", g$id, b))
    if (file.exists(f)) next
    t_start <- Sys.time()
    res <- mirai::mirai_map(
      blocks[[b]], one_rep,
      .args = list(seed_cell = g$seed_cell, arm = g$arm, n = g$n, rate = g$rate,
                   mech = g$mech, m_imp = M_IMP, maxit = MAXIT, arms = ARMS,
                   b_c = B_C, b_ref = B_REF)
    )[]
    errs <- vapply(res, mirai::is_error_value, logical(1))
    nul <- vapply(res, is.null, logical(1))
    good <- res[!errs & !nul]
    saveRDS(list(design = g,
                 reps = do.call(rbind, lapply(good, `[[`, "res")),
                 nulls = lapply(good, function(x) x[c("null_C", "null_ref")]),
                 fail_C = lapply(good, `[[`, "fail_C"),
                 n_fail = sum(errs | nul),
                 first_error = if (any(errs)) as.character(res[[which(errs)[1]]])),
            f)
    message(sprintf("%s  cell %d/%d %s  block %d/%d  failed %d  %.1f min",
                    format(Sys.time(), "%H:%M"), i, nrow(design), g$id, b,
                    length(blocks), sum(errs | nul),
                    as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  }
}

# --- Summary ---------------------------------------------------------------------
cells <- lapply(design$id, function(id) {
  fs <- file.path(cell_dir, sprintf("%s_b%03d.rds", id, seq_along(blocks)))
  x <- lapply(fs, readRDS)
  list(reps = do.call(rbind, lapply(x, `[[`, "reps")),
       nulls = do.call(c, lapply(x, `[[`, "nulls")),
       n_fail = sum(vapply(x, `[[`, numeric(1), "n_fail")))
})
names(cells) <- design$id

reps <- do.call(rbind, lapply(names(cells), function(id) {
  r <- cells[[id]]$reps
  if (is.null(r)) return(NULL)
  cbind(design[design$id == id, c("id", "arm", "n", "mech")][rep(1, nrow(r)), ],
        r, row.names = NULL)
}))

# Pairing check with Stage 1 (MCAR only): same complete data, so T0 must
# match. Tbar differs (maxit 5 here, 10 in Stage 1).
pair_msg <- "not checked (MAR cells have no Stage 1 counterpart)"
if (MECH == "MCAR") {
  dmax <- max(vapply(design$id, function(id) {
    s1 <- readRDS(file.path(s1_dir, paste0(id, ".rds")))$reps
    r <- reps[reps$id == id, ]
    mg <- merge(r[, c("rep", "item", "T0")], s1[, c("rep", "item", "T0")],
                by = c("rep", "item"))
    max(abs(mg$T0.x - mg$T0.y))
  }, numeric(1)))
  pair_msg <- sprintf("max |T0 - Stage 1 T0| = %.2g", dmax)
}

fwer_rows <- function(r, arm_lab, padj_col, b_lab) {
  any_rej <- tapply(r[[padj_col]] < ALPHA, r$rep, any)
  data.frame(test = arm_lab, B = b_lab, reps = length(any_rej),
             fwer = mean(any_rej),
             fwer_mcse = sqrt(mean(any_rej) * (1 - mean(any_rej)) / length(any_rej)))
}

# FWER at the first B_SUB rows of each stored null, both tests.
sub_fwer <- function(id, st, bsub) {
  x <- cells[[id]]
  r <- x$reps
  hits <- vapply(seq_along(x$nulls), function(q) {
    rr <- r[r$rep == unique(r$rep)[q], ]
    if (!nrow(rr)) return(c(NA, NA))
    obsC <- stats::setNames(if (st == "infit") rr$Tbar else rr$Obar, rr$item)
    obsR <- stats::setNames(if (st == "infit") rr$T0 else rr$O0, rr$item)
    nC <- x$nulls[[q]]$null_C[[st]]
    nR <- x$nulls[[q]]$null_ref[[st]]
    c(any(wy(obsC, nC[seq_len(min(bsub, nrow(nC))), , drop = FALSE])$padj < ALPHA),
      any(wy(obsR, nR[seq_len(min(bsub, nrow(nR))), , drop = FALSE])$padj < ALPHA))
  }, logical(2))
  data.frame(test = c("C", "ref"), B = bsub, reps = ncol(hits),
             fwer = rowMeans(hits), fwer_mcse = sqrt(rowMeans(hits) *
                                                       (1 - rowMeans(hits)) / ncol(hits)))
}

fwer <- do.call(rbind, lapply(design$id, function(id) {
  r <- reps[reps$id == id, ]
  if (!nrow(r)) return(NULL)
  do.call(rbind, lapply(c("infit", "outfit"), function(st) {
    full <- rbind(fwer_rows(r, "C", paste0("padj_C_", st), B_C),
                  fwer_rows(r, "ref", paste0("padj_ref_", st), B_REF))
    subs <- if (SMOKE) NULL else do.call(rbind, lapply(B_SUB, function(bs) sub_fwer(id, st, bs)))
    cbind(id = id, statistic = st, rbind(full, subs))
  }))
}))
fwer <- merge(design[, c("id", "arm", "n", "mech")], fwer, by = "id")

items <- do.call(rbind, lapply(split(reps, list(reps$id, reps$item), drop = TRUE),
                               function(z) {
  data.frame(id = z$id[1], item = z$item[1], reps = nrow(z),
             rej_C_infit = mean(z$p_C_infit < ALPHA),
             rej_ref_infit = mean(z$p_ref_infit < ALPHA),
             rej_C_outfit = mean(z$p_C_outfit < ALPHA),
             rej_ref_outfit = mean(z$p_ref_outfit < ALPHA),
             stringsAsFactors = FALSE)
}))
rownames(items) <- NULL

cost <- do.call(rbind, lapply(split(reps, reps$id), function(z) {
  z <- z[!duplicated(z$rep), ]
  data.frame(id = z$id[1], reps = nrow(z), b_c_min = min(z$b_c),
             b_c_mean = mean(z$b_c), sec_c_median = stats::median(z$sec_c),
             sec_ref_median = stats::median(z$sec_ref),
             n_fail = cells[[z$id[1]]]$n_fail)
}))

summ <- list(fwer = fwer, items = items, cost = cost, design = design,
             alpha = ALPHA, b_c = B_C, b_ref = B_REF, b_sub = B_SUB, m = M_IMP,
             maxit = MAXIT, rate = RATE, reps = REPS, mech = MECH,
             pairing = pair_msg, session = utils::sessionInfo())

tag <- paste0("_", MECH, if (SMOKE) "_smoke" else "")
saveRDS(reps, file.path(out_dir, paste0("stage4_reps", tag, ".rds")))
saveRDS(summ, file.path(out_dir, paste0("stage4_summary", tag, ".rds")))
if (!SMOKE) {
  d8 <- format(Sys.Date(), "%Y%m%d")
  saveRDS(reps, file.path(out_dir, paste0("stage4_reps", tag, "_", d8, ".rds")))
  saveRDS(summ, file.path(out_dir, paste0("stage4_summary", tag, "_", d8, ".rds")))
}
print(fwer[fwer$statistic == "infit", c("id", "test", "B", "reps", "fwer", "fwer_mcse")],
      row.names = FALSE, digits = 3)
print(cost, row.names = FALSE, digits = 3)
message("Pairing with Stage 1: ", pair_msg)
if (SMOKE) message("[smoke run: B = ", B_C, ", numbers are meaningless]")
