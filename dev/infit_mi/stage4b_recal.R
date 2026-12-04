# Stage 4b of dev/infit_mi/PLAN.md: recalibration check after code review
# IM2 (dev/code-review/infit-mi-option-c.md, 2026-12-04).
#
# Stage 4 passed each pipeline replicate's own seed to mice(), which calls
# set.seed() with it, so the imputation reused the random numbers that had
# drawn the simulated data. The package now draws a separate mice seed from
# the replicate's stream (impl_check.R shows the package equals Stage 4 with
# that one change, and differs from Stage 4 as it ran). Stage 4b repeats one
# Stage 4 cell with the package code itself, to check that the FWER is still
# near the nominal level.
#
# Cell: phq9, n = 250, 25% MCAR on items 2..9, pmm, m = 5, maxit = 5, 300
# outer replicates, B = 400. Complete data, mask and mids object are
# Stage 4's (same seeds, seed_cell = 1), so the observed pooled statistics
# equal Stage 4's and the only change is the null. Per outer replicate:
#   RMitemInfitCutoffMI(mids, iterations = 400, seed = <Stage 4's seed>)
#   RMitemInfitMI(mids, cutoff, output = "dataframe") for infit and outfit
# so the p-values are the ones a user gets. The complete-data reference is
# not rerun: Stage 4's reference p-values for the same replicates are read
# from stage4_reps_MCAR.rds when that file is present (host only, ignored).
#
# Output: stage4b_cells/ (one rds per block, .gitignore), stage4b_reps.rds
# (local, .gitignore), stage4b_summary.rds (tracked), dated copies (ignored).
#
# Run from the package root. Smoke test (container, 4 workers, 4 reps, B = 20):
#   MI4B_SMOKE=1 LANG=C.UTF-8 LC_ALL=C.UTF-8 Rscript dev/infit_mi/stage4b_recal.R
# Full run on the host (10 workers, roughly 1 h, from Stage 4's 98 s median
# per replicate):
#   MI4B_WORKERS=10 LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 \
#     nohup Rscript dev/infit_mi/stage4b_recal.R > dev/infit_mi/stage4b_run.log 2>&1 &

SMOKE <- nzchar(Sys.getenv("MI4B_SMOKE"))
WORKERS <- as.integer(Sys.getenv("MI4B_WORKERS", if (SMOKE) "4" else "10"))
REPS <- if (SMOKE) 4L else as.integer(Sys.getenv("MI4B_REPS", "300"))
BLOCK <- if (SMOKE) 4L else 10L
B_C <- if (SMOKE) 20L else 400L
M_IMP <- 5L
MAXIT <- 5L
RATE <- 0.25
ALPHA <- 0.05
SEED_CELL <- 1L # Stage 4's phq9_n250_r25_MCAR_pmm
ID <- "phq9_n250_r25_MCAR_pmm"

out_dir <- "dev/infit_mi"
cell_dir <- file.path(out_dir, if (SMOKE) "stage4b_smoke_cells" else "stage4b_cells")
dir.create(cell_dir, recursive = TRUE, showWarnings = FALSE)

pkgload::load_all(".", quiet = TRUE)

# --- Data generation and observed statistics, from stage4_optionC.R ---------------
src <- readLines(file.path(out_dir, "stage4_optionC.R"))
grab <- function(from, to) {
  s <- grep(from, src)
  e <- grep(to, src) - 1L
  stopifnot(length(s) == 1L, length(e) == 1L, e > s)
  eval(parse(text = src[s:e]), envir = globalenv())
}
grab("^sim_pcm <- function", "^make_complete <- function")
grab("^make_complete <- function", "^make_mask <- function")
grab("^make_mask <- function", "^fit_stats <- function")
grab("^fit_stats <- function", "^# Pooled infit and outfit over")
grab("^pooled_stats <- function", "^# --- Option C null")

phq9_mat <- as.matrix(phq9[, 1:9])
phq9_thr <- .fit_cml_thresholds(phq9_mat)
phq9_lat <- .latent_moments(phq9_mat, phq9_thr)
PAR <- list(thr = unname(phq9_thr), mu = phq9_lat$mean, sd = phq9_lat$sd)

one_rep <- function(rep, seed_cell, n, rate, m_imp, maxit, par, b_c) {
  # Steps up to the imputation are Stage 4's, in the same RNG order.
  set.seed(1e6 * seed_cell + rep, kind = "Mersenne-Twister",
           normal.kind = "Inversion", sample.kind = "Rejection")
  d <- make_complete(par, n)
  k <- ncol(d)
  items <- colnames(d)
  t0 <- tryCatch(fit_stats(d), error = function(e) NULL)
  if (is.null(t0)) return(NULL)
  mask <- make_mask(d, rate, "MCAR")
  dm <- d
  dm[mask] <- NA
  dm <- as.data.frame(dm[rowSums(!is.na(dm)) > 0, , drop = FALSE])
  mids <- tryCatch(mice::mice(dm, m = m_imp, method = "pmm", maxit = maxit,
                              printFlag = FALSE, seed = 1e6 * seed_cell + rep),
                   error = function(e) NULL)
  if (is.null(mids)) return(NULL)
  obs <- pooled_stats(mids, k)
  if (is.null(obs)) return(NULL)

  # The package, as a user calls it. Seed as Stage 4's pipeline_null().
  t1 <- proc.time()[["elapsed"]]
  cut <- tryCatch(suppressMessages(suppressWarnings(RMitemInfitCutoffMI(
    mids, iterations = b_c, parallel = FALSE,
    seed = 5e6 + 1e5 * seed_cell + rep))), error = function(e) NULL)
  t_c <- proc.time()[["elapsed"]] - t1
  if (is.null(cut) || cut$actual_iterations < 10L) return(NULL)

  res <- data.frame(rep = rep, item = items, T0 = t0$infit, O0 = t0$outfit,
                    Tbar = obs$infit, Obar = obs$outfit, m_ok = obs$m_ok,
                    b_c = cut$actual_iterations, sec_c = t_c,
                    stringsAsFactors = FALSE)
  for (st in c("infit", "outfit")) {
    tab <- suppressMessages(suppressWarnings(RMitemInfitMI(
      mids, cutoff = cut, output = "dataframe", statistic = st)))
    i <- match(items, tab$Item)
    nm <- if (st == "infit") "Infit" else "Outfit"
    res[[paste0("msq_pkg_", st)]] <- tab[[paste0(nm, "_MSQ")]][i]
    res[[paste0("p_C_", st)]] <- tab[[paste0("p_", st)]][i]
    res[[paste0("padj_C_", st)]] <- tab[[paste0("padj_", st)]][i]
  }
  list(res = res, failures = cut$failures)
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
  fit_stats = fit_stats, pooled_stats = pooled_stats
)

blocks <- split(seq_len(REPS), ceiling(seq_len(REPS) / BLOCK))
for (b in seq_along(blocks)) {
  f <- file.path(cell_dir, sprintf("%s_b%03d.rds", ID, b))
  if (file.exists(f)) next
  t_start <- Sys.time()
  res <- mirai::mirai_map(
    blocks[[b]], one_rep,
    .args = list(seed_cell = SEED_CELL, n = 250L, rate = RATE, m_imp = M_IMP,
                 maxit = MAXIT, par = PAR, b_c = B_C)
  )[]
  errs <- vapply(res, mirai::is_error_value, logical(1))
  nul <- vapply(res, is.null, logical(1))
  good <- res[!errs & !nul]
  saveRDS(list(reps = do.call(rbind, lapply(good, `[[`, "res")),
               failures = do.call(rbind, lapply(good, `[[`, "failures")),
               n_fail = sum(errs | nul),
               first_error = if (any(errs)) as.character(res[[which(errs)[1]]])),
          f)
  message(sprintf("%s  block %d/%d  failed %d  %.1f min",
                  format(Sys.time(), "%H:%M"), b, length(blocks), sum(errs | nul),
                  as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
}

# --- Summary ---------------------------------------------------------------------
x <- lapply(file.path(cell_dir, sprintf("%s_b%03d.rds", ID, seq_along(blocks))),
            readRDS)
reps <- do.call(rbind, lapply(x, `[[`, "reps"))
failures <- colSums(do.call(rbind, lapply(x, `[[`, "failures")))
n_fail <- sum(vapply(x, `[[`, numeric(1), "n_fail"))

# The package's pooled MSQ must equal the observed statistic computed here.
msq_check <- max(abs(c(reps$msq_pkg_infit - reps$Tbar,
                       reps$msq_pkg_outfit - reps$Obar)))

fwer_row <- function(r, test, padj_col) {
  any_rej <- tapply(r[[padj_col]] < ALPHA, r$rep, any)
  data.frame(test = test, reps = length(any_rej), fwer = mean(any_rej),
             fwer_mcse = sqrt(mean(any_rej) * (1 - mean(any_rej)) /
                                length(any_rej)))
}

# Stage 4, same replicates: Option C as it ran, and the complete-data reference.
s4_file <- file.path(out_dir, "stage4_reps_MCAR.rds")
s4 <- NULL
pair_msg <- "Stage 4 reps file not found, no paired comparison"
if (!SMOKE && file.exists(s4_file)) {
  s4 <- readRDS(s4_file)
  s4 <- s4[s4$id == ID & s4$rep %in% reps$rep, ]
  mg <- merge(reps[, c("rep", "item", "Tbar")], s4[, c("rep", "item", "Tbar")],
              by = c("rep", "item"))
  pair_msg <- sprintf("%d of %d replicates paired, max |Tbar - Stage 4 Tbar| = %.2g",
                      length(unique(mg$rep)), length(unique(reps$rep)),
                      max(abs(mg$Tbar.x - mg$Tbar.y)))
}

fwer <- do.call(rbind, lapply(c("infit", "outfit"), function(st) {
  rows <- fwer_row(reps, "C_package", paste0("padj_C_", st))
  if (!is.null(s4)) {
    rows <- rbind(rows,
                  fwer_row(s4, "C_stage4", paste0("padj_C_", st)),
                  fwer_row(s4, "ref_stage4", paste0("padj_ref_", st)))
  }
  cbind(statistic = st, rows)
}))

items <- do.call(rbind, lapply(split(reps, reps$item), function(z) {
  data.frame(item = z$item[1], reps = nrow(z),
             rej_C_infit = mean(z$p_C_infit < ALPHA),
             rej_C_outfit = mean(z$p_C_outfit < ALPHA))
}))
rownames(items) <- NULL

# Agreement of the per-item p-values with Stage 4's (same data, new null).
p_agree <- NULL
if (!is.null(s4)) {
  mg <- merge(reps[, c("rep", "item", "p_C_infit", "p_C_outfit")],
              s4[, c("rep", "item", "p_C_infit", "p_C_outfit")],
              by = c("rep", "item"), suffixes = c("_pkg", "_s4"))
  p_agree <- data.frame(
    statistic = c("infit", "outfit"),
    cor = c(stats::cor(mg$p_C_infit_pkg, mg$p_C_infit_s4),
            stats::cor(mg$p_C_outfit_pkg, mg$p_C_outfit_s4)),
    mean_abs_diff = c(mean(abs(mg$p_C_infit_pkg - mg$p_C_infit_s4)),
                      mean(abs(mg$p_C_outfit_pkg - mg$p_C_outfit_s4))))
}

summ <- list(fwer = fwer, items = items, p_agree = p_agree,
             cost = data.frame(reps = length(unique(reps$rep)),
                               b_c_min = min(reps$b_c), b_c_mean = mean(reps$b_c),
                               sec_c_median = stats::median(reps$sec_c[!duplicated(reps$rep)]),
                               n_fail = n_fail),
             failures = failures, msq_check = msq_check, pairing = pair_msg,
             id = ID, alpha = ALPHA, b_c = B_C, m = M_IMP, maxit = MAXIT,
             rate = RATE, reps = REPS,
             package_version = as.character(utils::packageVersion("easyRasch2")),
             session = utils::sessionInfo())

tag <- if (SMOKE) "_smoke" else ""
saveRDS(reps, file.path(out_dir, paste0("stage4b_reps", tag, ".rds")))
saveRDS(summ, file.path(out_dir, paste0("stage4b_summary", tag, ".rds")))
if (!SMOKE) {
  d8 <- format(Sys.Date(), "%Y%m%d")
  saveRDS(reps, file.path(out_dir, paste0("stage4b_reps_", d8, ".rds")))
  saveRDS(summ, file.path(out_dir, paste0("stage4b_summary_", d8, ".rds")))
}
print(fwer, row.names = FALSE, digits = 3)
print(summ$cost, row.names = FALSE, digits = 3)
if (!is.null(p_agree)) print(p_agree, row.names = FALSE, digits = 3)
message("Pooled MSQ, package vs script: max diff ", format(msq_check, digits = 3))
message("Pairing with Stage 4: ", pair_msg)
if (SMOKE) message("[smoke run: B = ", B_C, ", numbers are meaningless]")
