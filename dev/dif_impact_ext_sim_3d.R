# Step 3d of RMdifImpact (Study 3 of the rasch_book chapter dif-impact.qmd,
# 2026-12-11): per-item impacts and the projected impact with the SEs of the package.
#
# The first run (dif_impact_ext_sim.R) checked the projected impact with an
# SE from the delta method on the estimated shifts, and step 3b
# (dif_impact_ext_sim_3b.R) the per-item impacts with the ratio SE
# |impact_j / dif_hat_j| x SE(dif_hat_j). RMdifImpact() now computes the
# per-item SE from per-person influence values (the model that keeps item j
# common in place of the pooled model) and the projection SE by the delta
# method on all split-model parameters. This step reruns those outputs with
# the package itself: every estimate and SE comes from the package's
# internal .dimp_estimate(), the code RMdifImpact() runs, with the step 3
# target population (means and SDs given, so they carry no estimation
# error).
#
# Per replication: DIF data as in steps 3, 3b and 3c (sim_twin(), true DIF
# items), .dimp_estimate() without a cut and with the target population.
# Rows (context.quantity, as in step 3):
#   sample.impact_<est>            impact on Delta in the sample
#   sample.item_<item>_impact_<est>  per-item impacts (two-item cells)
#   projection.impact_<est>        projected impact
#   projection.bias_in_se_<est>    projected impact / SE of Delta in a study
#                                  of the target size (SE: projection SE /
#                                  that SE, as in step 3)
# Targets: ext_truth() of step 3 (population values at the sample design
# and in the target population, at the true parameters).
#
# Seeds: one L'Ecuyer-CMRG stream per replication, derived from
# 20261150 + cell, so the results do not depend on the worker count.
#
# Run from the package root. Smoke test (container, 4 workers):
#   DIF_3D_SMOKE=1 LANG=C.UTF-8 LC_ALL=C.UTF-8 Rscript dev/dif_impact_ext_sim_3d.R
# Full run on the host (about 1 h on 10 workers; restarts skip finished
# cells, one file per cell in ext3d_results_cells/):
#   DIF_3D_WORKERS=10 LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 \
#     nohup Rscript dev/dif_impact_ext_sim_3d.R > dev/dif_impact_ext_sim/run_3d.log 2>&1 &
# DIF_3D_REPS sets the replications (default 500).
# Results: dev/dif_impact_ext_sim/ext3d_results.rds (+ dated copy): cells,
# truths and per-cell summaries (summarise_ext() of step 3), no
# per-replication rows (those are in the cell files, not tracked).

# Package internals: dev/dif_impact_theory.R (sourced directly or via the
# step 2 or 3 script) runs pkgload::load_all(export_all = TRUE).
source("dev/dif_impact_ext_sim.R")  # ext_truth(), sim_twin(), TARGET, ...

TARGET_PKG <- list(n = TARGET$n, mean = TARGET$mu, sd = TARGET$sd)

rep_3d <- function(cell, rep_id) {
  sc <- make_scale(cell$type, cell$k)
  si <- scenario_items(sc$loc, cell$scenario, cell$position, cell$cut)
  dif <- stats::setNames(cell$d * si$sign, names(sc$thr)[si$j])
  tw <- sim_twin(sc$thr, dif, cell$n_ref, cell$n_focal, mu_focal = cell$mu2)
  X <- tw$X_dif
  storage.mode(X) <- "integer"
  items <- sort(si$j)
  e <- .dimp_estimate(X, tw$g == "focal", items, NULL, "sum", TARGET_PKG)
  est <- c("wle", "latent", "sum")
  pj <- e$projection
  rows <- list(
    data.frame(context = "sample", quantity = paste0("impact_", est),
               estimate = unname(e$impact[est]),
               se = unname(e$se_impact[est])),
    data.frame(context = "projection",
               quantity = c(paste0("impact_", est), paste0("bias_in_se_", est)),
               estimate = c(unname(pj$impact[est]),
                            unname(pj$impact[est] / pj$se_target[est])),
               se = c(unname(pj$se[est]),
                      unname(pj$se[est] / pj$se_target[est]))))
  for (q in seq_along(e$item_rows)) {
    ir <- e$item_rows[[q]]
    rows[[length(rows) + 1L]] <- data.frame(
      context = "sample",
      quantity = paste0("item_", names(sc$thr)[items[q]], "_impact_", est),
      estimate = unname(ir$impact[est]), se = unname(ir$se[est]))
  }
  out <- do.call(rbind, rows)
  out$lo <- NA_real_
  out$hi <- NA_real_
  cbind(rep = rep_id, out)
}

run_cell_3d <- function(cell, reps, seed, workers) {
  tr <- ext_truth(cell)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  streams <- vector("list", reps)
  s <- .Random.seed
  for (r in seq_len(reps)) {
    s <- parallel::nextRNGStream(s)
    streams[[r]] <- s
  }
  out <- parallel::mclapply(seq_len(reps), function(r) {
    assign(".Random.seed", streams[[r]], envir = globalenv())
    n_warn <- 0L
    tryCatch({
      x <- withCallingHandlers(rep_3d(cell, r), warning = function(w) {
        n_warn <<- n_warn + 1L
        invokeRestart("muffleWarning")
      })
      cbind(x, warnings = n_warn)
    }, error = function(e) list(error = conditionMessage(e), rep = r))
  }, mc.cores = workers, mc.preschedule = FALSE)
  err <- vapply(out, function(x) is.list(x) && !is.data.frame(x), TRUE)
  list(cell = cell, truth = tr,
       estimates = do.call(rbind, out[!err]),
       errors = if (any(err)) vapply(out[err], `[[`, "", "error") else character(0))
}

if (sys.nframe() == 0L) {
  smoke <- identical(Sys.getenv("DIF_3D_SMOKE"), "1")
  workers <- as.integer(Sys.getenv("DIF_3D_WORKERS", "4"))
  reps <- as.integer(Sys.getenv("DIF_3D_REPS", "500"))
  cells <- grid_scenarios()
  if (smoke) {
    pick <- (cells$k == 5 & cells$scenario == "one" & cells$position == "near_cut" &
               cells$d == 0.5 & cells$n_focal == 200) |
      (cells$scenario == "two_opposite" & cells$d == 0.8 & cells$n_focal == 500) |
      (cells$scenario == "two_same" & cells$position == "central" &
         cells$d == 0.5 & cells$n_focal == 250)
    cells <- cells[pick, ]
    reps <- 8L
  }
  rownames(cells) <- NULL
  ext_dir <- "dev/dif_impact_ext_sim"
  stem <- if (smoke) "ext3d_smoke" else "ext3d_results"
  cell_dir <- file.path(ext_dir, paste0(stem, "_cells"))
  dir.create(cell_dir, showWarnings = FALSE, recursive = TRUE)
  t0 <- Sys.time()
  results <- vector("list", nrow(cells))
  for (i in seq_len(nrow(cells))) {
    f_cell <- file.path(cell_dir, sprintf("cell_%02d.rds", i))
    if (file.exists(f_cell)) {
      results[[i]] <- readRDS(f_cell)
      message(sprintf("cell %d/%d read from %s", i, nrow(cells), f_cell))
      next
    }
    res <- run_cell_3d(as.list(cells[i, ]), reps, seed = 20261150L + i,
                       workers = workers)
    res$summary <- if (!is.null(res$estimates)) summarise_ext(res) else NULL
    saveRDS(res, f_cell)
    results[[i]] <- res
    message(sprintf("cell %d/%d done (%s), errors: %d", i, nrow(cells),
                    format(Sys.time() - t0, digits = 3), length(res$errors)))
    if (length(res$errors)) print(utils::head(unique(res$errors)))
  }
  slim <- lapply(results, function(r) {
    list(cell = r$cell, truth = r$truth, summary = r$summary,
         n_errors = length(r$errors),
         reps_warn = if (!is.null(r$estimates)) {
           mean(tapply(r$estimates$warnings, r$estimates$rep, max) > 0)
         } else NA_real_)
  })
  out <- list(results = slim, cells = cells, reps = reps, workers = workers,
              target = TARGET, run_time = Sys.time() - t0, date = Sys.Date(),
              package_version = as.character(utils::packageVersion("easyRasch2")),
              session = utils::sessionInfo())
  saveRDS(out, file.path(ext_dir, paste0(stem, ".rds")))
  saveRDS(out, file.path(ext_dir, sprintf("%s_%s.rds", stem,
                                          format(Sys.Date(), "%Y-%m-%d"))))
  message("Done in ", format(out$run_time))
}
