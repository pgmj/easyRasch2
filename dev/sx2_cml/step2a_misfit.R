## Step 2a of dev/sx2_cml/PLAN.md: choice of collapsing rule on the
## dichotomous misfit cells of sx2_comparison_v2.
##
## The datasets are the v2 datasets, regenerated from the v2 seeds
## (set.seed(1e6 * v2 cell index + rep), default generators, which are the ones
## pinned below), so the results here can be paired with the cached v2 infit
## and mirt S-X2 results by cell id and rep (step 3). v2 design: 20 dichotomous
## items, locations evenly spaced on [-2, 2], theta ~ N(0, 1.5^2). Misfitting
## items respond to a second trait correlated rho with the first, k = 1 item
## (nearest 0 logits) at rho .50 and .75, or k = 3 items (nearest 0, -1 and -2)
## at rho .15, .50 and .75, n = 150, 500, 1000, 2000, 200 replications per cell.
## The v2 null cells (k = 0) are covered by step 1 (item set a) and left out.
##
## Per replication: CML S-X2 for every collapsing rule (OT1 ... OT20) from the
## same B bootstrap draws, marginal p, WY, Holm and BH (sx2_cml_analysis()).
## A dataset that CML cannot fit (some item unused in one category by the
## respondents with a non-extreme score) is skipped and recorded, not
## regenerated, so that every rep stays paired with v2.
##
## Run from easyRasch2/ on the host (max 10 cores):
##   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript dev/sx2_cml/step2a_misfit.R \
##     --cores=10 > dev/sx2_cml/results/step2a_misfit.log 2>&1 &
## --cores sets the number of parallel workers (default 10).
## Each cell is saved as soon as it finishes, and an interrupted run resumes at
## the next unfinished cell. Then run dev/sx2_cml/step2a_summarise.R.
##
## Smoke test (container): SX2CML_SMOKE=1 runs 2 cells x 3 replications with
## B = 20 into results/step2a_smoke_cells/ and checks that the regenerated data
## reproduce the cached v2 infit MSQ.
## Environment: SX2CML_CORES (used when --cores is not given), SX2CML_B
## (default 400).

suppressMessages({
  pkgload::load_all(".", quiet = TRUE)
  library(parallel)
})
source("dev/sx2_cml/sx2_cml_functions.R")

SMOKE  <- identical(Sys.getenv("SX2CML_SMOKE"), "1")
# Cores from the command line (--cores=N), else SX2CML_CORES, else 10 (4 in
# the smoke test).
cli <- commandArgs(trailingOnly = TRUE)
cli_cores <- sub("^--cores=", "", grep("^--cores=", cli, value = TRUE))
NCORES <- as.integer(if (length(cli_cores)) cli_cores[1L] else
  Sys.getenv("SX2CML_CORES", if (SMOKE) "4" else "10"))
if (is.na(NCORES) || NCORES < 1L) stop("--cores must be a positive integer")
B      <- as.integer(Sys.getenv("SX2CML_B", if (SMOKE) "20" else "400"))
CMINS  <- c(1, 2, 5, 10, 20)
V2_DIR <- "dev/sx2_comparison_v2"
OUT    <- file.path("dev/sx2_cml/results",
                    if (SMOKE) "step2a_smoke_cells" else "step2a_cells")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## ---- v2 design, copied from dev/sx2_comparison_v2.R ---------------------------
THETA_SD <- 1.5
N_ITEMS  <- 20L
LOCS     <- seq(-2, 2, length.out = N_ITEMS)
MISFIT_ORDER <- integer(0)
for (tg in c(0, -1, -2)) {
  MISFIT_ORDER <- c(MISFIT_ORDER,
                    setdiff(order(abs(LOCS - tg)), MISFIT_ORDER)[1L])
}
ITEM_NAMES <- paste0("I", seq_len(N_ITEMS))
NS <- c(150, 500, 1000, 2000)
v2_cells <- rbind(
  expand.grid(k = 0L, rho = NA_real_, n = NS, reps = 500L),
  expand.grid(k = 1L, rho = c(0.50, 0.75), n = NS, reps = 200L),
  expand.grid(k = 3L, rho = c(0.15, 0.50, 0.75), n = NS, reps = 200L)
)
v2_cells$id <- with(v2_cells, sprintf(
  "k%d_rho%s_n%d", k, ifelse(is.na(rho), "NA", sprintf("%.2f", rho)), n))

gen_data <- function(n, k, rho) {
  th1 <- rnorm(n, 0, THETA_SD)
  th <- matrix(th1, n, N_ITEMS)
  if (k > 0L) {
    th2 <- rho * th1 + sqrt(1 - rho^2) * rnorm(n, 0, THETA_SD)
    th[, MISFIT_ORDER[seq_len(k)]] <- th2
  }
  p <- plogis(th - matrix(LOCS, n, N_ITEMS, byrow = TRUE))
  d <- as.data.frame((matrix(runif(n * N_ITEMS), n) < p) * 1L)
  names(d) <- ITEM_NAMES
  d
}

cells <- v2_cells[v2_cells$k > 0L, ]
if (SMOKE) {
  cells <- cells[cells$id %in% c("k3_rho0.50_n500", "k1_rho0.75_n150"), ]
  cells$reps <- 3L
}

## ---- one replication ---------------------------------------------------------
one_rep <- function(rep, cell) {
  seed <- 1e6 * match(cell$id, v2_cells$id) + rep
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  d <- gen_data(cell$n, cell$k, cell$rho)
  X <- as.matrix(d)
  misfit <- seq_len(N_ITEMS) %in% MISFIT_ORDER[seq_len(cell$k)]
  if (!cml_estimable(X, rep(1L, N_ITEMS))) {
    return(data.frame(rule = NA_character_, item = NA_integer_, rep = rep,
                      skipped = TRUE))
  }
  t0 <- proc.time()[["elapsed"]]
  res <- sx2_cml_analysis(X, B = B, cmins = CMINS)
  res$misfit <- misfit[res$item]
  res$location <- LOCS[res$item]
  res$rep <- rep
  res$skipped <- FALSE
  res$secs <- proc.time()[["elapsed"]] - t0
  res
}

## ---- run, one file per cell ----------------------------------------------------
log_file <- file.path(OUT, "progress.log")
logline <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
  cat(msg, "\n")
  cat(msg, "\n", file = log_file, append = TRUE)
}
logline("start: ", nrow(cells), " cells, B = ", B, ", cores = ", NCORES,
        ", easyRasch2 ", as.character(packageVersion("easyRasch2")),
        ", psychotools ", as.character(packageVersion("psychotools")))

for (ci in seq_len(nrow(cells))) {
  cell <- cells[ci, ]
  f <- file.path(OUT, paste0(cell$id, ".rds"))
  if (file.exists(f)) next
  t0 <- Sys.time()
  res <- mclapply(seq_len(cell$reps), function(rep) {
    tryCatch(one_rep(rep, cell), error = function(e) conditionMessage(e))
  }, mc.cores = NCORES, mc.preschedule = FALSE)
  failed <- !vapply(res, is.data.frame, logical(1))
  ok <- res[!failed]
  cols <- Reduce(union, lapply(ok, names))
  ok <- lapply(ok, function(r) { r[setdiff(cols, names(r))] <- NA; r[cols] })
  out <- do.call(rbind, ok)
  out <- cbind(cell[rep(1L, nrow(out)), c("id", "k", "rho", "n")], out,
               row.names = NULL)
  saveRDS(list(cell = cell, res = out, errors = unlist(res[failed]),
               B = B, cmins = CMINS, misfit_order = MISFIT_ORDER, locs = LOCS,
               easyRasch2 = as.character(packageVersion("easyRasch2")),
               psychotools = as.character(packageVersion("psychotools")),
               elapsed_min = as.numeric(Sys.time() - t0, units = "mins")), f)
  logline(sprintf("cell %d/%d %s: %.1f min, %d reps failed, %d skipped",
                  ci, nrow(cells), cell$id,
                  as.numeric(Sys.time() - t0, units = "mins"), sum(failed),
                  sum(out$skipped[!duplicated(out$rep)])))
}
logline("all cells done")

## ---- smoke: the regenerated data are the v2 data ---------------------------
if (SMOKE) {
  for (ci in seq_len(nrow(cells))) {
    cell <- cells[ci, ]
    v2 <- readRDS(file.path(V2_DIR, paste0(cell$id, ".rds")))$res
    for (rep in seq_len(cell$reps)) {
      set.seed(1e6 * match(cell$id, v2_cells$id) + rep)
      d <- gen_data(cell$n, cell$k, cell$rho)
      fi <- RMitemInfit(d, output = "dataframe")
      new <- fi$Infit_MSQ[match(ITEM_NAMES, fi$Item)]
      old <- v2[[rep]]$res$infit_msq
      logline(sprintf("v2 check %s rep %d: max |infit MSQ diff| = %.1e",
                      cell$id, rep, max(abs(new - old))))
    }
  }
}
