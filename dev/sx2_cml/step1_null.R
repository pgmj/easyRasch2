## Step 1 of dev/sx2_cml/PLAN.md: null calibration of S-X2 from CML estimates
## with a conditional bootstrap reference.
##
## Data are generated from the Rasch / partial credit model, fresh in every
## replication. In each replication the observed S-X2 and B bootstrap draws are
## computed once, and every collapsing rule (OT1 ... OT20, minimum expected
## count) is applied to the same draws. Stored per item and rule: S-X2, cells,
## marginal bootstrap p, and p corrected by Westfall-Young, Holm and BH.
##
## Item sets:
##   a     20 dichotomous items, locations evenly spaced on [-2, 2]
##   e     20 dichotomous items, locations evenly spaced on [-4, 4]
##   c     9 polytomous items, 4 categories, locations on [-1.5, 1.5],
##         thresholds at location -1.2, 0, +1.2 (as the null diagnostic)
##   d5    5 polytomous items, 5 categories, locations on [-1, 1],
##         thresholds at location -1.5, -0.5, 0.5, 1.5
##   d10   10 polytomous items, the same with locations on [-1, 1]
## Persons: N(0, 1.5^2), and a skewed distribution with the same mean and SD
## (sets a and c, n = 500 and 2000).
## A generated dataset in which some category is unused by respondents with a
## non-extreme score cannot be fitted by CML. It is regenerated and counted.
##
## Run from easyRasch2/ on the host (max 10 cores, see memory):
##   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript dev/sx2_cml/step1_null.R \
##     > dev/sx2_cml/results/step1_null.log 2>&1 &
## Each cell is saved as soon as it finishes, so an interrupted run resumes at
## the next unfinished cell. Then run dev/sx2_cml/step1_summarise.R.
##
## Smoke test (container, 4 cores): SX2CML_SMOKE=1 runs 2 cells x 4
## replications with B = 20 into results/step1_smoke_cells/.
## Environment: SX2CML_CORES (default 10), SX2CML_B (default 400).

suppressMessages({
  pkgload::load_all(".", quiet = TRUE)
  library(parallel)
})
source("dev/sx2_cml/sx2_cml_functions.R")

SMOKE  <- identical(Sys.getenv("SX2CML_SMOKE"), "1")
NCORES <- as.integer(Sys.getenv("SX2CML_CORES", if (SMOKE) "4" else "10"))
B      <- as.integer(Sys.getenv("SX2CML_B", if (SMOKE) "20" else "400"))
REPS   <- if (SMOKE) 4L else 500L
CMINS  <- c(1, 2, 5, 10, 20)
OUT    <- file.path("dev/sx2_cml/results",
                    if (SMOKE) "step1_smoke_cells" else "step1_cells")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## ---- item sets ---------------------------------------------------------------
pcm_set <- function(locs, steps) lapply(locs, function(l) l + steps)
SETS <- list(
  a   = as.list(seq(-2, 2, length.out = 20)),
  e   = as.list(seq(-4, 4, length.out = 20)),
  c   = pcm_set(seq(-1.5, 1.5, length.out = 9), c(-1.2, 0, 1.2)),
  d5  = pcm_set(seq(-1, 1, length.out = 5), c(-1.5, -0.5, 0.5, 1.5)),
  d10 = pcm_set(seq(-1, 1, length.out = 10), c(-1.5, -0.5, 0.5, 1.5))
)

NS <- c(150, 500, 1000, 2000)
cells <- rbind(
  expand.grid(set = names(SETS), n = NS, dist = "normal",
              stringsAsFactors = FALSE),
  expand.grid(set = c("a", "c"), n = c(500, 2000), dist = "skewed",
              stringsAsFactors = FALSE)
)
cells$id <- sprintf("%s_n%d_%s", cells$set, cells$n, cells$dist)
if (SMOKE) cells <- cells[cells$id %in% c("a_n500_normal", "c_n150_normal"), ]

## ---- one replication -----------------------------------------------------------
one_rep <- function(rep, cell) {
  seed <- 1e6 * match(cell$id, cells$id) + rep
  # Generator pinned as well as the seed (see easyRasch2-reproducibility).
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  thr <- SETS[[cell$set]]
  m <- lengths(thr)
  regenerated <- 0L
  repeat {
    X <- gen_pcm_thr(gen_theta(cell$n, dist = cell$dist), thr)
    if (cml_estimable(X, m)) break
    regenerated <- regenerated + 1L
    if (regenerated > 100L) stop("more than 100 regenerations")
  }
  t0 <- proc.time()[["elapsed"]]
  res <- sx2_cml_analysis(X, B = B, cmins = CMINS)
  res$rep <- rep
  res$regenerated <- regenerated
  res$secs <- proc.time()[["elapsed"]] - t0
  res
}

## ---- run, one file per cell ------------------------------------------------------
log_file <- file.path(OUT, "progress.log")
logline <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
  cat(msg, "\n")
  cat(msg, "\n", file = log_file, append = TRUE)
}
logline("start: ", nrow(cells), " cells, ", REPS, " reps, B = ", B,
        ", cores = ", NCORES, ", easyRasch2 ",
        as.character(packageVersion("easyRasch2")), ", psychotools ",
        as.character(packageVersion("psychotools")))

for (ci in seq_len(nrow(cells))) {
  cell <- cells[ci, ]
  f <- file.path(OUT, paste0(cell$id, ".rds"))
  if (file.exists(f)) next
  t0 <- Sys.time()
  res <- mclapply(seq_len(REPS), function(rep) {
    tryCatch(one_rep(rep, cell), error = function(e) conditionMessage(e))
  }, mc.cores = NCORES, mc.preschedule = FALSE)
  failed <- !vapply(res, is.data.frame, logical(1))
  out <- do.call(rbind, res[!failed])
  out <- cbind(cell[rep(1L, nrow(out)), c("id", "set", "n", "dist")], out,
               row.names = NULL)
  saveRDS(list(cell = cell, res = out, errors = unlist(res[failed]),
               B = B, reps = REPS, cmins = CMINS,
               easyRasch2 = as.character(packageVersion("easyRasch2")),
               psychotools = as.character(packageVersion("psychotools")),
               elapsed_min = as.numeric(Sys.time() - t0, units = "mins")), f)
  logline(sprintf("cell %d/%d %s: %.1f min, %d reps failed", ci, nrow(cells),
                  cell$id, as.numeric(Sys.time() - t0, units = "mins"),
                  sum(failed)))
}
logline("all cells done")
