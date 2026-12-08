## Optional step 2c of dev/sx2_cml/PLAN.md: a groups-first merge order for
## polytomous items (rules OTc-g, see collapse_map() in sx2_cml_functions.R).
##
## Step 4a found that for polytomous items the middle rules (OT5, OT10) often
## detect less than both OT1 and OT20, and that larger minimums help at n = 150
## and for a discrimination of 1.6. OT(c) merges categories within a score
## group before it merges score groups. OTc-g first pools adjacent score groups
## until each has at least c respondents per possible category, then applies
## OT(c). This step compares the two orders on the same datasets and the same
## bootstrap draws. S-X2 only (no infit).
##
## Datasets, regenerated from the original seeds and generators:
##   null    the polytomous null cells of step 1 (item sets c, d5, d10, normal
##           theta, n = 150, 500, 1000, 2000), 500 replications: calibration
##   misfit  the 32 misfit cells of step 4a, 200 replications: detection
## S-X2 is the first thing computed after the data in steps 1 and 4, so the
## bootstrap draws are the same as there, and the category-first rules here
## reproduce the stored results of those steps (a check, see the smoke test).
##
## Run from easyRasch2/ on the host:
##   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript dev/sx2_cml/step2c_groups_first.R \
##     --cores=10 --part=all > dev/sx2_cml/results/step2c_groups_first.log 2>&1 &
## --cores  number of parallel workers (default 10)
## --part   null, misfit or all (default all)
## Each cell is saved as soon as it finishes, and an interrupted run resumes at
## the next unfinished cell. Then run dev/sx2_cml/step2c_summarise.R.
##
## Smoke test (container): SX2CML_SMOKE=1 runs 3 cells x 2 replications at the
## full B = 400 into results/step2c_smoke_cells/ and compares the category-first
## rules with the stored step 1 and step 4 results.

suppressMessages({
  pkgload::load_all(".", quiet = TRUE)
  library(parallel)
})
source("dev/sx2_cml/sx2_cml_functions.R")

SMOKE <- identical(Sys.getenv("SX2CML_SMOKE"), "1")
cli <- commandArgs(trailingOnly = TRUE)
cli_arg <- function(name, default) {
  v <- sub(paste0("^--", name, "="), "", grep(paste0("^--", name, "="), cli, value = TRUE))
  if (length(v)) v[1L] else default
}
NCORES <- as.integer(cli_arg("cores", if (SMOKE) "4" else "10"))
if (is.na(NCORES) || NCORES < 1L) stop("--cores must be a positive integer")
PART <- cli_arg("part", "all")
if (!PART %in% c("null", "misfit", "all")) stop("--part must be null, misfit or all")
B     <- 400L                    # as in steps 1 and 4: the same draws
CMINS <- c(1, 2, 5, 10, 20)
OUT   <- file.path("dev/sx2_cml/results",
                   if (SMOKE) "step2c_smoke_cells" else "step2c_cells")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## ---- designs and generators from the step 1 and step 4 scripts --------------
block <- function(file, from, to, env) {
  src <- readLines(file)
  i <- grep(from, src, fixed = TRUE)[1L]
  j <- grep(to, src, fixed = TRUE)[1L] - 1L
  eval(parse(text = src[i:j]), envir = env)
}
s1 <- new.env(); s1$SMOKE <- FALSE
block("dev/sx2_cml/step1_null.R", "## ---- item sets", "## ---- one replication", s1)
s4 <- new.env(); s4$SMOKE <- FALSE; s4$PART <- "all"
block("dev/sx2_cml/step4_poly.R", "## ---- designs", "## ---- one replication", s4)

null_cells <- s1$cells[s1$cells$set %in% c("c", "d5", "d10") &
                         s1$cells$dist == "normal", ]
null_cells$seed_base <- 1e6 * match(null_cells$id, s1$cells$id)
null_cells$part <- "null"
null_cells$reps <- 500L
mis_cells <- s4$cells[s4$cells$part == "misfit", ]
mis_cells$seed_base <- 4e8 + 1e6 * mis_cells$ci
mis_cells$reps <- 200L
cols <- c("id", "part", "seed_base", "reps")
cells <- rbind(null_cells[, cols], mis_cells[, cols])
run <- switch(PART, null = cells[cells$part == "null", ],
              misfit = cells[cells$part == "misfit", ], all = cells)
if (SMOKE) {
  run <- cells[cells$id %in% c("c_n500_normal", "d5_n150_normal",
                               "slope1.60_k1_n500"), ]
  run$reps <- 2L
}

## ---- one replication -----------------------------------------------------------
one_rep <- function(rep, cell) {
  set.seed(cell$seed_base + rep, kind = "Mersenne-Twister",
           normal.kind = "Inversion", sample.kind = "Rejection")
  regenerated <- 0L
  if (cell$part == "null") {
    c1 <- s1$cells[s1$cells$id == cell$id, ]
    thr <- s1$SETS[[c1$set]]
    m <- lengths(thr)
    misfit <- rep(FALSE, length(thr))
    repeat {
      X <- gen_pcm_thr(gen_theta(c1$n, dist = c1$dist), thr)
      if (cml_estimable(X, m)) break
      regenerated <- regenerated + 1L
      if (regenerated > 100L) stop("more than 100 regenerations")
    }
  } else {
    c4 <- s4$cells[s4$cells$id == cell$id, ]
    repeat {
      g <- s4$gen_cell(c4)
      if (cml_estimable(g$X, g$m)) break
      regenerated <- regenerated + 1L
      if (regenerated > 100L) stop("more than 100 regenerations")
    }
    X <- g$X
    misfit <- g$misfit
  }
  t0 <- proc.time()[["elapsed"]]
  res <- sx2_cml_analysis(X, B = B, cmins = CMINS, groups_first = TRUE)
  res$misfit <- misfit[res$item]
  res$rep <- rep
  res$regenerated <- regenerated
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
logline("start: part = ", PART, ", ", nrow(run), " cells, B = ", B,
        ", cores = ", NCORES, ", easyRasch2 ",
        as.character(packageVersion("easyRasch2")), ", psychotools ",
        as.character(packageVersion("psychotools")))

for (j in seq_len(nrow(run))) {
  cell <- run[j, ]
  f <- file.path(OUT, paste0(cell$id, ".rds"))
  if (file.exists(f)) next
  t0 <- Sys.time()
  res <- mclapply(seq_len(cell$reps), function(rep) {
    tryCatch(one_rep(rep, cell), error = function(e) conditionMessage(e))
  }, mc.cores = NCORES, mc.preschedule = FALSE)
  failed <- !vapply(res, is.data.frame, logical(1))
  out <- do.call(rbind, res[!failed])
  out <- cbind(cell[rep(1L, nrow(out)), c("id", "part")], out, row.names = NULL)
  saveRDS(list(cell = cell, res = out, errors = unlist(res[failed]), B = B,
               cmins = CMINS,
               easyRasch2 = as.character(packageVersion("easyRasch2")),
               psychotools = as.character(packageVersion("psychotools")),
               elapsed_min = as.numeric(Sys.time() - t0, units = "mins")), f)
  logline(sprintf("cell %d/%d %s: %.1f min, %d reps failed", j, nrow(run),
                  cell$id, as.numeric(Sys.time() - t0, units = "mins"),
                  sum(failed)))
}
logline("all cells done")

## ---- smoke: category-first rules reproduce steps 1 and 4 -----------------------
if (SMOKE) {
  for (j in seq_len(nrow(run))) {
    cell <- run[j, ]
    new <- readRDS(file.path(OUT, paste0(cell$id, ".rds")))$res
    old <- if (cell$part == "null") {
      readRDS(file.path("dev/sx2_cml/results/step1_cells", paste0(cell$id, ".rds")))$res
    } else {
      readRDS(file.path("dev/sx2_cml/results/step4_cells", paste0(cell$id, ".rds")))$items
    }
    k <- c("rep", "rule", "item")
    d <- merge(new[, c(k, "p", "padj_wy")], old[old$rep <= cell$reps, c(k, "p", "padj_wy")],
               by = k)
    logline(sprintf("check %s: %d rows matched, max |d p| = %.1e, max |d padj| = %.1e",
                    cell$id, nrow(d), max(abs(d$p.x - d$p.y), na.rm = TRUE),
                    max(abs(d$padj_wy.x - d$padj_wy.y), na.rm = TRUE)))
  }
}
