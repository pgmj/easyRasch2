## Step 4 of dev/sx2_cml/PLAN.md (with step 2b): polytomous misfit, and the
## blind-spot cells from van den Wollenberg's (1982) theorem.
##
## Part "misfit" (step 4 and the polytomous rule check, step 2b):
##   9 polytomous items with four categories (set c of step 1): locations
##   evenly spaced on [-1.5, 1.5], thresholds at location -1.2, 0, +1.2.
##   theta ~ N(0, 1.5^2). Misfitting items: k = 1 (location nearest 0) or k = 3
##   (nearest 0, -1 and -2, as in v2). Mechanisms:
##     dim0.50, dim0.75  the misfitting items respond to a second trait,
##                       correlation .50 or .75 with the first (as in v2)
##     slope0.55, slope1.60  the misfitting items have discrimination 0.55 or
##                       1.6 (generalised partial credit), as in the
##                       RMitemCatFit study
##   n = 150, 500, 1000, 2000. 4 mechanisms x 2 k x 4 n = 32 cells.
##
## Part "blind" (the case first-order score-group tests cannot see):
##   two halves with the same item parameters, each half on its own trait,
##   the traits with the same distribution and correlation .50. Dichotomous:
##   20 items, each half 10 items on [-2, 2]. Polytomous: 10 items with four
##   categories, each half 5 items on [-1.5, 1.5] with the thresholds above.
##   n = 500 and 2000. 4 cells. Arms add RMlocdepQ3 (WY), whose detection is
##   a flagged pair within a half.
##
## Arms in every replication: CML S-X2 for every collapsing rule (OT1 ... OT20)
## from the same B draws (sx2_cml_analysis(), WY/Holm/BH), and conditional
## infit (RMitemInfitCutoff(iterations = B) + RMitemInfit(p_value = TRUE),
## WY), package defaults otherwise. A dataset that CML cannot fit is
## regenerated and counted, as in step 1. Seeds: 4e8 + 1e6 * cell index + rep
## (offset so the data do not share seeds with steps 1 and 2a).
##
## 200 replications per cell, B = 400.
## Run from easyRasch2/ on the host:
##   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript dev/sx2_cml/step4_poly.R \
##     --cores=10 --part=all > dev/sx2_cml/results/step4_poly.log 2>&1 &
## --cores  number of parallel workers (default 10)
## --part   misfit, blind or all (default all). Blind cells run first under all.
## Each cell is saved as soon as it finishes, and an interrupted run resumes at
## the next unfinished cell. Then run dev/sx2_cml/step4_summarise.R.
##
## Smoke test (container): SX2CML_SMOKE=1 runs 3 cells x 2 replications with
## B = 20 into results/step4_smoke_cells/.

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
NCORES <- as.integer(cli_arg("cores", Sys.getenv("SX2CML_CORES", if (SMOKE) "4" else "10")))
if (is.na(NCORES) || NCORES < 1L) stop("--cores must be a positive integer")
PART <- cli_arg("part", "all")
if (!PART %in% c("misfit", "blind", "all")) stop("--part must be misfit, blind or all")
B     <- as.integer(Sys.getenv("SX2CML_B", if (SMOKE) "20" else "400"))
REPS  <- if (SMOKE) 2L else 200L
CMINS <- c(1, 2, 5, 10, 20)
OUT   <- file.path("dev/sx2_cml/results",
                   if (SMOKE) "step4_smoke_cells" else "step4_cells")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## ---- designs -----------------------------------------------------------------
STEPS_C <- c(-1.2, 0, 1.2)
LOCS_C  <- seq(-1.5, 1.5, length.out = 9)
MISFIT_ORDER <- integer(0)
for (tg in c(0, -1, -2)) {
  MISFIT_ORDER <- c(MISFIT_ORDER,
                    setdiff(order(abs(LOCS_C - tg)), MISFIT_ORDER)[1L])
}
NS <- c(150, 500, 1000, 2000)

misfit_cells <- expand.grid(mech = c("dim0.50", "dim0.75", "slope0.55", "slope1.60"),
                            k = c(1L, 3L), n = NS, stringsAsFactors = FALSE)
misfit_cells$part <- "misfit"
misfit_cells$items <- "poly9"
blind_cells <- expand.grid(mech = "blind0.50", k = NA_integer_, n = c(500, 2000),
                           items = c("dich20", "poly10"), stringsAsFactors = FALSE)
blind_cells$part <- "blind"
cells <- rbind(misfit_cells, blind_cells[, names(misfit_cells)])
cells$id <- with(cells, ifelse(part == "misfit",
                               sprintf("%s_k%d_n%d", mech, k, n),
                               sprintf("%s_%s_n%d", mech, items, n)))
cells$ci <- seq_len(nrow(cells))        # seed index, fixed before subsetting
run <- switch(PART, misfit = cells[cells$part == "misfit", ],
              blind = cells[cells$part == "blind", ],
              all = rbind(cells[cells$part == "blind", ],
                          cells[cells$part == "misfit", ]))
if (SMOKE) {
  run <- cells[cells$id %in% c("dim0.50_k3_n500", "slope1.60_k1_n150",
                               "blind0.50_poly10_n500"), ]
}

## ---- data generation ---------------------------------------------------------
# Generalised partial credit: P(X = x) proportional to
# exp(a * (x * theta - sum of the first x thresholds)), one item at a time.
gen_item <- function(theta, thr, a = 1) gen_pcm_thr(a * theta, list(a * thr))[, 1L]

gen_cell <- function(cell) {
  n <- cell$n
  th1 <- stats::rnorm(n, 0, 1.5)
  if (cell$part == "misfit") {
    thr <- lapply(LOCS_C, function(l) l + STEPS_C)
    mis <- MISFIT_ORDER[seq_len(cell$k)]
    th2 <- th1
    a <- rep(1, length(thr))
    if (startsWith(cell$mech, "dim")) {
      rho <- as.numeric(sub("dim", "", cell$mech))
      th2 <- rho * th1 + sqrt(1 - rho^2) * stats::rnorm(n, 0, 1.5)
    } else {
      a[mis] <- as.numeric(sub("slope", "", cell$mech))
    }
    X <- vapply(seq_along(thr), function(i) {
      gen_item(if (i %in% mis) th2 else th1, thr[[i]], a[i])
    }, integer(n))
    misfit <- seq_along(thr) %in% mis
    half <- rep(NA_integer_, length(thr))
  } else {
    th2 <- 0.5 * th1 + sqrt(1 - 0.5^2) * stats::rnorm(n, 0, 1.5)
    thr_half <- if (cell$items == "dich20") {
      as.list(seq(-2, 2, length.out = 10))
    } else {
      lapply(seq(-1.5, 1.5, length.out = 5), function(l) l + STEPS_C)
    }
    thr <- c(thr_half, thr_half)
    half <- rep(1:2, each = length(thr_half))
    X <- vapply(seq_along(thr), function(i) {
      gen_item(if (half[i] == 1L) th1 else th2, thr[[i]])
    }, integer(n))
    misfit <- rep(FALSE, length(thr))
  }
  X <- matrix(X, nrow = n)
  colnames(X) <- paste0("I", seq_len(ncol(X)))
  list(X = X, m = lengths(thr), misfit = misfit, half = half)
}

## ---- one replication -----------------------------------------------------------
one_rep <- function(rep, cell) {
  seed <- 4e8 + 1e6 * cell$ci + rep
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  regenerated <- 0L
  repeat {
    g <- gen_cell(cell)
    if (cml_estimable(g$X, g$m)) break
    regenerated <- regenerated + 1L
    if (regenerated > 100L) stop("more than 100 regenerations")
  }
  X <- g$X
  t0 <- proc.time()[["elapsed"]]
  res <- sx2_cml_analysis(X, B = B, cmins = CMINS)
  t_sx2 <- proc.time()[["elapsed"]] - t0

  d <- as.data.frame(X)
  t0 <- proc.time()[["elapsed"]]
  fi <- tryCatch({
    co <- RMitemInfitCutoff(d, iterations = B, parallel = FALSE, seed = seed,
                            verbose = FALSE)
    RMitemInfit(d, cutoff = co, p_value = TRUE, correction = "fwer",
                output = "dataframe")
  }, error = function(e) NULL)
  t_infit <- proc.time()[["elapsed"]] - t0
  i <- if (is.null(fi)) NULL else match(colnames(X), fi$Item)
  inf <- data.frame(item = seq_len(ncol(X)),
                    infit_msq = if (is.null(fi)) NA_real_ else fi$Infit_MSQ[i],
                    p_infit = if (is.null(fi)) NA_real_ else fi$p_infit[i],
                    padj_infit = if (is.null(fi)) NA_real_ else fi$padj_infit[i])
  res <- merge(res, inf, by = "item")
  res$misfit <- g$misfit[res$item]
  res$half <- g$half[res$item]
  res$rep <- rep
  res$regenerated <- regenerated
  res$secs_sx2 <- t_sx2
  res$secs_infit <- t_infit

  q3 <- NULL
  res$secs_q3 <- NA_real_
  if (cell$part == "blind") {
    t0 <- proc.time()[["elapsed"]]
    q3 <- tryCatch({
      cq <- RMlocdepQ3Cutoff(d, iterations = B, parallel = FALSE, seed = seed,
                             verbose = FALSE)
      q <- RMlocdepQ3(d, cutoff = cq, p_value = TRUE, correction = "fwer",
                      output = "dataframe")$pairs
      h1 <- g$half[match(q$Item1, colnames(X))]
      h2 <- g$half[match(q$Item2, colnames(X))]
      data.frame(rep = rep, item1 = q$Item1, item2 = q$Item2,
                 within = h1 == h2, q3 = q$Observed, p = q$p_q3,
                 padj = q$padj_q3)
    }, error = function(e) NULL)
    res$secs_q3 <- proc.time()[["elapsed"]] - t0
  }
  list(items = res, q3 = q3, infit_failed = is.null(fi),
       q3_failed = cell$part == "blind" && is.null(q3))
}

## ---- run, one file per cell ----------------------------------------------------
log_file <- file.path(OUT, "progress.log")
logline <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
  cat(msg, "\n")
  cat(msg, "\n", file = log_file, append = TRUE)
}
logline("start: part = ", PART, ", ", nrow(run), " cells, ", REPS, " reps, B = ",
        B, ", cores = ", NCORES, ", easyRasch2 ",
        as.character(packageVersion("easyRasch2")), ", psychotools ",
        as.character(packageVersion("psychotools")))

for (j in seq_len(nrow(run))) {
  cell <- run[j, ]
  f <- file.path(OUT, paste0(cell$id, ".rds"))
  if (file.exists(f)) next
  t0 <- Sys.time()
  res <- mclapply(seq_len(REPS), function(rep) {
    tryCatch(one_rep(rep, cell), error = function(e) conditionMessage(e))
  }, mc.cores = NCORES, mc.preschedule = FALSE)
  failed <- !vapply(res, is.list, logical(1))
  ok <- res[!failed]
  items <- do.call(rbind, lapply(ok, `[[`, "items"))
  items <- cbind(cell[rep(1L, nrow(items)), c("id", "part", "mech", "k", "n", "items")],
                 items, row.names = NULL)
  q3 <- do.call(rbind, lapply(ok, `[[`, "q3"))
  saveRDS(list(cell = cell, items = items, q3 = q3,
               errors = unlist(res[failed]),
               infit_failed = sum(vapply(ok, `[[`, logical(1), "infit_failed")),
               q3_failed = sum(vapply(ok, `[[`, logical(1), "q3_failed")),
               B = B, reps = REPS, cmins = CMINS,
               easyRasch2 = as.character(packageVersion("easyRasch2")),
               psychotools = as.character(packageVersion("psychotools")),
               elapsed_min = as.numeric(Sys.time() - t0, units = "mins")), f)
  logline(sprintf("cell %d/%d %s: %.1f min, %d reps failed", j, nrow(run),
                  cell$id, as.numeric(Sys.time() - t0, units = "mins"),
                  sum(failed)))
}
logline("all cells done")
