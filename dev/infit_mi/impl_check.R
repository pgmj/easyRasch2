# Implementation check for dev/infit_mi/PLAN.md (2026-12-04): does the
# package's RMitemInfitCutoffMI() reproduce the null that Stage 4 calibrated?
#
# pipeline_null() is read from stage4_optionC.R, so the comparison is with
# the code the calibration ran. For one phq9 and one dich20 mids object, both
# are run with the same seed, and the pooled infit and outfit of every
# replicate are compared. The package is also run in parallel to check that
# it gives the same values as sequentially.
#
# Code review IM2 (2026-12-04): Stage 4 passed each replicate's own seed to
# mice(), which calls set.seed() with it and so reused the random numbers
# that drew the data. The package draws a separate mice seed from the
# replicate's stream instead. pipeline_null() is compared in two versions:
# as Stage 4 ran it ("stage4"), and with that one change ("patched"). The
# package should equal "patched" and differ from "stage4". Stage 4b
# (stage4b_recal.R) checks that the change leaves calibration intact.
#
# Output: impl_check.rds (tracked, small).
# Run from the package root (seconds):
#   LANG=C.UTF-8 LC_ALL=C.UTF-8 Rscript dev/infit_mi/impl_check.R

suppressMessages(pkgload::load_all(".", quiet = TRUE))
B <- 8L
SEED <- 77L

# --- Stage 4's null, from its script ------------------------------------------
src <- readLines("dev/infit_mi/stage4_optionC.R")
grab <- function(from, to) {
  s <- grep(from, src)
  e <- grep(to, src) - 1L
  eval(parse(text = src[s:e]), envir = globalenv())
}
grab("^fit_stats <- function", "^# Pooled infit and outfit over")
grab("^pooled_stats <- function", "^# --- Option C null")
grab("^pipeline_null <- function", "^# Complete-data reference null")
pipeline_null_stage4 <- pipeline_null

# The IM2 change, applied to the Stage 4 source: draw the mice seed from the
# replicate's stream, immediately before mice(), as the package does.
src_p <- src[grep("^pipeline_null <- function", src):
               (grep("^# Complete-data reference null", src) - 1L)]
i_mb <- grep("^    mb <- tryCatch\\(", src_p)
stopifnot(length(i_mb) == 1L, sum(grepl("seed = seeds\\[b\\]\\)", src_p)) == 1L)
src_p <- append(src_p, "    mice_seed <- sample.int(.Machine$integer.max, 1L)",
                after = i_mb - 1L)
src_p <- sub("seed = seeds\\[b\\])", "seed = mice_seed)", src_p)
eval(parse(text = src_p), envir = globalenv())
pipeline_null_patched <- pipeline_null

# --- Test data -------------------------------------------------------------------
make_mids <- function(arm, n, seed) {
  set.seed(seed)
  if (arm == "phq9") {
    thr <- .fit_cml_thresholds(as.matrix(phq9[, 1:9]))
    d <- as.data.frame(sim_partial_score(thr, stats::rnorm(n)))
  } else {
    d <- as.data.frame(psychotools::rrm(
      theta = stats::rnorm(n), beta = seq(-2, 2, length.out = 20))$data)
  }
  names(d) <- paste0("I", seq_len(ncol(d)))
  k <- ncol(d)
  d[, -1][matrix(stats::runif(n * (k - 1)) < 0.25, n)] <- NA
  mice::mice(d, m = 5, method = "pmm", maxit = 5, printFlag = FALSE, seed = seed)
}

cells <- data.frame(arm = c("phq9", "dich20"), n = c(250L, 250L))
rows <- lapply(seq_len(nrow(cells)), function(i) {
  imp <- make_mids(cells$arm[i], cells$n[i], seed = 100L + i)
  k <- ncol(imp$where)
  ref4 <- pipeline_null_stage4(imp, B, seed = SEED)
  ref <- pipeline_null_patched(imp, B, seed = SEED)
  seq_res <- RMitemInfitCutoffMI(imp, iterations = B, parallel = FALSE,
                                 seed = SEED, cutoff_method = "quantile")
  par_res <- RMitemInfitCutoffMI(imp, iterations = B, parallel = TRUE,
                                 n_cores = 2L, seed = SEED,
                                 cutoff_method = "quantile")
  as_mat <- function(x) matrix(x, ncol = k, byrow = TRUE)
  data.frame(
    arm = cells$arm[i], n = cells$n[i], items = k, B = B,
    b_stage4 = ref$b_ok, b_package = seq_res$actual_iterations,
    maxdiff_infit = max(abs(unname(ref$infit) - as_mat(seq_res$results$InfitMSQ))),
    maxdiff_outfit = max(abs(unname(ref$outfit) - as_mat(seq_res$results$OutfitMSQ))),
    maxdiff_infit_stage4 = max(abs(unname(ref4$infit) - as_mat(seq_res$results$InfitMSQ))),
    parallel_equal = isTRUE(all.equal(par_res$results, seq_res$results,
                                      tolerance = 0))
  )
})
out <- list(
  check = do.call(rbind, rows),
  package_version = as.character(utils::packageVersion("easyRasch2")),
  mice_version = as.character(utils::packageVersion("mice")),
  date = Sys.Date()
)
print(out$check)
saveRDS(out, "dev/infit_mi/impl_check.rds")
