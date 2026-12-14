# Minimal calibration of RMlocdepGammaSlope() (experimental), 2026-12-14.
#
# Data: PCM with phq9 CML thresholds, theta ~ N(0, sd_theta), sd_theta = SD of
# the phq9 WLE estimates. Response dependence in the pair (q1, q2): q2 is drawn
# at theta + d(theta) * z, z = (2 * q1 - m) / m, with
#
#     d(theta) = d0 * exp(b * theta / sd_theta)
#
# (the byscore generator of paper_writing/rasch_q3fwer/R/byscore_generator.R).
# b = 0 is constant dependence: the interval should exclude zero in about 5%
# of replications. b > 0 makes the dependence stronger among high scorers:
# the proportion excluding zero is the power. d0 = 1 throughout, so pooled
# gamma is not matched across b; it is reported per cell.
#
# Run on 2026-12-14 with the then defaults (direction = "auto", iterations = 400,
# cal_iterations = 40; now 500 and 50). The theta distribution here is normal, while the
# function's reference resamples WLE estimates, so b = 0 also checks some
# robustness to that mismatch.
#
# Usage, from the easyRasch2 package root on the host:
#   Rscript dev/ld_shape/slope_calibration_sim.R --cores=10
# Options: --cores=N (default 10), --reps=R per cell (default 500),
#   --iterations=B (default 400), --n=300,600,1000, --b=0,0.5,1,
#   --tag=name (output file name, default "slope_calibration").
# Each replication has its own seed (L'Ecuyer streams), so results do not
# depend on --cores. Output: dev/ld_shape/results/<tag>.rds and a dated copy.

opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), commandArgs(trailingOnly = TRUE),
            value = TRUE)
  if (length(a)) sub(paste0("^--", name, "="), "", a[1L]) else default
}
cores <- as.integer(opt("cores", "10"))
reps <- as.integer(opt("reps", "500"))
iterations <- as.integer(opt("iterations", "400"))
ns <- as.integer(strsplit(opt("n", "300,600,1000"), ",")[[1L]])
bs <- as.numeric(strsplit(opt("b", "0,0.5,1"), ",")[[1L]])
tag <- opt("tag", "slope_calibration")
d0 <- 1

suppressMessages(devtools::load_all(".", quiet = TRUE))
ns_env <- asNamespace("easyRasch2")

items <- as.matrix(phq9[, paste0("q", 1:9)])
thr <- ns_env$.fit_cml_thresholds(items)
sd_theta <- stats::sd(ns_env$.wle_theta_pool(items)$thetas)

gen <- function(n, b) {
  theta <- stats::rnorm(n, 0, sd_theta)
  X <- matrix(0L, n, length(thr), dimnames = list(NULL, colnames(items)))
  for (q in 3:9) X[, q] <- ns_env$.lgs_pcm_draw(theta, thr[[q]])
  X[, 1] <- ns_env$.lgs_pcm_draw(theta, thr[[1]])
  m <- length(thr[[1]])
  d <- d0 * exp(b * theta / sd_theta)
  X[, 2] <- ns_env$.lgs_pcm_draw(theta + d * (2 * X[, 1] - m) / m, thr[[2]])
  X
}

one_rep <- function(n, b) {
  X <- gen(n, b)
  r <- tryCatch(
    suppressWarnings(RMlocdepGammaSlope(X, pairs = c("q1", "q2"),
                                        iterations = iterations,
                                        output = "dataframe")),
    error = function(e) NULL
  )
  if (is.null(r)) return(data.frame(n = n, b = b, failed = TRUE))
  cbind(data.frame(n = n, b = b, failed = FALSE), r)
}

cells <- expand.grid(rep = seq_len(reps), b = bs, n = ns)
RNGkind("L'Ecuyer-CMRG")
set.seed(20261214)
seeds <- vector("list", nrow(cells))
s <- .Random.seed
for (k in seq_len(nrow(cells))) {
  seeds[[k]] <- s
  s <- parallel::nextRNGStream(s)
}

t0 <- Sys.time()
res <- parallel::mclapply(seq_len(nrow(cells)), function(k) {
  assign(".Random.seed", seeds[[k]], envir = globalenv())
  one_rep(cells$n[k], cells$b[k])
}, mc.cores = cores, mc.preschedule = FALSE)
res <- do.call(rbind, lapply(res, function(x) {
  if (inherits(x, "try-error")) data.frame(failed = TRUE) else x
}))
elapsed <- difftime(Sys.time(), t0, units = "mins")

ok <- res[!res$failed & is.finite(res$ci_low), ]
summ <- do.call(rbind, lapply(split(ok, list(ok$n, ok$b), drop = TRUE),
  function(d) {
    data.frame(
      n = d$n[1], b = d$b[1], reps = nrow(d),
      gamma = mean(d$gamma),
      difference = mean(d$difference),
      ci_width = mean(d$ci_high - d$ci_low),
      excl_zero = mean(d$ci_low > 0 | d$ci_high < 0),
      excl_zero_mcse = sqrt(mean(d$ci_low > 0 | d$ci_high < 0) *
                              (1 - mean(d$ci_low > 0 | d$ci_high < 0)) /
                              nrow(d)),
      above_zero = mean(d$ci_low > 0),
      clamped = mean(d$strength_clamped)
    )
  }))
summ <- summ[order(summ$b, summ$n), ]
rownames(summ) <- NULL

out <- list(summary = summ, reps = res, failed = sum(res$failed),
            settings = list(reps = reps, iterations = iterations, ns = ns,
                            bs = bs, d0 = d0, sd_theta = sd_theta,
                            cores = cores, elapsed_min = as.numeric(elapsed),
                            date = Sys.Date()))
dir.create("dev/ld_shape/results", showWarnings = FALSE)
saveRDS(out, file.path("dev/ld_shape/results", paste0(tag, ".rds")))
saveRDS(out, file.path("dev/ld_shape/results",
                       paste0(tag, "_", format(Sys.Date(), "%Y%m%d"), ".rds")))
print(summ, digits = 3)
cat("Failed replications:", sum(res$failed), " Minutes:",
    round(as.numeric(elapsed), 1), "\n")
