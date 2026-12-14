# Is cal_iterations = 40 enough? 2026-12-14. Small check, runs in the
# container in a few minutes.
#
# Four phq9 pairs x 6 seeds x cal_iterations 40 vs 400, all else at defaults.
# For each run: calibrated strength, expected slope, interval limits, and the
# ACHIEVED mean partial gamma at the calibrated strength (300 fresh datasets),
# which is what calibration is meant to match. Its miss from the observed
# gamma combines grid-mean Monte Carlo error and interpolation error.
#
# Usage, from the package root: Rscript dev/ld_shape/cal_iterations_check.R --cores=4

opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), commandArgs(trailingOnly = TRUE),
            value = TRUE)
  if (length(a)) sub(paste0("^--", name, "="), "", a[1L]) else default
}
cores <- as.integer(opt("cores", "4"))

suppressMessages(devtools::load_all(".", quiet = TRUE))
ns <- asNamespace("easyRasch2")
items <- as.matrix(phq9[, paste0("q", 1:9)])
X <- items
storage.mode(X) <- "integer"
m <- max(X) + 1L
G <- outer(seq_len(m), seq_len(m), function(a, b) as.numeric(b > a))
pairs <- list(c("q1", "q2"), c("q3", "q4"), c("q3", "q5"), c("q2", "q9"))

grid <- expand.grid(seed = 1:6, cal = c(40L, 400L), pair = seq_along(pairs))

run <- function(k) {
  g <- grid[k, ]
  pr <- pairs[[g$pair]]
  r <- RMlocdepGammaSlope(items, pairs = pr, cal_iterations = g$cal,
                          seed = g$seed, output = "dataframe")
  # Achieved gamma at the calibrated strength, in the chosen direction.
  i <- match(setdiff(pr, r$rest_excludes), colnames(X))
  j <- match(r$rest_excludes, colnames(X))
  set.seed(1000 + k)
  pool <- ns$.wle_theta_pool(X)
  ach <- mean(vapply(1:300, function(b) {
    Xs <- ns$.lgs_sim(pool, nrow(X), i, j, r$strength)
    ns$.partgam_one(Xs[, i], Xs[, j], rowSums(Xs) - Xs[, j], m, G, t(G))
  }, numeric(1L)))
  cbind(g, pair_name = paste(pr, collapse = "-"),
        r[, c("gamma", "strength", "slope", "slope_expected", "ci_low",
              "ci_high")], achieved = ach)
}

t0 <- Sys.time()
res <- do.call(rbind, parallel::mclapply(seq_len(nrow(grid)), run,
                                         mc.cores = cores))
cat("Minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
    "\n")
res$miss <- res$achieved - res$gamma
res$width <- res$ci_high - res$ci_low

summ <- do.call(rbind, lapply(split(res, list(res$pair_name, res$cal)),
  function(d) data.frame(
    pair = d$pair_name[1], cal = d$cal[1],
    strength_mean = mean(d$strength), strength_sd = sd(d$strength),
    miss_mean = mean(d$miss), miss_sd = sd(d$miss),
    expected_mean = mean(d$slope_expected),
    expected_sd = sd(d$slope_expected),
    ci_low_sd = sd(d$ci_low), ci_high_sd = sd(d$ci_high),
    width = mean(d$width))))
summ <- summ[order(summ$pair, summ$cal), ]
rownames(summ) <- NULL

dir.create("dev/ld_shape/results", showWarnings = FALSE)
out <- list(runs = res, summary = summ, date = Sys.Date())
saveRDS(out, "dev/ld_shape/results/cal_iterations_check.rds")
saveRDS(out, paste0("dev/ld_shape/results/cal_iterations_check_",
                    format(Sys.Date(), "%Y%m%d"), ".rds"))
print(summ, digits = 2)
