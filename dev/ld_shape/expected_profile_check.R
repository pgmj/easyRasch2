# Why is the simulated constant-LD profile not flat? 2026-12-14. Small check,
# container, a minute or two.
#
# Hypothesis: the generator holds the LOCAL odds ratio constant (exp(2d/m)),
# but gamma also depends on how many categories are in use in a stratum. At
# the rest-score extremes item i is range-restricted (it is part of the rest
# score) and both items pile into floor/ceiling categories, so the stratum
# table shrinks toward 2x2 and gamma falls toward Yule's Q of one local OR.
#
# Second question (MJ's data): an observed lowest class at gamma = 1.0, with
# the simulated line bending up toward it. Suspicion: sparse strata give
# gamma = +/-1 often (a 2x2 with a zero cell), and the line is a MEDIAN, so a
# point mass at 1 pulls it up. Scenario "floor" shifts the person locations
# down 1.5 logits to make the low strata sparse.
#
# Usage, from the package root: Rscript dev/ld_shape/expected_profile_check.R

suppressMessages(devtools::load_all(".", quiet = TRUE))
ns <- asNamespace("easyRasch2")
X <- as.matrix(phq9[, paste0("q", 1:9)])
storage.mode(X) <- "integer"
m <- max(X) + 1L
G <- outer(seq_len(m), seq_len(m), function(a, b) as.numeric(b > a))

r <- RMlocdepGammaSlope(X, pairs = c("q1", "q2"), seed = 1,
                        output = "dataframe")
j <- match(r$rest_excludes, colnames(X))
i <- setdiff(c(1L, 2L), j)
d <- r$strength
mi <- m - 1L
local_or <- exp(2 * d / mi)
Q <- (local_or - 1) / (local_or + 1)
cat(sprintf("i = %s, j = %s, d = %.3f, local OR = %.2f, Yule's Q = %.3f\n",
            colnames(X)[i], colnames(X)[j], d, local_or, Q))

set.seed(20261214)
pool0 <- ns$.wle_theta_pool(X)
R <- 300L

per_stratum <- function(shift) {
  pool <- pool0
  pool$thetas <- pool$thetas + shift
  rows <- lapply(seq_len(R), function(b) {
    Xs <- ns$.lgs_sim(pool, nrow(X), i, j, d)
    z <- rowSums(Xs) - Xs[, j]
    st <- ns$.partgam_one(Xs[, i], Xs[, j], z, m, G, t(G), strata = TRUE)
    lev <- seq.int(min(z), max(z))
    cats_i <- vapply(lev, function(l) length(unique(Xs[z == l, i])), 1L)
    cats_j <- vapply(lev, function(l) length(unique(Xs[z == l, j])), 1L)
    data.frame(rest = lev, n = st$n_k, gamma = st$gamma_k,
               w = st$weight_k, cats_i = cats_i, cats_j = cats_j)
  })
  s <- do.call(rbind, rows)
  out <- do.call(rbind, lapply(split(s, s$rest), function(d) {
    g <- d$gamma[is.finite(d$gamma)]
    data.frame(
      rest = d$rest[1], n = mean(d$n), pairs = mean(d$w),
      cats_i = mean(d$cats_i[d$n > 0]), cats_j = mean(d$cats_j[d$n > 0]),
      estimable = length(g) / nrow(d),
      mean_gamma = if (length(g)) mean(g) else NA,
      median_gamma = if (length(g)) stats::median(g) else NA,
      p_one = if (length(g)) mean(abs(g) == 1) else NA
    )
  }))
  out$shift <- shift
  out
}

res <- rbind(per_stratum(0), per_stratum(-1.5))
dir.create("dev/ld_shape/results", showWarnings = FALSE)
out <- list(per_stratum = res, d = d, local_or = local_or, Q = Q,
            i = colnames(X)[i], j = colnames(X)[j], R = R, date = Sys.Date())
saveRDS(out, "dev/ld_shape/results/expected_profile_check.rds")
saveRDS(out, paste0("dev/ld_shape/results/expected_profile_check_",
                    format(Sys.Date(), "%Y%m%d"), ".rds"))

for (sh in c(0, -1.5)) {
  cat("\n=== theta shift", sh, "===\n")
  print(res[res$shift == sh & res$n >= 1, -ncol(res)], digits = 2,
        row.names = FALSE)
  ok <- res$shift == sh & is.finite(res$mean_gamma) & res$pairs > 0
  cat("weighted cor(mean gamma, categories of i):",
      round(stats::cov.wt(cbind(res$mean_gamma[ok], res$cats_i[ok]),
                          wt = res$pairs[ok], cor = TRUE)$cor[1, 2], 2), "\n")
}
