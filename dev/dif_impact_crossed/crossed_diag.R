# Diagnostic for the impact SE with compare_var (PLAN.md, step 4b).
#
# Step 4 showed the impact interval too narrow at equal shares. The
# package's SE is the delta method on the shifts only. Per replication this
# script also computes:
#   se_full:   delta method on all split-model parameters (full V), split
#              side only (keep's pooled parameters held at their estimate).
#   se_person: person sampling given the parameters. Sum score and WLE mean:
#              the impact is the difference between the compared groups of
#              share-weighted cell means of D = score_keep - score_split, so
#              var = sum over compared groups and DIF cells of
#              w^2 var_cell(D) / n_cell (cell sizes fixed by the design).
#              Not defined for the latent mean (NA).
#   imp_oracle: the impact at the true parameters (keep = the pooled
#              parameters CML converges to, split = the true ones) on the
#              same sample. Its SD over replications is the person-sampling
#              part alone, a check on se_person that needs no formula.
# Cells: k = 5, dich and poly, gamma = 0, n = 500 per compared group,
# shares .5/.5, .3/.7 and 0/1 (control). No cut and no target, so only the
# impact is estimated.
#
# Run from the package root.
#   Container: LANG=C.UTF-8 LC_ALL=C.UTF-8 Rscript \
#     dev/dif_impact_crossed/crossed_diag.R --cores=4
# Options: --reps=N (default 200).
# Results: dev/dif_impact_crossed/crossed_diag.rds (+ dated copy).

# Helpers from crossed_sim.R (everything before its run block; it also
# parses the command line, so the settings here are read after it).
src <- readLines("dev/dif_impact_crossed/crossed_sim.R")
eval(parse(text = src[seq_len(grep("^# Grid", src)[1L] - 2L)]))
NCORES <- arg_val("cores", 4L)
REPS <- arg_val("reps", 200L)
out_dir <- "dev/dif_impact_crossed"

diag_truth <- function(cell) {
  tr <- truth_c(cell)
  mom <- lapply(1:2, function(ci) lapply(1:2, function(g) {
    if (tr$lay$n[ci, g] > 0) c(tr$lay$mu[ci, g], 1)
  }))
  tr$thr_keep <- .dimp_project_mix(tr$thr, list(n = rowSums(tr$lay$n),
                                                share = tr$share),
                                   mom, se = FALSE)$thr_keep
  tr
}

diag_rep <- function(cell, tr, h = 1e-3) {
  lay <- tr$lay
  cf <- rep(c(FALSE, TRUE), rowSums(lay$n))
  fem <- unlist(lapply(1:2, function(ci) rep(c(FALSE, TRUE), lay$n[ci, ])))
  mu <- unlist(lapply(1:2, function(ci) rep(lay$mu[ci, ], lay$n[ci, ])))
  theta <- stats::rnorm(length(mu), mu, 1)
  X <- matrix(0L, length(theta), cell$k,
              dimnames = list(NULL, names(tr$thr$ref)))
  X[!fem, ] <- sim_resp(theta[!fem], tr$thr$ref)
  X[fem, ] <- sim_resp(theta[fem], tr$thr$focal)
  cmp <- list(cfocal = cf, cell_n = lay$n,
              labels = list(dif = c("men", "women"), cmp = c("A", "B")))
  e <- .dimp_estimate(X, fem, tr$j, NULL, "sum", NULL, cmp = cmp)

  # Rebuild the pieces as in .dimp_estimate().
  nm <- colnames(X); m <- apply(X, 2L, max); R <- sum(m); r <- rowSums(X)
  prc <- lapply(list(!cf, cf), function(cr) lapply(list(!fem, fem), function(gr) {
    rows <- cr & gr
    if (any(rows)) tabulate(r[rows] + 1L, R + 1L) / sum(rows) else numeric(R + 1L)
  }))
  nc <- rowSums(lay$n); wc <- lay$n[, 2L] / nc
  dl <- function(th, eq) {
    .dimp_compare_mix(th, prc, wc, nc, eq, hessian = FALSE)$group[, "delta"]
  }
  pooled <- .cml_fit(X, model = "pcm", hessian = FALSE, check = FALSE)
  thr_keep <- .center_thresholds(
    .cml_threshold_summary(pooled, X, se = FALSE)$thr_list)
  stats <- .dimp_data_stats(X, fem, m)
  prep <- .dimp_prep(m, tr$j, stats)
  fit <- .dimp_fit(prep, start = c(unname(stats::coef(pooled)), 0),
                   hessian = TRUE)
  par <- fit$par; np <- length(par)
  thr <- .dimp_par_to_thr(par, prep, nm)
  keep_d <- dl(list(ref = thr_keep, focal = thr_keep), FALSE)
  split_d <- dl(thr, TRUE)
  imp <- keep_d - split_d
  stopifnot(max(abs(imp - e$impact[names(imp)])) < 1e-6)

  G <- matrix(0, 3L, np, dimnames = list(names(imp), NULL))
  for (p in seq_len(np)) {
    u <- h * (seq_len(np) == p)
    G[, p] <- (dl(.dimp_par_to_thr(par + u, prep, nm), TRUE) -
                 dl(.dimp_par_to_thr(par - u, prep, nm), TRUE)) / (2 * h)
  }
  se_full <- sqrt(pmax(rowSums((G %*% fit$vcov) * G), 0))

  # Person sampling, sum score and WLE mean.
  wk <- .dimp_wle_by_score(thr_keep)
  wr <- .dimp_wle_by_score(thr$ref); wf <- .dimp_wle_by_score(thr$focal)
  eq <- .dimp_equate(thr$ref, thr$focal)
  D <- list(sum = r - ifelse(fem, eq[r + 1L], r),
            wle = wk[r + 1L] - ifelse(fem, wf[r + 1L], wr[r + 1L]))
  se_person <- vapply(D, function(d) {
    v <- 0
    for (ci in 1:2) for (g in 1:2) {
      rows <- (cf == (ci == 2L)) & (fem == (g == 2L))
      if (sum(rows) < 2L) next
      w <- if (g == 2L) wc[ci] else 1 - wc[ci]
      v <- v + w^2 * stats::var(d[rows]) / sum(rows)
    }
    sqrt(v)
  }, numeric(1L))

  imp_oracle <- dl(list(ref = tr$thr_keep, focal = tr$thr_keep), FALSE) -
    dl(tr$thr, TRUE)
  est <- c("sum", "wle", "latent")
  data.frame(estimator = est, impact = unname(imp[est]),
             target = unname(tr$impact[est]),
             se_pkg = unname(e$se_impact[est]), se_full = unname(se_full[est]),
             se_person = unname(c(se_person, latent = NA)[est]),
             imp_oracle = unname(imp_oracle[est]))
}

cells <- expand.grid(type = c("dich", "poly"), k = 5L, d = 1, gamma = 0,
                     mu_B = 0.5, n = 500L, cut = 0.5, sh = 1:3,
                     stringsAsFactors = FALSE)
cells$p_A <- c(0.5, 0.3, 0)[cells$sh]
cells$p_B <- c(0.5, 0.7, 1)[cells$sh]
cells$sh <- NULL

t0 <- Sys.time()
reps <- lapply(seq_len(nrow(cells)), function(i) {
  cell <- as.list(cells[i, ])
  tr <- diag_truth(cell)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(20261210L + i)
  s <- .Random.seed
  streams <- vector("list", REPS)
  for (rr in seq_len(REPS)) { s <- parallel::nextRNGStream(s); streams[[rr]] <- s }
  out <- parallel::mclapply(seq_len(REPS), function(rr) {
    assign(".Random.seed", streams[[rr]], envir = globalenv())
    tryCatch(cbind(rep = rr, suppressWarnings(diag_rep(cell, tr))),
             error = function(e) conditionMessage(e))
  }, mc.cores = NCORES, mc.preschedule = FALSE)
  err <- !vapply(out, is.data.frame, TRUE)
  message(sprintf("cell %d/%d done (%s), errors: %d", i, nrow(cells),
                  format(Sys.time() - t0, digits = 3), sum(err)))
  if (any(err)) print(unique(unlist(out[err])))
  cbind(cells[rep(i, 3L * sum(!err)), ], do.call(rbind, out[!err]),
        row.names = NULL)
})
per_rep <- do.call(rbind, reps)

cov <- function(err, se) mean(abs(err) <= 1.96 * se)
summ <- do.call(rbind, lapply(split(per_rep, list(per_rep$type, per_rep$p_A,
                                                  per_rep$estimator),
                                    drop = TRUE), function(x) {
  err <- x$impact - x$target
  se_fp <- sqrt(x$se_full^2 + x$se_person^2)
  se_dp <- sqrt(x$se_pkg^2 + x$se_person^2)
  data.frame(type = x$type[1], p_A = x$p_A[1], estimator = x$estimator[1],
             reps = nrow(x), sd_err = stats::sd(err),
             sd_oracle = stats::sd(x$imp_oracle),
             se_pkg = mean(x$se_pkg), se_full = mean(x$se_full),
             se_person = mean(x$se_person),
             ratio_pkg = mean(x$se_pkg) / stats::sd(err),
             ratio_full = mean(x$se_full) / stats::sd(err),
             ratio_shift_person = mean(se_dp) / stats::sd(err),
             ratio_full_person = mean(se_fp) / stats::sd(err),
             cov_pkg = cov(err, x$se_pkg),
             cov_shift_person = cov(err, se_dp),
             cov_full_person = cov(err, se_fp))
}))
rownames(summ) <- NULL
out <- list(summary = summ, per_rep = per_rep, reps = REPS, cores = NCORES,
            run_time = Sys.time() - t0, date = Sys.Date(),
            session = utils::sessionInfo())
saveRDS(out, file.path(out_dir, "crossed_diag.rds"))
saveRDS(out, file.path(out_dir, sprintf("crossed_diag_%s.rds",
                                        format(Sys.Date(), "%Y-%m-%d"))))
print(summ, digits = 3)
message("Done in ", format(out$run_time))
