# Diagnostic for fix 2 of the impact SE (PLAN.md, step 4d).
#
# The impact is F(theta_k, theta_s, p): keep (pooled CML) parameters, split
# (shift CML) parameters and the raw-score distributions of the four cells
# (compared group x DIF group). All three are functions of the same
# persons, so the SE is taken from per-person influence values:
#   L_i = J_k IF_k,i + J_s IF_s,i + dF/dp_c(i)[r_i] / n_c(i)
# with IF = -V x (person's CML score), V the inverse Hessian of each CML,
# J_k and J_s numerical derivatives of F holding p fixed, and dF/dp the
# raw-score part (closed form for the WLE mean and sum score, implicit
# function theorem on the mixture MML for the latent mean). Var(F) is the
# sum over cells of n_c / (n_c - 1) times the sum of squared within-cell
# deviations of L_i (cell sizes fixed by the design).
#
# se_if is compared with the SD of the errors, next to the package SE
# (shifts + person part for sum and WLE since fix 1).
# Cells as crossed_diag.R: k = 5, dich and poly, gamma = 0, n = 500 per
# compared group, shares .5/.5, .3/.7 and 0/1. No cut and no target.
#
# Run from the package root.
#   Container: LANG=C.UTF-8 LC_ALL=C.UTF-8 Rscript \
#     dev/dif_impact_crossed/crossed_diag2.R --cores=4
# Options: --reps=N (default 200), --smoke (3 reps, first two cells).
# Results: dev/dif_impact_crossed/crossed_diag2.rds (+ dated copy).

src <- readLines("dev/dif_impact_crossed/crossed_diag.R")
eval(parse(text = src[seq_len(grep("^t0 <- Sys.time", src)[1L] - 1L)]))
SMOKE2 <- "--smoke" %in% commandArgs(trailingOnly = TRUE)
NCORES <- arg_val("cores", 4L)
REPS <- if (SMOKE2) 3L else arg_val("reps", 200L)

# Per-person CML scores (gradient of .dimp_negll per person), n x np.
cml_person_grad <- function(par, prep, X, focal) {
  u <- .dimp_unpack(par, prep)
  m <- prep$m
  r <- rowSums(X)
  U <- do.call(cbind, lapply(seq_along(m), function(j) {
    outer(X[, j], seq_len(m[j]), `==`) * 1
  }))
  Gf <- matrix(0, nrow(X), prep$P)
  for (k in 1:2) {
    rows <- if (k == 1L) !focal else focal
    if (!any(rows)) next
    esf <- psychotools::elementary_symmetric_functions(
      split(u$psi_g[[k]], prep$item_of), order = 1L)
    E <- esf[[2L]] / esf[[1L]]
    Gf[rows, ] <- U[rows, , drop = FALSE] - E[r[rows] + 1L, , drop = FALSE]
  }
  out <- Gf[, -1L, drop = FALSE]
  if (length(prep$dif_items)) {
    out <- cbind(out, (Gf %*% prep$S) * focal)
  }
  out
}

# Per-raw-score negative log-likelihood of the latent model, (R + 1) vector.
mml_per_r <- function(par, thr_list) {
  grid <- .dimp_mml_grid(thr_list)
  L <- .dimp_mml_L(thr_list, grid)
  lp <- stats::dnorm(grid, par[1L], exp(par[2L]), log = TRUE)
  lp <- lp - (max(lp) + log(sum(exp(lp - max(lp)))))
  M <- sweep(L, 2L, lp, "+")
  mx <- do.call(pmax, as.data.frame(M))
  -(mx + log(rowSums(exp(M - mx))))
}

# dF/dp for one side (keep or split) and estimator, per cell: list over
# compared groups of lists over DIF groups of (R + 1) vectors, giving the
# derivative of that side's group difference Delta.
dDelta_dp <- function(th, eq, cmpres, wc, R) {
  scores <- lapply(1:2, function(g) .dimp_wle_by_score(th[[g]]))
  sums <- list(0:R, if (eq) .dimp_equate(th$ref, th$focal) else 0:R)
  out <- list()
  for (est in c("wle", "sum", "latent")) {
    out[[est]] <- lapply(1:2, function(ci) {
      sgn <- if (ci == 2L) 1 else -1
      wt <- c(1 - wc[ci], wc[ci])
      lat <- cmpres$lat[[ci]]
      lapply(1:2, function(g) {
        if (est == "wle") return(sgn * wt[g] * scores[[g]])
        if (est == "sum") return(sgn * wt[g] * sums[[g]])
        hh <- 1e-4
        gr <- sapply(1:2, function(k) {
          e <- hh * (1:2 == k)
          (mml_per_r(lat$par + e, th[[g]]) - mml_per_r(lat$par - e, th[[g]])) /
            (2 * hh)
        })                                     # (R + 1) x 2
        -sgn * wt[g] * drop(gr %*% lat$vcov1[, 1L])
      })
    })
  }
  out
}

diag2_rep <- function(cell, tr, h = 1e-4) {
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

  nm <- colnames(X); m <- apply(X, 2L, max); R <- sum(m); r <- rowSums(X)
  prc <- lapply(list(!cf, cf), function(cr) lapply(list(!fem, fem), function(gr) {
    rows <- cr & gr
    if (any(rows)) tabulate(r[rows] + 1L, R + 1L) / sum(rows) else numeric(R + 1L)
  }))
  nc <- rowSums(lay$n); wc <- lay$n[, 2L] / nc
  cmpf <- function(th, eq, hess = FALSE) {
    .dimp_compare_mix(th, prc, wc, nc, eq, hessian = hess)
  }
  stats <- .dimp_data_stats(X, fem, m)
  # Keep: pooled CML in the shift parametrisation without shifts.
  prep_k <- .dimp_prep(m, integer(0), stats)
  fk <- .dimp_fit(prep_k, hessian = TRUE)
  par_k <- fk$par
  thk <- function(p) .dimp_par_to_thr(p, prep_k, nm)$ref
  # Split.
  prep_s <- .dimp_prep(m, tr$j, stats)
  fs <- .dimp_fit(prep_s, start = c(par_k, 0), hessian = TRUE)
  par_s <- fs$par
  ths <- function(p) .dimp_par_to_thr(p, prep_s, nm)
  ck <- cmpf(list(ref = thk(par_k), focal = thk(par_k)), FALSE, TRUE)
  cs <- cmpf(ths(par_s), TRUE, TRUE)
  est <- c("sum", "wle", "latent")
  imp <- (ck$group[, "delta"] - cs$group[, "delta"])[est]
  stopifnot(max(abs(imp - e$impact[est])) < 1e-4)

  # Per-person CML scores (check: they sum to the full gradient, near 0).
  Sk <- cml_person_grad(par_k, prep_k, X, fem)
  Ss <- cml_person_grad(par_s, prep_s, X, fem)
  stopifnot(max(abs(colSums(Sk) - .dimp_grad(par_k, prep_k))) < 1e-6,
            max(abs(colSums(Ss) - .dimp_grad(par_s, prep_s))) < 1e-6)
  IFk <- -Sk %*% fk$vcov
  IFs <- -Ss %*% fs$vcov

  # J_k, J_s: derivatives of F with p fixed.
  dk <- function(p) cmpf(list(ref = thk(p), focal = thk(p)), FALSE)$group[est, "delta"]
  ds <- function(p) cmpf(ths(p), TRUE)$group[est, "delta"]
  Jk <- sapply(seq_along(par_k), function(q) {
    u <- h * (seq_along(par_k) == q); (dk(par_k + u) - dk(par_k - u)) / (2 * h)
  })
  Js <- sapply(seq_along(par_s), function(q) {
    u <- h * (seq_along(par_s) == q); -(ds(par_s + u) - ds(par_s - u)) / (2 * h)
  })
  # Raw-score part: keep minus split.
  pk <- dDelta_dp(list(ref = thk(par_k), focal = thk(par_k)), FALSE, ck, wc, R)
  ps <- dDelta_dp(ths(par_s), TRUE, cs, wc, R)
  cell <- (cf + 1L) * 10L + (fem + 1L)
  se_if <- vapply(est, function(es) {
    Lp <- numeric(length(r))
    for (ci in 1:2) for (g in 1:2) {
      rows <- (cf == (ci == 2L)) & (fem == (g == 2L))
      if (!any(rows)) next
      Lp[rows] <- (pk[[es]][[ci]][[g]][r[rows] + 1L] -
                     ps[[es]][[ci]][[g]][r[rows] + 1L]) / sum(rows)
    }
    L <- drop(IFk %*% Jk[es, ]) + drop(IFs %*% Js[es, ]) + Lp
    v <- 0
    for (cc in unique(cell)) {
      x <- L[cell == cc]
      if (length(x) > 1L) v <- v + length(x) / (length(x) - 1) * sum((x - mean(x))^2)
    }
    sqrt(v)
  }, numeric(1L))
  # The same without the parameter parts (should equal the person part).
  se_p_only <- vapply(est, function(es) {
    v <- 0
    for (ci in 1:2) for (g in 1:2) {
      rows <- (cf == (ci == 2L)) & (fem == (g == 2L))
      if (sum(rows) < 2L) next
      x <- (pk[[es]][[ci]][[g]] - ps[[es]][[ci]][[g]])[r[rows] + 1L]
      v <- v + stats::var(x) / sum(rows)
    }
    sqrt(v)
  }, numeric(1L))
  data.frame(estimator = est, impact = unname(imp),
             target = unname(tr$impact[est]),
             se_pkg = unname(e$se_impact[est]), se_if = unname(se_if),
             se_p_only = unname(se_p_only))
}

if (SMOKE2) cells <- cells[1:2, ]
t0 <- Sys.time()
reps <- lapply(seq_len(nrow(cells)), function(i) {
  cell <- as.list(cells[i, ])
  tr <- diag_truth(cell)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(20261210L + i)  # same samples as crossed_diag.R
  s <- .Random.seed
  streams <- vector("list", REPS)
  for (rr in seq_len(REPS)) { s <- parallel::nextRNGStream(s); streams[[rr]] <- s }
  out <- parallel::mclapply(seq_len(REPS), function(rr) {
    assign(".Random.seed", streams[[rr]], envir = globalenv())
    tryCatch(cbind(rep = rr, suppressWarnings(diag2_rep(cell, tr))),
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
  data.frame(type = x$type[1], p_A = x$p_A[1], estimator = x$estimator[1],
             reps = nrow(x), sd_err = stats::sd(err),
             se_pkg = mean(x$se_pkg), se_if = mean(x$se_if),
             ratio_pkg = mean(x$se_pkg) / stats::sd(err),
             ratio_if = mean(x$se_if) / stats::sd(err),
             cov_pkg = cov(err, x$se_pkg), cov_if = cov(err, x$se_if))
}))
rownames(summ) <- NULL
if (!SMOKE2) {
  out <- list(summary = summ, per_rep = per_rep, reps = REPS, cores = NCORES,
              run_time = Sys.time() - t0, date = Sys.Date(),
              session = utils::sessionInfo())
  saveRDS(out, file.path(out_dir, "crossed_diag2.rds"))
  saveRDS(out, file.path(out_dir, sprintf("crossed_diag2_%s.rds",
                                          format(Sys.Date(), "%Y-%m-%d"))))
}
print(summ, digits = 3)
if (SMOKE2) print(per_rep, digits = 3)
message("Done in ", format(Sys.time() - t0))
