## Step 0 of dev/sx2_cml/PLAN.md: algebra, CML vs MML, timing. No simulation
## study, a handful of datasets only.
##
##   0a. mirt's uncollapsed expected tables (return.tables = TRUE, E.org)
##       against the CML formula N_r * P(X_i = x | r) evaluated at mirt's MML
##       item estimates. Then the full statistic: mirt's own collapseCells() on
##       those tables must give mirt's S_X2.
##   0b. The same with CML item estimates: how far CML S-X2 is from mirt's.
##   0c. Timing of the pieces of one conditional-bootstrap draw.
##
## Run from easyRasch2/: Rscript dev/sx2_cml/step0_equivalence.R
## Results: dev/sx2_cml/results/step0.rds (+ dated copy).

suppressMessages({
  library(mirt)
  pkgload::load_all(".", quiet = TRUE)
})
OUT <- "dev/sx2_cml/results"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## ---- data ----------------------------------------------------------------
gen_dich <- function(n, locs, sd = 1.5) {
  th <- rnorm(n, 0, sd)
  d <- (matrix(runif(n * length(locs)), n) <
          plogis(outer(th, locs, "-"))) * 1L
  colnames(d) <- paste0("I", seq_along(locs))
  d
}
# PCM: item location + centred thresholds, as in the null diagnostic set (c)
gen_pcm <- function(n, locs, steps, sd = 1.5) {
  th <- rnorm(n, 0, sd)
  thr <- lapply(locs, function(l) l + steps)
  d <- sapply(thr, function(t) {
    w <- exp(outer(th, 0:length(t)) -
               matrix(c(0, cumsum(t)), n, length(t) + 1L, byrow = TRUE))
    p <- w / rowSums(w)
    cp <- t(apply(p, 1, cumsum))
    rowSums(runif(n) > cp[, -ncol(cp), drop = FALSE])
  })
  colnames(d) <- paste0("I", seq_along(locs))
  d
}
all_cats <- function(d) all(apply(d, 2, function(x) {
  all(tabulate(x + 1L, nbins = max(d) + 1L)[seq_len(max(x) + 1L)] > 0)
}))

## ---- the CML formula ------------------------------------------------------
# Expected counts, score groups 1..K-1 in rows, categories in columns, as in
# mirt's E.org. Structurally impossible cells (P = 0) are NA, as in mirt.
cml_expected <- function(thr, X) {
  K <- sum(lengths(thr))
  r <- rowSums(X)
  Nr <- tabulate(r, nbins = K)[seq_len(K - 1L)]   # scores 1..K-1
  P <- .cond_cat_probs(thr)                        # rows: scores 0..K
  lapply(P, function(Pi) {
    E <- Pi[2:K, , drop = FALSE] * Nr
    E[Pi[2:K, , drop = FALSE] == 0] <- NA
    E
  })
}
observed <- function(X, thr) {
  K <- sum(lengths(thr))
  r <- rowSums(X)
  lapply(seq_len(ncol(X)), function(i) {
    m <- length(thr[[i]])
    O <- matrix(0, K - 1L, m + 1L)
    keep <- r >= 1 & r <= K - 1
    tab <- table(factor(r[keep], 1:(K - 1)), factor(X[keep, i], 0:m))
    O[] <- tab
    O
  })
}
sx2_from <- function(O, E) {
  # mirt's collapsing, so that 0a reproduces mirt end to end
  co <- mirt:::collapseCells(O, E, mincell = 1)
  vapply(seq_along(co$O), function(i) {
    sum((co$O[[i]] - co$E[[i]])^2 / co$E[[i]], na.rm = TRUE)
  }, numeric(1))
}
mirt_thresholds <- function(m) {
  cf <- coef(m, IRTpars = TRUE, simplify = TRUE)$items
  bcols <- grep("^b", colnames(cf))
  lapply(seq_len(nrow(cf)), function(i) {
    b <- unname(cf[i, bcols])
    b[!is.na(b)]
  })
}

## ---- datasets --------------------------------------------------------------
designs <- list(
  dich20_n500  = list(type = "dich", n = 500,  locs = seq(-2, 2, length.out = 20)),
  dich20_n2000 = list(type = "dich", n = 2000, locs = seq(-2, 2, length.out = 20)),
  dich20x_n500 = list(type = "dich", n = 500,  locs = seq(-4, 4, length.out = 20)),
  pcm9_n500    = list(type = "pcm",  n = 500,  locs = seq(-1.5, 1.5, length.out = 9),
                      steps = c(-1.2, 0, 1.2)),
  pcm9_n2000   = list(type = "pcm",  n = 2000, locs = seq(-1.5, 1.5, length.out = 9),
                      steps = c(-1.2, 0, 1.2)),
  pcm5_n250    = list(type = "pcm",  n = 250,  locs = seq(-1, 1, length.out = 5),
                      steps = c(-1.5, -0.5, 0.5, 1.5))
)
REPS <- 3L

res_a <- res_b <- list()
for (nm in names(designs)) {
  ds <- designs[[nm]]
  for (rep in seq_len(REPS)) {
    set.seed(1000 * match(nm, names(designs)) + rep)
    repeat {
      X <- if (ds$type == "dich") gen_dich(ds$n, ds$locs) else
        gen_pcm(ds$n, ds$locs, ds$steps)
      if (all_cats(X)) break
    }
    m <- mirt(as.data.frame(X), 1, itemtype = "Rasch", verbose = FALSE)
    tb <- itemfit(m, fit_stats = "S_X2", return.tables = TRUE)
    fm <- itemfit(m, fit_stats = "S_X2")
    thr_mml <- mirt_thresholds(m)

    # 0a: expected tables
    E_mml <- cml_expected(thr_mml, X)
    O <- observed(X, thr_mml)
    dE <- unlist(Map(function(a, b) abs(a - b), tb$E.org, E_mml))
    dO <- unlist(Map(function(a, b) abs(a - b), tb$O.org, O))
    sx_mml <- sx2_from(O, E_mml)
    res_a[[length(res_a) + 1L]] <- data.frame(
      design = nm, rep = rep, item = seq_len(ncol(X)),
      max_abs_dE = max(dE, na.rm = TRUE),
      max_rel_dE = max(unlist(Map(function(a, b) abs(a - b) / pmax(b, 1e-8),
                                  tb$E.org, E_mml)), na.rm = TRUE),
      na_pattern_same = all(unlist(Map(function(a, b) identical(is.na(a), is.na(b)),
                                       tb$E.org, E_mml))),
      max_abs_dO = max(dO),
      sx2_mirt = fm$S_X2, sx2_formula_mml = sx_mml)

    # 0b: CML estimates
    thr_cml <- .fit_cml_thresholds(X)
    E_cml <- cml_expected(unname(thr_cml), X)
    sx_cml <- sx2_from(O, E_cml)
    cen <- function(t) { u <- unlist(t); u - mean(u) }
    res_b[[length(res_b) + 1L]] <- data.frame(
      design = nm, rep = rep, item = seq_len(ncol(X)),
      sx2_mirt = fm$S_X2, sx2_cml = sx_cml,
      max_thr_diff = max(abs(cen(thr_cml) - cen(thr_mml))))
  }
}
res_a <- do.call(rbind, res_a)
res_b <- do.call(rbind, res_b)

cat("\n== 0a: expected tables, CML formula at mirt's MML estimates ==\n")
print(aggregate(cbind(max_abs_dE, max_rel_dE, max_abs_dO) ~ design, res_a, max),
      digits = 3)
cat("NA pattern identical in all tables:", all(res_a$na_pattern_same), "\n")
cat("max |S-X2 formula - S-X2 mirt|:",
    signif(max(abs(res_a$sx2_formula_mml - res_a$sx2_mirt)), 3), "\n")

cat("\n== 0b: CML vs MML S-X2 (same collapsing rule) ==\n")
res_b$diff <- res_b$sx2_cml - res_b$sx2_mirt
print(do.call(rbind, lapply(split(res_b, res_b$design), function(z) data.frame(
  design = z$design[1], cor = cor(z$sx2_cml, z$sx2_mirt),
  mean_diff = mean(z$diff), max_abs_diff = max(abs(z$diff)),
  mean_sx2 = mean(z$sx2_mirt), max_thr_diff = max(z$max_thr_diff)))),
  digits = 3, row.names = FALSE)

## ---- 0c: timing of one conditional-bootstrap draw -------------------------
# Prototype only: simulate given the observed totals, refit by CML, expected
# and observed tables. Collapsing is left out (a fixed grouping is a cheap
# rowsum on the tables).
time_draw <- function(X, n_draws = 20L) {
  thr <- unname(.fit_cml_thresholds(X))
  K <- sum(lengths(thr))
  r <- rowSums(X)
  keep <- r > 0 & r < K
  rr <- r[keep]
  t_sim <- t_fit <- t_tab <- numeric(n_draws)
  for (b in seq_len(n_draws)) {
    t0 <- proc.time()[["elapsed"]]
    Xb <- .sim_given_totals(thr, rr)
    colnames(Xb) <- colnames(X)
    t1 <- proc.time()[["elapsed"]]
    tb <- tryCatch(unname(.fit_cml_thresholds(Xb)), error = function(e) NULL)
    t2 <- proc.time()[["elapsed"]]
    if (!is.null(tb)) {
      E <- cml_expected(tb, Xb)
      O <- observed(Xb, tb)
      s <- vapply(seq_along(O), function(i) sum((O[[i]] - E[[i]])^2 / E[[i]],
                                                 na.rm = TRUE), numeric(1))
    }
    t3 <- proc.time()[["elapsed"]]
    t_sim[b] <- t1 - t0; t_fit[b] <- t2 - t1; t_tab[b] <- t3 - t2
  }
  c(sim = mean(t_sim), refit = mean(t_fit), tables = mean(t_tab),
    total = mean(t_sim + t_fit + t_tab))
}
set.seed(99)
timing <- do.call(rbind, lapply(names(designs), function(nm) {
  ds <- designs[[nm]]
  repeat {
    X <- if (ds$type == "dich") gen_dich(ds$n, ds$locs) else
      gen_pcm(ds$n, ds$locs, ds$steps)
    if (all_cats(X)) break
  }
  tt <- time_draw(X)
  data.frame(design = nm, t(round(tt, 4)),
             B1000_1core_s = round(1000 * tt[["total"]], 1))
}))
cat("\n== 0c: seconds per draw (mean of 20), container, one core ==\n")
print(timing, row.names = FALSE)

out <- list(res_a = res_a, res_b = res_b, timing = timing,
            mirt = as.character(packageVersion("mirt")),
            psychotools = as.character(packageVersion("psychotools")),
            easyRasch2 = as.character(packageVersion("easyRasch2")),
            date = Sys.Date())
saveRDS(out, file.path(OUT, "step0.rds"))
saveRDS(out, file.path(OUT, paste0("step0_", format(Sys.Date(), "%Y-%m-%d"), ".rds")))
