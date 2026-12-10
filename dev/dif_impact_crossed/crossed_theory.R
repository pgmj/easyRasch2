# DIF variable crossed with the comparison variable (dev/dif_impact_crossed/PLAN.md).
#
# The DIF is by gender (men = reference, women = focal: the DIF item is harder
# for women by d). The comparison is between groups A and B, with a share of
# women p_A and p_B. Four latent cells, theta ~ N(mu_g + gamma * female, 1),
# mu_A = 0, mu_B = mu_B. The target is the A-B difference of the true means,
#   Delta = mu_B + gamma * (p_B - p_A).
#
# Population values, as in Study 1 (dif_impact_theory.R): nothing is
# simulated, every fit is made to expected sufficient statistics.
#   keep:   pooled CML item parameters.
#   remove: the DIF item dropped.
#   split:  the DIF item gets a women-specific shift (CML, men and women as the
#           two groups, each pooled over A and B). Men are scored with the
#           reference parameters, women with the focal ones.
# Estimators of Delta: latent mean (CML items fixed, one normal per A/B group
# fitted by MML to that group's raw scores, scored by gender under split) and
# WLE mean. The sum score is left out: under split it needs equating within
# each A/B group by gender, which is not what the question is about.
# Impact = estimate at d minus the same strategy's estimate at d = 0.
# SE = sampling part (MML Hessian per person / n) + delta method on the CML
# parameters, as in Study 1.
#
# Run from the package root.
#   Smoke (container): Rscript dev/dif_impact_crossed/crossed_theory.R --smoke --cores=4
#   Full (host):       LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript \
#     dev/dif_impact_crossed/crossed_theory.R --cores=10 \
#     > dev/dif_impact_crossed/crossed_theory.log 2>&1 &
# Results: dev/dif_impact_crossed/crossed_results.rds (+ dated copy).

args <- commandArgs(trailingOnly = TRUE)
SMOKE <- "--smoke" %in% args
cores_arg <- sub("^--cores=", "", grep("^--cores=", args, value = TRUE))
NCORES <- if (length(cores_arg)) as.integer(cores_arg) else if (SMOKE) 4L else 10L

source("dev/dif_impact_theory.R")   # functions only (its run block is guarded)
out_dir <- "dev/dif_impact_crossed"

# Raw-score distribution and category totals per person for a mixture of
# normal cells: w = weights, mu = means.
mix_stats <- function(thr_list, w, mu) {
  st <- Map(function(m) pop_stats(thr_list, m, 1), mu)
  list(pr = Reduce(`+`, Map(function(s, wi) wi * s$pr, st, w)),
       ctot = Reduce(`+`, Map(function(s, wi) wi * s$ctot, st, w)))
}

# Latent mean of one A/B group under a scoring that may differ by gender.
# thr_m, thr_f: item parameters used to score men and women; pr_m, pr_f:
# their true raw-score distributions on the scored items; p: share of women.
mml_fit_g <- function(thr_m, thr_f, pr_m, pr_f, p, start = c(0, 0),
                      hessian = TRUE) {
  L <- rbind(mml_L(thr_m), mml_L(thr_f))
  pr <- c((1 - p) * pr_m, p * pr_f)
  opt <- stats::optim(start, mml_negll, L = L, pr = pr, method = "BFGS",
                      control = list(reltol = 1e-15, maxit = 2000L))
  v <- NA_real_
  if (hessian) {
    H <- stats::optimHess(opt$par, mml_negll, L = L, pr = pr)
    v <- solve(H)[1L, 1L]
  }
  list(mu = opt$par[1L], sd = exp(opt$par[2L]), par = opt$par, var_mu = v)
}

# Both estimators for both A/B groups. thr: list(ref, focal) scoring for men
# and women; prs: list(A = list(m, f), B = list(m, f)) true raw-score
# distributions; p: c(A, B) shares of women.
compare_groups <- function(thr, prs, p, start = NULL, hessian = TRUE) {
  if (is.null(start)) start <- list(c(0, 0), c(0, 0))
  w_m <- wle_by_score(thr$ref); w_f <- wle_by_score(thr$focal)
  wle <- lapply(1:2, function(g) {
    pm <- prs[[g]]$m; pf <- prs[[g]]$f
    mn <- (1 - p[g]) * sum(pm * w_m) + p[g] * sum(pf * w_f)
    v <- (1 - p[g]) * sum(pm * (w_m - mn)^2) + p[g] * sum(pf * (w_f - mn)^2)
    c(mean = mn, var = v)
  })
  lat <- lapply(1:2, function(g) {
    mml_fit_g(thr$ref, thr$focal, prs[[g]]$m, prs[[g]]$f, p[g], start[[g]],
              hessian)
  })
  list(wle = c(delta = wle[[2]][["mean"]] - wle[[1]][["mean"]],
               var_A = wle[[1]][["var"]], var_B = wle[[2]][["var"]],
               sd_pooled = sqrt((wle[[1]][["var"]] + wle[[2]][["var"]]) / 2)),
       latent = c(delta = lat[[2]]$mu - lat[[1]]$mu,
                  var_A = lat[[1]]$var_mu, var_B = lat[[2]]$var_mu,
                  sd_pooled = sqrt((lat[[1]]$sd^2 + lat[[2]]$sd^2) / 2)),
       start = lapply(lat, `[[`, "par"))
}

param_se_g <- function(fit, prep, names, prs, p, base, h = 1e-4) {
  np <- length(fit$par)
  f <- function(par) {
    gc <- compare_groups(par_to_thr(par, prep, names), prs, p,
                         start = base$start, hessian = FALSE)
    c(wle = gc$wle[["delta"]], latent = gc$latent[["delta"]])
  }
  G <- matrix(0, 2L, np, dimnames = list(c("wle", "latent"), NULL))
  for (q in seq_len(np)) {
    e <- numeric(np); e[q] <- h
    G[, q] <- (f(fit$par + e) - f(fit$par - e)) / (2 * h)
  }
  total <- sqrt(pmax(diag(G %*% fit$vcov %*% t(G)), 0))
  nd <- length(prep$dif_items)
  dshift <- if (nd) G[, prep$P] else c(wle = 0, latent = 0)
  list(total = total, dshift = dshift)
}

# One setting at DIF size d (d = 0 gives the counterfactual).
strategies_crossed <- function(thr_true, j, d, s) {
  thr_f <- thr_true; thr_f[[j]] <- thr_f[[j]] + d
  p <- c(s$p_A, s$p_B); mu <- c(0, s$mu_B); n <- c(s$n_A, s$n_B)
  # True raw-score distributions per A/B group and gender, on all items and
  # without the DIF item.
  prs_all <- lapply(1:2, function(g) list(
    m = pop_stats(thr_true, mu[g], 1)$pr,
    f = pop_stats(thr_f, mu[g] + s$gamma, 1)$pr))
  prs_red <- lapply(1:2, function(g) list(
    m = pop_stats(thr_true[-j], mu[g], 1)$pr,
    f = pop_stats(thr_f[-j], mu[g] + s$gamma, 1)$pr))
  # CML statistics per gender, pooled over A and B (per person, n_gender).
  n_m <- sum(n * (1 - p)); n_f <- sum(n * p)
  w_m <- n * (1 - p) / n_m
  w_f <- if (n_f > 0) n * p / n_f else c(0.5, 0.5)
  gstats <- function(tt, tf) list(
    mix_stats(tt, w_m, mu), mix_stats(tf, w_f, mu + s$gamma))
  st_all <- gstats(thr_true, thr_f)
  st_red <- gstats(thr_true[-j], thr_f[-j])
  m <- lengths(thr_true); nm <- names(thr_true)
  defs <- list(
    keep = list(prep = make_prep(m, integer(0), st_all, c(n_m, n_f)),
                names = nm, prs = prs_all),
    remove = list(prep = make_prep(m[-j], integer(0), st_red, c(n_m, n_f)),
                  names = nm[-j], prs = prs_red),
    split = list(prep = make_prep(m, j, st_all, c(n_m, n_f)),
                 names = nm, prs = prs_all))
  if (n_f == 0) defs$split <- NULL
  lapply(defs, function(df) {
    fit <- fit_prep(df$prep)
    thr <- par_to_thr(fit$par, df$prep, df$names)
    gc <- compare_groups(thr, df$prs, p)
    ps <- param_se_g(fit, df$prep, df$names, df$prs, p, gc)
    list(fit = fit, gc = gc, ps = ps)
  })
}

run_crossed <- function(s) {
  sc <- make_scale(s$type, s$k)
  j <- pick_item(sc$loc, s$position)
  at_d <- strategies_crossed(sc$thr, j, s$d, s)
  at_0 <- strategies_crossed(sc$thr, j, 0, s)
  n <- c(s$n_A, s$n_B)
  target <- s$mu_B + s$gamma * (s$p_B - s$p_A)
  rows <- list()
  for (strat in names(at_d)) for (est in c("wle", "latent")) {
    a <- at_d[[strat]]$gc[[est]]; b <- at_0[[strat]]$gc[[est]]
    se_samp <- sqrt(a[["var_A"]] / n[1] + a[["var_B"]] / n[2])
    se_par <- at_d[[strat]]$ps$total[[est]]
    rows[[length(rows) + 1L]] <- data.frame(
      strategy = strat, estimator = est, target = target,
      delta_d = a[["delta"]], delta_0 = b[["delta"]],
      impact = a[["delta"]] - b[["delta"]],
      se_samp = se_samp, se_param = se_par,
      se_total = sqrt(se_samp^2 + se_par^2),
      sd_pooled = a[["sd_pooled"]],
      dshift = at_d[[strat]]$ps$dshift[[est]],
      conv = at_d[[strat]]$fit$conv)
  }
  out <- do.call(rbind, rows)
  out$se_total_smd <- out$se_total / out$sd_pooled
  out$bias_in_se <- out$impact / out$se_total
  cbind(as.data.frame(s)[rep(1L, nrow(out)), , drop = FALSE],
        item_loc = sc$loc[j], out, row.names = NULL)
}

# ---------------------------------------------------------------------------
# Grid
# ---------------------------------------------------------------------------
shares <- data.frame(p_A = c(0.5, 0.2, 0.3, 0.1, 0),
                     p_B = c(0.5, 0.2, 0.7, 0.9, 1))
grid <- merge(
  expand.grid(type = c("dich", "poly"), k = c(5L, 20L),
              position = c("central", "offtarget"), d = c(0.5, 1.2),
              gamma = c(0, -0.5), mu_B = 0.5, n_A = 500, n_B = 500,
              stringsAsFactors = FALSE),
  shares)
if (SMOKE) grid <- grid[grid$type == "dich" & grid$k == 5 &
                          grid$position == "central" & grid$d == 1.2 &
                          grid$gamma == 0, ]
settings <- split(grid, seq_len(nrow(grid)))
cat(nrow(grid), "settings on", NCORES, "cores\n")

t0 <- Sys.time()
res <- parallel::mclapply(settings, function(s) {
  tryCatch(run_crossed(as.list(s)),
           error = function(e) cbind(s, error = conditionMessage(e)))
}, mc.cores = NCORES, mc.preschedule = FALSE)
ok <- vapply(res, function(x) !"error" %in% names(x), TRUE)
if (any(!ok)) { message(sum(!ok), " settings failed"); print(do.call(rbind, res[!ok])) }
out <- list(results = do.call(rbind, res[ok]), grid = grid,
            run_time = Sys.time() - t0, date = Sys.Date(),
            session = utils::sessionInfo())
stem <- if (SMOKE) "crossed_smoke" else "crossed_results"
saveRDS(out, file.path(out_dir, paste0(stem, ".rds")))
saveRDS(out, file.path(out_dir, sprintf("%s_%s.rds", stem, format(Sys.Date(), "%Y-%m-%d"))))
message("Done in ", format(out$run_time))
