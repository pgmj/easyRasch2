# Coverage of the RMdifImpact() intervals after the batch 2 review fixes
# (dev/code-review/uncommitted-2026-12/batch2-dif-impact.md, DS1 and DS2):
#   - DS1: per-item impact SEs from influence values (keep-q refit in place
#     of the pooled fit), instead of |impact_q / d_q| x SE(d_q).
#   - DS2: projection SE by the delta method on all split-model parameters
#     and the cell moments (with their dependence on the item parameters),
#     instead of the shifts only.
# Same as crossed_sim2.R (PLAN.md, step 4e: grid, targets, seeds scheme),
# with two DIF items instead of one, so that per-item impacts exist:
#   - the central item, d = 1, and the item nearest to location 1, d = 0.6
#     (same direction, harder for women);
#   - per-item targets: keep item q common and the other split, in the
#     population at the sample design, minus split (population values);
#   - output stem crossed_sim3; seeds 20261210 + cell.
# This run supersedes crossed_sim2.R, which tests the projection SE that DS2
# replaced.
#
# The DIF is by gender (men = reference, women = focal: two items harder for
# women, see above). The comparison is between groups A and B with a
# share of women p_A and p_B. Four latent cells, theta ~ N(mu_c + gamma *
# female, 1), mu_A = 0, mu_B = 0.5. Cell sizes are fixed: n per compared
# group, round(p * n) women.
#
# Per replication: .dimp_estimate(), the code RMdifImpact() runs, with
# cmp = the A/B groups, a sum-score cut and a target population (n = 1000
# per compared group, shares of women .2 and .8, or 0 and 1 when the design
# has those shares).
#
# Targets (population values, nothing simulated):
#   impact:     keep - split between A and B per estimator, from
#               .dimp_project_mix() at the true parameters, the true cell
#               moments and the sample sizes and shares.
#   projection: the same in the target population.
#   items:      per DIF item q, keep q common (the other DIF item split)
#               minus split, between A and B, at the sample design.
#   rates:      the rates of the fitted rule (rebuilt from the reported
#               lowest raw scores) under the true item parameters and the
#               true cells, per compared group, with the sample shares and
#               with the target shares (as step 3c, dif_impact_ext_sim_3c.R).
# The intervals of the package (impact: influence values; the rest:
# delta method).
#
# Seeds: one L'Ecuyer-CMRG stream per replication, derived from
# 20261210 + cell, so the results do not depend on the core count.
#
# Run from the package root.
#   Smoke (container): LANG=C.UTF-8 LC_ALL=C.UTF-8 Rscript \
#     dev/dif_impact_crossed/crossed_sim3.R --smoke --cores=4
#   Full (host, 48 cells; run time: see PLAN.md, from the smoke test):
#     LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript \
#     dev/dif_impact_crossed/crossed_sim3.R --cores=10 \
#     > dev/dif_impact_crossed/crossed_sim3.log 2>&1 &
# Options: --reps=N (default 500). Restarts skip finished cells (one file
# per cell in crossed_sim3_cells/).
# Results: dev/dif_impact_crossed/crossed_sim3.rds (+ dated copy).

args <- commandArgs(trailingOnly = TRUE)
SMOKE <- "--smoke" %in% args
arg_val <- function(name, default) {
  v <- sub(paste0("^--", name, "="), "",
           grep(paste0("^--", name, "="), args, value = TRUE))
  if (length(v)) as.integer(v) else default
}
NCORES <- arg_val("cores", if (SMOKE) 4L else 10L)
REPS <- arg_val("reps", if (SMOKE) 8L else 500L)

suppressMessages(devtools::load_all(".", quiet = TRUE))  # package internals
out_dir <- "dev/dif_impact_crossed"

# Target population. A design with an empty cell (shares 0 and 1) keeps its
# shares, since the package cannot project to a cell without respondents.
# A design with equal shares projects to equal shares.
TARGET_C <- list(n = c(1000, 1000), share = c(0.2, 0.8))
target_for <- function(lay) {
  sh <- lay$n[, 2L] / rowSums(lay$n)
  if (any(lay$n == 0L)) {
    list(n = TARGET_C$n, share = sh)
  } else if (isTRUE(all.equal(sh[1L], sh[2L]))) {
    list(n = TARGET_C$n, share = c(0.5, 0.5))
  } else TARGET_C
}

make_scale <- function(type, k) {
  if (type == "dich") {
    loc <- seq(-2, 2, length.out = k)
    thr <- as.list(loc)
  } else {
    loc <- seq(-1.5, 1.5, length.out = k)
    thr <- lapply(loc, function(l) l + c(-1, 0, 1))
  }
  names(thr) <- sprintf("I%02d", seq_len(k))
  list(thr = thr, loc = loc)
}

# Responses of persons with abilities theta to items thr_list.
sim_resp <- function(theta, thr_list) {
  X <- vapply(thr_list, function(thr) {
    p <- .dimp_cat_probs(thr, theta)
    cp <- t(apply(p, 1L, cumsum))
    u <- stats::runif(length(theta))
    as.integer(rowSums(u > cp[, -ncol(cp), drop = FALSE]))
  }, integer(length(theta)))
  if (!is.matrix(X)) X <- matrix(X, nrow = length(theta))
  colnames(X) <- names(thr_list)
  X
}

# Cell layout: rows compared group (A, B), columns DIF group (men, women).
cell_layout <- function(cell) {
  nw <- round(c(cell$p_A, cell$p_B) * cell$n)
  list(n = rbind(c(cell$n - nw[1], nw[1]), c(cell$n - nw[2], nw[2])),
       mu = rbind(c(0, cell$gamma), c(cell$mu_B, cell$mu_B + cell$gamma)))
}

rule_from_cuts <- function(cuts, R) {
  r <- 0:R
  out <- list()
  for (st in c("keep", "split")) for (g in c("ref", "focal")) {
    out[[st]][[g]] <- r >= cuts[[paste(st, g, sep = ".")]]
  }
  out
}

# Per-item impacts in the population at the sample design: for each DIF item
# q, the shift CML with q common and the other DIF items split, fitted to the
# expected statistics of the split model (as .dimp_project_mix() fits the
# pooled model), compared with the split model itself. Rows: items in the
# order of j; columns: latent, wle, sum.
item_truth <- function(thr, j, n, share, mom) {
  wc <- lapply(1:2, function(ci) c(1 - share[ci], share[ci]) * n[ci])
  R <- sum(lengths(thr$ref))
  prc <- lapply(1:2, function(ci) lapply(1:2, function(g) {
    if (wc[[ci]][g] > 0) {
      .dimp_pop_stats(thr[[g]], mom[[ci]][[g]][1L], mom[[ci]][[g]][2L])
    } else {
      list(pr = numeric(R + 1L), ctot = numeric(R))
    }
  }))
  stats <- lapply(1:2, function(g) {
    list(ctot = wc[[1L]][g] * prc[[1L]][[g]]$ctot +
           wc[[2L]][g] * prc[[2L]][[g]]$ctot,
         ptot = wc[[1L]][g] * prc[[1L]][[g]]$pr +
           wc[[2L]][g] * prc[[2L]][[g]]$pr)
  })
  pr_only <- lapply(prc, function(x) lapply(x, `[[`, "pr"))
  cmp_at <- function(th) {
    .dimp_compare_mix(th, pr_only, share, n, equate = TRUE, hessian = FALSE,
                      sample_var = FALSE)$group[, "delta"]
  }
  d_split <- cmp_at(thr)
  m <- lengths(thr$ref)
  conv <- TRUE
  imp <- t(vapply(seq_along(j), function(q) {
    prep_q <- .dimp_prep(m, j[-q], stats)
    fq <- .dimp_fit(prep_q, hessian = FALSE, reltol = 1e-15, maxit = 10000L)
    if (fq$convergence != 0L) conv <<- FALSE
    cmp_at(.dimp_par_to_thr(fq$par, prep_q, names(thr$ref))) - d_split
  }, numeric(3L)))
  rownames(imp) <- names(thr$ref)[j]
  list(impact = imp, convergence = conv)
}

truth_c <- function(cell) {
  sc <- make_scale(cell$type, cell$k)
  j1 <- which.min(abs(sc$loc))
  j2 <- setdiff(order(abs(sc$loc - 1)), j1)[1L]
  j <- sort(c(j1, j2))
  dj <- ifelse(j == j1, cell$d, cell$d2)
  thr <- .dimp_with_shifts(list(ref = sc$thr, focal = sc$thr), j, dj)
  lay <- cell_layout(cell)
  mom <- lapply(1:2, function(ci) lapply(1:2, function(g) {
    if (lay$n[ci, g] > 0) c(lay$mu[ci, g], 1)
  }))
  share <- lay$n[, 2L] / rowSums(lay$n)
  smp <- .dimp_project_mix(thr, list(n = rowSums(lay$n), share = share), mom,
                           se = FALSE)
  target <- target_for(lay)
  tgt <- .dimp_project_mix(thr, target, mom, se = FALSE)
  cut_raw <- round(.dimp_moments(sc$thr, cell$cut)$E)
  pt <- .dimp_rate_parts(thr, j, cut_raw)
  it <- item_truth(thr, j, rowSums(lay$n), share, mom)
  list(thr = thr, j = j, j1 = j1, lay = lay, share = share, target = target,
       cut_raw = cut_raw, pt = pt,
       impact = smp$impact, projection = tgt$impact, items = it$impact,
       conv = smp$convergence && tgt$convergence && it$convergence)
}

# Rates of a fixed rule per compared group at the true parameters.
true_rates <- function(tr, rule, shares) {
  gl <- c("ref", "focal")
  out <- c()
  for (st in c("keep", "split")) for (ci in 1:2) {
    v <- c(prev = 0, fn = 0, fp = 0)
    for (g in 1:2) {
      wt <- if (g == 2L) shares[ci] else 1 - shares[ci]
      if (wt == 0) next
      v <- v + wt * .dimp_rates_one(tr$pt$SP[[gl[g]]], rule[[st]][[gl[g]]],
                                    tr$lay$mu[ci, g], 1, tr$pt$theta_c_sum,
                                    tr$pt$grid)
    }
    out[paste(st, gl[ci], names(v), sep = ".")] <- v
  }
  for (g in gl) for (m in c("prev", "fn", "fp")) {
    out[paste("diff", g, m, sep = ".")] <-
      out[[paste("keep", g, m, sep = ".")]] -
      out[[paste("split", g, m, sep = ".")]]
  }
  out
}

rep_c <- function(cell, tr) {
  lay <- tr$lay
  cf <- rep(c(FALSE, TRUE), rowSums(lay$n))      # compared group B
  fem <- unlist(lapply(1:2, function(ci) {
    rep(c(FALSE, TRUE), lay$n[ci, ])
  }))
  mu <- unlist(lapply(1:2, function(ci) rep(lay$mu[ci, ], lay$n[ci, ])))
  theta <- stats::rnorm(length(mu), mu, 1)
  X <- matrix(0L, length(theta), cell$k, dimnames = list(NULL, names(tr$thr$ref)))
  X[!fem, ] <- sim_resp(theta[!fem], tr$thr$ref)
  X[fem, ] <- sim_resp(theta[fem], tr$thr$focal)
  cmp <- list(cfocal = cf, cell_n = lay$n)
  e <- .dimp_estimate(X, fem, tr$j, tr$cut_raw, "sum", tr$target, cmp = cmp)
  rule <- rule_from_cuts(e$rates$rule, e$R)
  tg_s <- true_rates(tr, rule, tr$share)
  tg_p <- true_rates(tr, rule, tr$target$share)
  est <- c("sum", "wle", "latent")
  rows <- list(
    data.frame(context = "impact", quantity = est,
               estimate = unname(e$impact[est]),
               se = unname(e$se_impact[est]),
               target = unname(tr$impact[est])),
    do.call(rbind, lapply(seq_along(e$item_rows), function(q) {
      data.frame(context = paste0("item_", c("central", "second")[
                   1L + (tr$j[q] != tr$j1)]),
                 quantity = est,
                 estimate = unname(e$item_rows[[q]]$impact[est]),
                 se = unname(e$item_rows[[q]]$se[est]),
                 target = unname(tr$items[q, est]))
    })),
    data.frame(context = "projection", quantity = est,
               estimate = unname(e$projection$impact[est]),
               se = unname(e$projection$se[est]),
               target = unname(tr$projection[est])),
    data.frame(context = "rates_sample", quantity = names(e$rates$sample_cmp$est),
               estimate = unname(e$rates$sample_cmp$est),
               se = unname(e$rates$sample_cmp$se),
               target = unname(tg_s[names(e$rates$sample_cmp$est)])),
    data.frame(context = "rates_target", quantity = names(e$rates$target_cmp$est),
               estimate = unname(e$rates$target_cmp$est),
               se = unname(e$rates$target_cmp$se),
               target = unname(tg_p[names(e$rates$target_cmp$est)])))
  out <- do.call(rbind, rows)
  rc <- e$rates$rule
  out$rule_differs_ref <- rc[["keep.ref"]] != rc[["split.ref"]]
  out$rule_differs_focal <- rc[["keep.focal"]] != rc[["split.focal"]]
  out
}

run_cell_c <- function(cell, reps, seed, cores) {
  tr <- truth_c(cell)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  streams <- vector("list", reps)
  s <- .Random.seed
  for (r in seq_len(reps)) {
    s <- parallel::nextRNGStream(s)
    streams[[r]] <- s
  }
  out <- parallel::mclapply(seq_len(reps), function(r) {
    assign(".Random.seed", streams[[r]], envir = globalenv())
    n_warn <- 0L
    tryCatch({
      x <- withCallingHandlers(rep_c(cell, tr), warning = function(w) {
        n_warn <<- n_warn + 1L
        invokeRestart("muffleWarning")
      })
      cbind(rep = r, x, warnings = n_warn)
    }, error = function(e) list(error = conditionMessage(e), rep = r))
  }, mc.cores = cores, mc.preschedule = FALSE)
  err <- vapply(out, function(x) is.list(x) && !is.data.frame(x), TRUE)
  list(cell = cell,
       truth = list(impact = tr$impact, projection = tr$projection,
                    items = tr$items,
                    cut_raw = tr$cut_raw, share = tr$share,
                    target = tr$target, conv = tr$conv),
       estimates = do.call(rbind, out[!err]),
       errors = if (any(err)) vapply(out[err], `[[`, "", "error") else
         character(0))
}

# Coverage and SE ratio per quantity, over all replications and, for the
# keep - split rates, over the replications where the rule of a DIF group
# differs (otherwise the difference is zero by construction).
summarise_c <- function(res) {
  e <- res$estimates
  one <- function(x, subset) {
    err <- x$estimate - x$target
    data.frame(
      context = x$context[1], quantity = x$quantity[1], subset = subset,
      reps = nrow(x), mean_target = mean(x$target), bias = mean(err),
      sd_err = stats::sd(err), mean_se = mean(x$se),
      se_ratio = mean(x$se) / stats::sd(err),
      coverage = mean(abs(err) <= 1.96 * x$se + 1e-12),
      stringsAsFactors = FALSE)
  }
  key <- paste(e$context, e$quantity, sep = "|")
  all_rows <- lapply(split(e, key), one, subset = "all")
  dz <- e[grepl("^rates", e$context) & grepl("^diff\\.", e$quantity), ]
  dz <- dz[dz$rule_differs_focal, ]
  nz_rows <- if (nrow(dz) > 1L) {
    lapply(split(dz, paste(dz$context, dz$quantity, sep = "|")), function(x) {
      if (nrow(x) < 2L) NULL else one(x, "rule_differs_focal")
    })
  }
  out <- do.call(rbind, c(all_rows, nz_rows))
  rownames(out) <- NULL
  out
}

# ---------------------------------------------------------------------------
# Grid
# ---------------------------------------------------------------------------
# Test lengths per item type: 5 and 10 four-category items (as the studies
# without compare_var), 10 and 20 dichotomous items.
shares <- data.frame(p_A = c(0.5, 0.3, 0), p_B = c(0.5, 0.7, 1))
lengths_k <- data.frame(type = c("poly", "poly", "dich", "dich"),
                        k = c(5L, 10L, 10L, 20L), stringsAsFactors = FALSE)
cells <- merge(merge(
  lengths_k,
  expand.grid(d = 1, d2 = 0.6, gamma = c(0, -0.5), mu_B = 0.5, n = c(200L, 500L),
              cut = 0.5, stringsAsFactors = FALSE)),
  shares)
cells <- cells[, c("type", "k", "d", "d2", "gamma", "mu_B", "n", "cut", "p_A",
                   "p_B")]
cells <- cells[order(cells$n, cells$type, cells$k, cells$gamma, cells$p_A), ]
rownames(cells) <- NULL
ids <- seq_len(nrow(cells))
if (SMOKE) {
  ids <- which(((cells$type == "poly" & cells$k == 5L) |
                  (cells$type == "dich" & cells$k == 10L)) &
                 cells$gamma == -0.5 & cells$n == 200L &
                 cells$p_A %in% c(0.5, 0))
}

stem <- if (SMOKE) "crossed_sim3_smoke" else "crossed_sim3"
cell_dir <- file.path(out_dir, paste0(stem, "_cells"))
dir.create(cell_dir, showWarnings = FALSE)
message(sprintf("%d cells, %d replications, %d cores", length(ids), REPS,
                NCORES))
t0 <- Sys.time()
results <- vector("list", length(ids))
for (ii in seq_along(ids)) {
  i <- ids[ii]
  f_cell <- file.path(cell_dir, sprintf("cell_%02d.rds", i))
  if (file.exists(f_cell)) {
    results[[ii]] <- readRDS(f_cell)
    message(sprintf("cell %d/%d read from %s", i, nrow(cells), f_cell))
    next
  }
  res <- run_cell_c(as.list(cells[i, ]), REPS, seed = 20261210L + i,
                    cores = NCORES)
  res$summary <- if (!is.null(res$estimates)) summarise_c(res) else NULL
  saveRDS(res, f_cell)
  results[[ii]] <- res
  message(sprintf("cell %d/%d done (%s), errors: %d", i, nrow(cells),
                  format(Sys.time() - t0, digits = 3), length(res$errors)))
  if (length(res$errors)) print(utils::head(unique(res$errors)))
}
slim <- do.call(rbind, lapply(results, function(r) {
  if (is.null(r$summary)) return(NULL)
  cbind(as.data.frame(r$cell)[rep(1L, nrow(r$summary)), , drop = FALSE],
        r$summary, n_errors = length(r$errors),
        reps_warn = mean(tapply(r$estimates$warnings, r$estimates$rep, max) > 0),
        truth_conv = r$truth$conv, row.names = NULL)
}))
out <- list(summary = slim, cells = cells[ids, ], reps = REPS,
            target_population = TARGET_C, cores = NCORES,
            run_time = Sys.time() - t0, date = Sys.Date(),
            package_version = as.character(utils::packageVersion("easyRasch2")),
            session = utils::sessionInfo())
saveRDS(out, file.path(out_dir, paste0(stem, ".rds")))
saveRDS(out, file.path(out_dir, sprintf("%s_%s.rds", stem,
                                        format(Sys.Date(), "%Y-%m-%d"))))
message("Done in ", format(out$run_time))
