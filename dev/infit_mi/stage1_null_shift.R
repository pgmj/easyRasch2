# Stage 1 of dev/infit_mi/PLAN.md: what multiple imputation does to
# conditional infit under the Rasch model. No bootstrap.
#
# Per replicate: simulate complete PCM / Rasch data, compute the conditional
# infit of every item (T0, the complete-data reference), delete cells, impute
# with mice (m = 5), and compute infit in each completed dataset (T_j), the
# pooled infit (Tbar, the mean over imputations, as RMitemInfitMI() reports),
# and Rubin's within / between variances from the iarm SE.
#
# Questions it answers, per item and cell:
#   1. Shift: does imputation move infit away from its complete-data value
#      (mean Tbar - T0), and in which direction? Option A and B cannot model
#      this, Option C can.
#   2. Spread: how does sd(Tbar) compare with sd(T1), a single completed
#      dataset? The stacked null of Option A has the spread of T1.
#   3. polr vs pmm: is Rubin's pooled SE smaller under polr (the user's
#      observation), and is it closer to or further from the empirical
#      sd(Tbar)? A smaller SE is only better if it is still calibrated.
#
# Grid (8 cells, reduced 2026-11-28 from 32): arm (phq9: 9 items, 4
# categories, CML thresholds and latent N(mu, sd) estimated from phq9;
# dich20: 20 dichotomous items, locations -2 to 2, theta N(0, 1)) x n (250,
# 500) x imputation (pmm, polr), all at 25% MCAR. Item 1 is always observed
# and the rate applies to items 2..k. 25% is the harder case: a distortion
# negligible there is negligible at lower rates. MAR is left to the Option C
# stages, where the fixed missingness mask is what needs testing. Under this
# MAR setup (missingness driven by an always-observed predictor) mice is
# valid either way, so Stage 1 would mostly repeat the MCAR result.
# make_mask() keeps the MAR branch for those stages. mice: m = 5, maxit = 10.
#
# Output: one rds per cell in stage1_cells/ (restarts skip finished cells),
# then stage1_summary.rds (+ dated copy), the file the write-up reads.
#
# Run from the package root. Smoke test (container, 4 workers, 4 reps):
#   MI1_SMOKE=1 LANG=C.UTF-8 LC_ALL=C.UTF-8 Rscript dev/infit_mi/stage1_null_shift.R
# Full run on the host (10 workers, 500 reps, about 40 min):
#   MI1_WORKERS=10 LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 \
#     nohup Rscript dev/infit_mi/stage1_null_shift.R > dev/infit_mi/stage1_run.log 2>&1 &

SMOKE <- nzchar(Sys.getenv("MI1_SMOKE"))
WORKERS <- as.integer(Sys.getenv("MI1_WORKERS", if (SMOKE) "4" else "10"))
REPS <- if (SMOKE) 4L else 500L
M_IMP <- 5L
MAXIT <- 10L

out_dir <- "dev/infit_mi"
cell_dir <- file.path(out_dir, if (SMOKE) "stage1_smoke_cells" else "stage1_cells")
dir.create(cell_dir, recursive = TRUE, showWarnings = FALSE)

pkgload::load_all(".", quiet = TRUE)

# --- Generating parameters ---------------------------------------------------
phq9_mat <- as.matrix(phq9[, 1:9])
phq9_thr <- .fit_cml_thresholds(phq9_mat)
phq9_lat <- .latent_moments(phq9_mat, phq9_thr)
ARMS <- list(
  phq9 = list(thr = unname(phq9_thr), mu = phq9_lat$mean, sd = phq9_lat$sd),
  dich20 = list(thr = as.list(seq(-2, 2, length.out = 20)), mu = 0, sd = 1)
)

design <- expand.grid(
  arm = names(ARMS), n = c(250L, 500L), rate = 0.25,
  mech = "MCAR", imp = c("pmm", "polr"),
  stringsAsFactors = FALSE
)
design$cell <- seq_len(nrow(design))
design$id <- with(design, sprintf("%s_n%d_r%02d_%s_%s", arm, n,
                                  round(100 * rate), mech, imp))

# --- Worker functions ----------------------------------------------------------
sim_pcm <- function(theta, thr) {
  n <- length(theta)
  sapply(thr, function(d) {
    m <- length(d)
    eta <- outer(theta, 0:m) - matrix(c(0, cumsum(d)), n, m + 1, byrow = TRUE)
    p <- exp(eta - apply(eta, 1, max))
    p <- p / rowSums(p)
    cp <- p %*% upper.tri(diag(m + 1), diag = TRUE)
    rowSums(stats::runif(n) > cp)
  })
}

# Complete data with every category of every item observed.
make_complete <- function(par, n) {
  n_cat <- lengths(par$thr) + 1L
  repeat {
    d <- sim_pcm(stats::rnorm(n, par$mu, par$sd), par$thr)
    ok <- vapply(seq_len(ncol(d)), function(j) {
      all(tabulate(d[, j] + 1L, n_cat[j]) > 0L)
    }, logical(1))
    if (all(ok)) break
  }
  colnames(d) <- paste0("I", seq_len(ncol(d)))
  d
}

make_mask <- function(d, rate, mech) {
  n <- nrow(d)
  k <- ncol(d)
  mask <- matrix(FALSE, n, k)
  if (mech == "MCAR") {
    mask[, -1] <- stats::runif(n * (k - 1)) < rate
  } else {
    z <- as.numeric(scale(d[, 1]))
    a <- stats::uniroot(function(a) mean(stats::plogis(a + z)) - rate,
                        c(-20, 20))$root
    mask[, -1] <- stats::runif(n * (k - 1)) < stats::plogis(a + z)
  }
  mask
}

infit_of <- function(d) {
  fit <- .cml_fit(as.data.frame(d))
  cf <- iarm::out_infit(fit)
  list(t = as.numeric(cf$Infit), se = as.numeric(cf$Infit.se))
}

one_rep <- function(rep, cell, arm, n, rate, mech, imp, m_imp, maxit, arms) {
  set.seed(1e6 * cell + rep, kind = "Mersenne-Twister",
           normal.kind = "Inversion", sample.kind = "Rejection")
  par <- arms[[arm]]
  d <- make_complete(par, n)
  k <- ncol(d)
  t0 <- tryCatch(infit_of(d), error = function(e) NULL)
  if (is.null(t0)) return(NULL)

  mask <- make_mask(d, rate, mech)
  dm <- d
  dm[mask] <- NA
  keep <- rowSums(!is.na(dm)) > 0
  dm <- as.data.frame(dm[keep, , drop = FALSE])
  if (imp == "polr") dm[] <- lapply(dm, factor, ordered = TRUE)

  t_imp <- tryCatch({
    mids <- mice::mice(dm, m = m_imp, method = imp, maxit = maxit,
                       printFlag = FALSE, seed = 1e6 * cell + rep)
    lapply(seq_len(m_imp), function(j) {
      cd <- .mi_completed_to_numeric(mice::complete(mids, j))
      tryCatch(infit_of(cd), error = function(e) NULL)
    })
  }, error = function(e) NULL)
  if (is.null(t_imp)) return(NULL)
  ok <- !vapply(t_imp, is.null, logical(1))
  if (sum(ok) < 2L) return(NULL)

  Tm <- vapply(t_imp[ok], `[[`, numeric(k), "t")
  Sm <- vapply(t_imp[ok], `[[`, numeric(k), "se")
  m_ok <- sum(ok)
  within <- rowMeans(Sm^2)
  between <- apply(Tm, 1, stats::var)
  data.frame(
    rep = rep, item = colnames(d),
    imputed_share = colMeans(mask[keep, , drop = FALSE]),
    T0 = t0$t, SE0 = t0$se,
    T1 = Tm[, 1], SE1 = Sm[, 1],
    Tbar = rowMeans(Tm),
    within = within, between = between,
    rubin_se = sqrt(within + (1 + 1 / m_ok) * between),
    m_ok = m_ok,
    stringsAsFactors = FALSE
  )
}

# --- Run -------------------------------------------------------------------------
mirai::daemons(WORKERS)
on.exit(mirai::daemons(0), add = TRUE)
# Helpers go to each daemon's global environment, where one_rep() finds them.
mirai::everywhere(
  {
    suppressMessages(pkgload::load_all(".", quiet = TRUE))
    options(rgl.useNULL = TRUE)
  },
  sim_pcm = sim_pcm, make_complete = make_complete, make_mask = make_mask,
  infit_of = infit_of
)

for (i in seq_len(nrow(design))) {
  g <- design[i, ]
  f <- file.path(cell_dir, paste0(g$id, ".rds"))
  if (file.exists(f)) next
  t_start <- Sys.time()
  res <- mirai::mirai_map(
    seq_len(REPS), one_rep,
    .args = list(cell = g$cell, arm = g$arm, n = g$n, rate = g$rate,
                 mech = g$mech, imp = g$imp, m_imp = M_IMP, maxit = MAXIT,
                 arms = ARMS)
  )[]
  errs <- vapply(res, mirai::is_error_value, logical(1))
  n_fail <- sum(errs) + sum(vapply(res[!errs], is.null, logical(1)))
  out <- do.call(rbind, res[!errs & !vapply(res, is.null, logical(1))])
  saveRDS(list(design = g, reps = out, n_fail = n_fail,
               first_error = if (any(errs)) as.character(res[[which(errs)[1]]])),
          f)
  message(sprintf("%s  %d/%d  %s  failed %d  %.1f min", format(Sys.time(), "%H:%M"),
                  i, nrow(design), g$id, n_fail,
                  as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
}

# --- Summary ---------------------------------------------------------------------
cells <- lapply(design$id, function(id) readRDS(file.path(cell_dir, paste0(id, ".rds"))))
summ <- do.call(rbind, lapply(cells, function(x) {
  r <- x$reps
  if (is.null(r) || !nrow(r)) return(NULL)
  s <- do.call(rbind, lapply(split(r, r$item), function(z) {
    data.frame(
      item = z$item[1], reps = nrow(z),
      imputed_share = mean(z$imputed_share),
      mean_T0 = mean(z$T0), mean_Tbar = mean(z$Tbar),
      shift_Tbar = mean(z$Tbar - z$T0), shift_T1 = mean(z$T1 - z$T0),
      shift_Tbar_se = stats::sd(z$Tbar - z$T0) / sqrt(nrow(z)),
      sd_T0 = stats::sd(z$T0), sd_T1 = stats::sd(z$T1), sd_Tbar = stats::sd(z$Tbar),
      ratio_sd_Tbar_T1 = stats::sd(z$Tbar) / stats::sd(z$T1),
      cor_Tbar_T0 = stats::cor(z$Tbar, z$T0),
      mean_rubin_se = mean(z$rubin_se), mean_se0 = mean(z$SE0),
      mean_between_sd = mean(sqrt(z$between)),
      stringsAsFactors = FALSE
    )
  }))
  cbind(x$design[rep(1, nrow(s)), c("id", "arm", "n", "rate", "mech", "imp")],
        s, n_fail = x$n_fail, row.names = NULL)
}))

if (SMOKE) {
  saveRDS(summ, file.path(out_dir, "stage1_smoke_summary.rds"))
} else {
  saveRDS(summ, file.path(out_dir, "stage1_summary.rds"))
  saveRDS(summ, file.path(out_dir, paste0("stage1_summary_", format(Sys.Date(), "%Y%m%d"), ".rds")))
}
message("Done. ", nrow(summ), " item x cell rows.")
