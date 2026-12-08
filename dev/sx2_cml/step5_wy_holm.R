## Step 5 of dev/sx2_cml/PLAN.md: Westfall-Young or Holm (decision 3), for the
## chosen collapsing rule OT1 (user, 2026-12-08).
##
## No simulation. Both corrections were stored per item in the cell files of
## steps 1, 2a and 4 (padj_wy from the max-T step-down over the bootstrap
## draws, padj_holm = p.adjust(p, "holm") on the same marginal p-values).
## Per cell and correction, at .05:
##   null (step 1, step 4 blind)  share of datasets with any item flagged
##   misfit (steps 2a and 4a)     det, fit_any, perfect, and paired counts of
##                                misfitting items flagged by one correction
##                                and not the other
## Plus the resolution limit: with B = 400 a Monte Carlo p-value cannot fall
## below 1/401, and Holm's first step needs p < .05/m, so an item can only be
## flagged first if its p sits near the floor. Reported as the share of
## misfitting items whose marginal p equals 1/(B_used + 1), where
## B_used = B - draws_dropped in that replication (the stored p is
## (1 + count)/(B_used + 1), so the floor is per replication).
##
## Run from easyRasch2/:
##   Rscript dev/sx2_cml/step5_wy_holm.R
## Writes results/step5_summary.rds (+ dated copy).

DIR <- "dev/sx2_cml/results"
RULE <- "OT1"
B <- 400L
flag <- function(x) !is.na(x) & x < 0.05
read_cells <- function(sub, slot) {
  fs <- list.files(file.path(DIR, sub), "\\.rds$", full.names = TRUE)
  do.call(rbind, lapply(fs, function(f) {
    x <- readRDS(f)[[slot]]
    x <- x[x$rule == RULE, ]
    if ("skipped" %in% names(x)) x <- x[!x$skipped, ]
    x
  }))
}

## ---- null ------------------------------------------------------------------
s1 <- read_cells("step1_cells", "res")
s1$m_items <- ave(s1$item, s1$id, s1$rep, FUN = length)
s4 <- read_cells("step4_cells", "items")
s4b <- s4[s4$part == "blind", ]
null <- rbind(
  data.frame(study = "step 1", id = s1$id, rep = s1$rep, item = s1$item,
             p = s1$p, wy = flag(s1$padj_wy), holm = flag(s1$padj_holm)),
  data.frame(study = "step 4b", id = s4b$id, rep = s4b$rep, item = s4b$item,
             p = s4b$p, wy = flag(s4b$padj_wy), holm = flag(s4b$padj_holm)))
null_rep <- aggregate(cbind(wy, holm, m = 1) ~ study + id + rep, data = null,
                      FUN = sum, na.action = na.pass)
null_sum <- aggregate(cbind(wy = wy > 0, holm = holm > 0, items = m) ~ study + id,
                      data = null_rep, FUN = mean)
null_sum$reps <- aggregate(rep ~ study + id, data = null_rep, FUN = length)$rep

## ---- misfit ----------------------------------------------------------------
s2 <- read_cells("step2a_cells", "res")
s4m <- s4[s4$part == "misfit", ]
mis <- rbind(
  data.frame(study = "step 2a", id = s2$id, rep = s2$rep, item = s2$item,
             misfit = s2$misfit, p = s2$p, wy = flag(s2$padj_wy),
             holm = flag(s2$padj_holm), m_items = 20L,
             dropped = s2$draws_dropped),
  data.frame(study = "step 4a", id = s4m$id, rep = s4m$rep, item = s4m$item,
             misfit = s4m$misfit, p = s4m$p, wy = flag(s4m$padj_wy),
             holm = flag(s4m$padj_holm), m_items = 9L,
             dropped = s4m$draws_dropped))
per_rep <- do.call(rbind, lapply(c("wy", "holm"), function(cr) {
  f <- mis[[cr]]
  a <- aggregate(cbind(fm = f & mis$misfit, ff = f & !mis$misfit,
                       m = mis$misfit) ~ study + id + rep, data = mis, FUN = sum)
  data.frame(a[, c("study", "id", "rep")], correction = cr,
             det = a$fm / a$m, fit_any = a$ff > 0,
             perfect = a$fm == a$m & a$ff == 0)
}))
mis_sum <- aggregate(cbind(det, fit_any, perfect) ~ study + id + correction,
                     data = per_rep, FUN = mean)
mis_sum <- reshape(mis_sum, idvar = c("study", "id"), timevar = "correction",
                   direction = "wide")
mm <- mis[mis$misfit, ]
pair <- aggregate(cbind(only_wy = wy & !holm, only_holm = holm & !wy,
                        p_floor = !is.na(p) & p <= 1 / (B - dropped + 1) + 1e-12) ~
                    study + id, data = mm, FUN = mean, na.action = na.pass)
fm <- mis[!mis$misfit, ]
pair_fit <- aggregate(cbind(only_wy_fit = wy & !holm, only_holm_fit = holm & !wy) ~
                        study + id, data = fm, FUN = mean, na.action = na.pass)
mis_sum <- merge(merge(mis_sum, pair, by = c("study", "id")), pair_fit,
                 by = c("study", "id"))

## design columns for plotting and tables
design <- rbind(
  unique(data.frame(id = s2$id, k = s2$k, n = s2$n,
                    cond = sprintf("dich., rho = %.2f", s2$rho))),
  unique(data.frame(id = s4m$id, k = s4m$k, n = s4m$n, cond = paste0("poly., ", s4m$mech))))
mis_sum <- merge(mis_sum, design, by = "id")

out <- list(null = null_sum, misfit = mis_sum, rule = RULE, B = B,
            # Nominal Holm first-step thresholds at the full B. A replication
            # with dropped draws has a higher floor (see dropped below).
            holm_floor = c(m20 = 20 / (B + 1), m9 = 9 / (B + 1), m10 = 10 / (B + 1),
                           m5 = 5 / (B + 1)),
            dropped = table(unique(mis[, c("study", "id", "rep", "dropped")])$dropped),
            date = Sys.Date())
saveRDS(out, file.path(DIR, "step5_summary.rds"))
saveRDS(out, file.path(DIR, paste0("step5_summary_", format(Sys.Date(), "%Y-%m-%d"), ".rds")))
print(null_sum, digits = 3, row.names = FALSE)
print(mis_sum[order(mis_sum$study, mis_sum$cond, mis_sum$k, mis_sum$n), ],
      digits = 3, row.names = FALSE)
