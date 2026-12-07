## Step 3 of dev/sx2_cml/PLAN.md: CML S-X2 (step 2a results) paired with the
## cached sx2_comparison_v2 results on the same datasets (regenerated from the
## v2 seeds, verified against the cached infit MSQ to 2e-9 and the cached mirt
## S-X2 to 2e-8 with mirt 1.48, cache made with 1.46.1).
##
## Methods, all Westfall-Young at .05:
##   cml     RMitemSX2 prototype, CML S-X2, conditional bootstrap (B = 400),
##           every collapsing rule (OT1 is the provisional default)
##   mirt    mirt S-X2 with a parametric bootstrap (v2, B = 400)
##   infit   conditional infit, RMitemInfitCutoff + RMitemInfit (v2, B = 400)
## Per cell: detection of misfitting items, datasets with a fitting item
## flagged, perfect recovery, and paired discordance for misfitting items
## (share flagged by one method and not the other) and for fitting items.
## Item-level agreement between CML and mirt: correlation of marginal p.
##
## No simulation. Run from easyRasch2/:
##   Rscript dev/sx2_cml/step3_compare.R
## Writes results/step3_summary.rds (+ dated copy).

DIR <- "dev/sx2_cml/results"
fs <- list.files(file.path(DIR, "step2a_cells"), "\\.rds$", full.names = TRUE)
cml <- do.call(rbind, lapply(fs, function(f) readRDS(f)$res))
cml <- cml[!cml$skipped, c("id", "k", "rho", "n", "rule", "rep", "item",
                           "misfit", "p", "padj_wy")]

v2 <- do.call(rbind, lapply(unique(cml$id), function(id) {
  r <- readRDS(file.path("dev/sx2_comparison_v2", paste0(id, ".rds")))$res
  do.call(rbind, lapply(seq_along(r), function(rep) {
    d <- r[[rep]]$res
    if (is.null(d)) return(NULL)
    data.frame(id = id, rep = rep, item = d$item, p_mirt = d$p_sx2boot,
               padj_mirt = d$padj_sx2boot, padj_infit = d$padj_infit)
  }))
}))

d <- merge(cml, v2, by = c("id", "rep", "item"))
stopifnot(nrow(d) == nrow(cml))
flag <- function(x) !is.na(x) & x < 0.05
d$f_cml <- flag(d$padj_wy)
d$f_mirt <- flag(d$padj_mirt)
d$f_infit <- flag(d$padj_infit)

per_rep <- function(f) {
  a <- aggregate(cbind(fm = f & d$misfit, ff = f & !d$misfit, m = d$misfit) ~
                   id + k + rho + n + rule + rep, data = d, FUN = sum)
  data.frame(a[, c("id", "k", "rho", "n", "rule", "rep")],
             det = a$fm / a$m, fit_any = a$ff > 0,
             perfect = a$fm == a$m & a$ff == 0)
}
methods <- list(cml = d$f_cml, mirt = d$f_mirt, infit = d$f_infit)
summary <- do.call(rbind, lapply(names(methods), function(m) {
  s <- aggregate(cbind(det, fit_any, perfect) ~ id + k + rho + n + rule,
                 data = per_rep(methods[[m]]), FUN = mean)
  s$method <- m
  s
}))

# Paired discordance, CML against mirt and against infit, misfitting and
# fitting items separately.
disc <- function(a, b, other) {
  x <- aggregate(cbind(only_cml = a & !b, only_other = b & !a) ~
                   id + k + rho + n + rule + misfit,
                 data = cbind(d, a = a, b = b), FUN = mean)
  x$other <- other
  x
}
discord <- rbind(disc(d$f_cml, d$f_mirt, "mirt"),
                 disc(d$f_cml, d$f_infit, "infit"))

agree <- do.call(rbind, lapply(split(d, list(d$id, d$rule), drop = TRUE),
                               function(x) {
  ok <- !is.na(x$p) & !is.na(x$p_mirt)
  data.frame(id = x$id[1], rule = x$rule[1],
             r_p = stats::cor(x$p[ok], x$p_mirt[ok], method = "spearman"),
             same_flag = mean(x$f_cml == x$f_mirt))
}))

out <- list(summary = summary, discord = discord, agree = agree,
            reps = aggregate(rep ~ id, data = unique(d[, c("id", "rep")]),
                             FUN = length),
            date = Sys.Date())
saveRDS(out, file.path(DIR, "step3_summary.rds"))
saveRDS(out, file.path(DIR, paste0("step3_summary_", format(Sys.Date(), "%Y-%m-%d"), ".rds")))

w <- reshape(summary[summary$rule == "OT1", ], idvar = c("id", "k", "rho", "n", "rule"),
             timevar = "method", direction = "wide")
print(w[order(w$k, w$rho, w$n), ], digits = 3, row.names = FALSE)
print(discord[discord$rule == "OT1", ], digits = 3, row.names = FALSE)
print(agree[agree$rule == "OT1", ], digits = 3, row.names = FALSE)
