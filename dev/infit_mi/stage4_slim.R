# Derive the small, tracked summary that dev/infit_mi.qmd needs from the
# Stage 4 per-replicate files (stage4_reps_<MECH>.rds, local and ignored).
# No simulation. Run from the package root after both Stage 4 runs:
#   LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 Rscript dev/infit_mi/stage4_slim.R
#
# Per cell and mechanism:
#   - agreement of Option C and the complete-data reference: correlation of
#     raw infit p, and how many datasets each flags (any item at corrected
#     p < alpha), alone and together
#   - shift and noise of the pooled infit: mean T0, mean Tbar, sd(Tbar - T0)
#   - attrition of the pipeline null (b_c) and of the reference (b_ref)
#   - familywise error among replicates with and without attrition
# Output: stage4_slim.rds (tracked) and a dated copy (ignored).

RES <- "dev/infit_mi"
alpha <- 0.05

one <- function(mech) {
  r <- readRDS(file.path(RES, paste0("stage4_reps_", mech, ".rds")))
  do.call(rbind, lapply(split(r, r$id), function(d) {
    rep_any <- function(col) tapply(d[[col]] < alpha, d$rep, any)
    c_any <- rep_any("padj_C_infit")
    r_any <- rep_any("padj_ref_infit")
    b_c <- tapply(d$b_c, d$rep, min)
    b_ref <- tapply(d$b_ref, d$rep, min)
    data.frame(
      id = d$id[1], arm = d$arm[1], n = d$n[1], mech = mech,
      reps = length(c_any),
      cor_p_infit = cor(d$p_C_infit, d$p_ref_infit),
      flag_C = sum(c_any), flag_ref = sum(r_any), flag_both = sum(c_any & r_any),
      mean_T0 = mean(d$T0), mean_Tbar = mean(d$Tbar),
      sd_T0 = sd(d$T0), sd_Tbar = sd(d$Tbar), sd_diff = sd(d$Tbar - d$T0),
      lossy_C = sum(b_c < max(b_c)), b_c_min = min(b_c), b_c_mean = mean(b_c),
      lossy_ref = sum(b_ref < max(b_ref)), b_ref_min = min(b_ref),
      fwer_C_full = mean(c_any[b_c == max(b_c)]),
      fwer_C_lossy = if (any(b_c < max(b_c))) mean(c_any[b_c < max(b_c)]) else NA_real_
    )
  }))
}

slim <- rbind(one("MCAR"), one("MAR"))
rownames(slim) <- NULL
print(slim, digits = 3)
saveRDS(slim, file.path(RES, "stage4_slim.rds"))
saveRDS(slim, file.path(RES, paste0("stage4_slim_", format(Sys.Date(), "%Y%m%d"), ".rds")))
