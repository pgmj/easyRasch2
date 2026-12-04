set.seed(1)
fs <- list.files("dev/infit_mi/stage1_cells", full.names = TRUE)
bs <- function(z, f, B = 400) sd(replicate(B, { i <- sample(nrow(z), replace = TRUE); f(z[i, ]) }))
rows <- list()
for (f in fs) { x <- readRDS(f); r <- x$reps; r <- r[r$item != "I1", ]
  for (it in unique(r$item)) { z <- r[r$item == it, ]
    rows[[length(rows)+1]] <- data.frame(id = x$design$id, arm = x$design$arm, n = x$design$n, imp = x$design$imp, item = it,
      shift = mean(z$Tbar - z$T0), shift_se = sd(z$Tbar - z$T0)/sqrt(nrow(z)),
      shift_std = mean(z$Tbar - z$T0)/sd(z$T0),
      r_Tbar_T0 = sd(z$Tbar)/sd(z$T0), r_Tbar_T0_se = bs(z, function(w) sd(w$Tbar)/sd(w$T0)),
      r_T1_T0 = sd(z$T1)/sd(z$T0),
      rubin_cal = mean(z$rubin_se)/sd(z$Tbar), se0_cal = mean(z$SE0)/sd(z$T0),
      rubin_se = mean(z$rubin_se), between_sd = mean(sqrt(z$between)), sd_Tbar = sd(z$Tbar), sd_T0 = sd(z$T0)) } }
d <- do.call(rbind, rows)
saveRDS(d, "dev/infit_mi/stage1_items.rds")
agg <- do.call(rbind, lapply(split(d, d$id), function(z) data.frame(id = z$id[1],
  shift_mean = mean(z$shift), shift_min = min(z$shift), shift_max = max(z$shift),
  n_sig = sum(abs(z$shift / z$shift_se) > 2.5), k = nrow(z),
  shiftstd_maxabs = max(abs(z$shift_std)),
  r_Tbar_T0 = mean(z$r_Tbar_T0), r_min = min(z$r_Tbar_T0), r_max = max(z$r_Tbar_T0), r_se = mean(z$r_Tbar_T0_se),
  r_T1_T0 = mean(z$r_T1_T0),
  rubin_cal = mean(z$rubin_cal), se0_cal = mean(z$se0_cal),
  rubin_se = mean(z$rubin_se), sd_Tbar = mean(z$sd_Tbar), between_sd = mean(z$between_sd))))
print(format(agg, digits = 3), row.names = FALSE)
