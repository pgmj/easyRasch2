## Summarise optional step 2c (groups-first merge order) into a slim, tracked
## file. Run from easyRasch2/ after step2c_groups_first.R:
##   Rscript dev/sx2_cml/step2c_summarise.R
##   SX2CML_SMOKE=1 Rscript dev/sx2_cml/step2c_summarise.R
## Writes results/step2c_summary.rds (+ dated copy), or the smoke equivalent.
##
## Per cell and rule (OTc category-first, OTc-g groups-first), Westfall-Young
## at .05:
##   null    per-item rate of p < .05, share of datasets with any item flagged,
##           share of items untestable
##   misfit  det, fit_any, perfect (as in step 4), share untestable

SMOKE <- identical(Sys.getenv("SX2CML_SMOKE"), "1")
DIR <- "dev/sx2_cml/results"
IN  <- file.path(DIR, if (SMOKE) "step2c_smoke_cells" else "step2c_cells")
L <- lapply(list.files(IN, "\\.rds$", full.names = TRUE), readRDS)
res <- do.call(rbind, lapply(L, `[[`, "res"))
flag <- function(x) !is.na(x) & x < 0.05
res$f <- flag(res$padj_wy)
res$f_raw <- flag(res$p)
res$order <- ifelse(grepl("g$", res$rule), "groups first", "categories first")
res$cmin <- as.numeric(sub("g$", "", sub("OT", "", res$rule)))

per_rep <- aggregate(cbind(fm = f & misfit, ff = f & !misfit, m = misfit,
                           fany = f) ~ id + part + rule + order + cmin + rep,
                     data = res, FUN = sum)
per_rep$det <- ifelse(per_rep$m > 0, per_rep$fm / per_rep$m, NA)
per_rep$fit_any <- per_rep$ff > 0
per_rep$perfect <- per_rep$fm == per_rep$m & per_rep$ff == 0
summary <- aggregate(cbind(det, fit_any, perfect) ~ id + part + rule + order + cmin,
                     data = per_rep, FUN = mean, na.action = na.pass)
item <- aggregate(cbind(rate = f_raw, untestable = is.na(p), cells = cells) ~
                    id + rule, data = res, FUN = mean, na.action = na.pass)
summary <- merge(summary, item, by = c("id", "rule"))
summary <- merge(summary, aggregate(cbind(reps = rep) ~ id + rule,
                                    data = per_rep, FUN = length),
                 by = c("id", "rule"))
summary <- summary[order(summary$part, summary$id, summary$cmin, summary$order), ]

out <- list(summary = summary,
            errors = unlist(lapply(L, `[[`, "errors")), B = L[[1]]$B,
            easyRasch2 = L[[1]]$easyRasch2, psychotools = L[[1]]$psychotools,
            date = Sys.Date())
stem <- if (SMOKE) "step2c_smoke_summary" else "step2c_summary"
saveRDS(out, file.path(DIR, paste0(stem, ".rds")))
saveRDS(out, file.path(DIR, paste0(stem, "_", format(Sys.Date(), "%Y-%m-%d"), ".rds")))
print(summary, digits = 3, row.names = FALSE)
