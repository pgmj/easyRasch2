## Summarise step 1 (null calibration) into a slim, tracked file.
## Run from easyRasch2/ after step1_null.R:
##   Rscript dev/sx2_cml/step1_summarise.R          (full run)
##   SX2CML_SMOKE=1 Rscript dev/sx2_cml/step1_summarise.R
## Writes results/step1_summary.rds (+ dated copy), or the smoke equivalent.

SMOKE <- identical(Sys.getenv("SX2CML_SMOKE"), "1")
DIR <- "dev/sx2_cml/results"
IN  <- file.path(DIR, if (SMOKE) "step1_smoke_cells" else "step1_cells")
fs <- list.files(IN, "\\.rds$", full.names = TRUE)
L <- lapply(fs, readRDS)
res <- do.call(rbind, lapply(L, `[[`, "res"))

alpha <- 0.05
key <- c("id", "set", "n", "dist", "rule")

# Per item: marginal bootstrap p below .05 (uncorrected per-item rate).
per_item <- aggregate(cbind(rate = p < alpha) ~ id + set + n + dist + rule,
                      data = res, FUN = mean)
# Per replication: any item flagged after each correction. An item that
# could not be tested (NA) is not flagged, so a replication with no testable
# item counts as one without a false flag and stays in the denominator.
flag <- function(x) !is.na(x) & x < alpha
res2 <- transform(res, fw_wy = flag(padj_wy), fw_holm = flag(padj_holm),
                  fw_bh = flag(padj_bh), fw_none = flag(p))
any_flag <- aggregate(cbind(fw_wy, fw_holm, fw_bh, fw_none) ~
                        id + set + n + dist + rule + rep,
                      data = res2, FUN = max)
fw <- aggregate(cbind(fw_wy, fw_holm, fw_bh, fw_none) ~ id + set + n + dist + rule,
                data = any_flag, FUN = mean)
reps <- aggregate(rep ~ id + rule, data = any_flag, FUN = length)
names(reps)[3] <- "reps"
# Cells over testable items only (an untestable item has cells = 0).
tested <- res[!is.na(res$p), ]
cellsum <- aggregate(cbind(cells_mean = cells) ~ id + rule, data = tested,
                     FUN = mean)
cellsum$cells_min <- aggregate(cells ~ id + rule, data = tested, FUN = min)$cells
na_rate <- aggregate(cbind(p_na = is.na(p)) ~ id + rule, data = res,
                     FUN = mean, na.action = na.pass)
rep_level <- unique(res[, c("id", "rep", "regenerated", "draws_dropped", "secs")])
cost <- aggregate(cbind(regenerated, draws_dropped, secs) ~ id,
                  data = rep_level, FUN = mean)

summary <- Reduce(function(a, b) merge(a, b, all = TRUE),
                  list(per_item, fw, reps, cellsum, na_rate))
summary$se_fw <- sqrt(summary$fw_wy * (1 - summary$fw_wy) / summary$reps)
summary <- summary[order(summary$set, summary$dist, summary$n, summary$rule), ]

out <- list(summary = summary, cost = cost,
            errors = unlist(lapply(L, `[[`, "errors")),
            B = L[[1]]$B, reps = L[[1]]$reps,
            easyRasch2 = L[[1]]$easyRasch2, psychotools = L[[1]]$psychotools,
            date = Sys.Date())
stem <- if (SMOKE) "step1_smoke_summary" else "step1_summary"
saveRDS(out, file.path(DIR, paste0(stem, ".rds")))
saveRDS(out, file.path(DIR, paste0(stem, "_", format(Sys.Date(), "%Y-%m-%d"), ".rds")))
print(summary, digits = 3, row.names = FALSE)
print(cost, digits = 3, row.names = FALSE)
