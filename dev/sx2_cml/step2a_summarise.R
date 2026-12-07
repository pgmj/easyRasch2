## Summarise step 2a (collapsing rule on the v2 misfit cells) into a slim,
## tracked file. Run from easyRasch2/ after step2a_misfit.R:
##   Rscript dev/sx2_cml/step2a_summarise.R
##   SX2CML_SMOKE=1 Rscript dev/sx2_cml/step2a_summarise.R
## Writes results/step2a_summary.rds (+ dated copy), or the smoke equivalent.
##
## Per cell and rule, at alpha = .05, for each correction (WY, Holm, BH):
##   det        share of misfitting items flagged (an untestable item counts
##              as not flagged)
##   fit_any    share of datasets with at least one fitting item flagged
##   perfect    share of datasets with every misfitting item flagged and no
##              fitting item flagged
## plus the share of misfitting and of fitting items that could not be tested,
## and per misfitting item (location) the detection rate under WY.

SMOKE <- identical(Sys.getenv("SX2CML_SMOKE"), "1")
DIR <- "dev/sx2_cml/results"
IN  <- file.path(DIR, if (SMOKE) "step2a_smoke_cells" else "step2a_cells")
fs <- list.files(IN, "\\.rds$", full.names = TRUE)
L <- lapply(fs, readRDS)
all_res <- do.call(rbind, lapply(L, `[[`, "res"))
skipped <- aggregate(skipped ~ id, data = unique(all_res[, c("id", "rep", "skipped")]),
                     FUN = sum)
res <- all_res[!all_res$skipped, ]

alpha <- 0.05
flag <- function(x) !is.na(x) & x < alpha
key <- c("id", "k", "rho", "n", "rule")

per_rep <- do.call(rbind, lapply(c(wy = "padj_wy", holm = "padj_holm",
                                   bh = "padj_bh", none = "p"), function(v) {
  f <- flag(res[[v]])
  d <- cbind(res[, c(key, "rep")], f_mis = f & res$misfit,
             f_fit = f & !res$misfit, mis = res$misfit)
  a <- aggregate(cbind(f_mis, f_fit, mis) ~ id + k + rho + n + rule + rep,
                 data = d, FUN = sum)
  a$correction <- v
  a
}))
per_rep$correction <- sub("padj_", "", per_rep$correction)
per_rep$correction[per_rep$correction == "p"] <- "none"
per_rep$fit_any <- per_rep$f_fit > 0
per_rep$perfect <- per_rep$f_mis == per_rep$mis & per_rep$f_fit == 0
per_rep$det <- per_rep$f_mis / per_rep$mis

summary <- aggregate(cbind(det, fit_any, perfect) ~ id + k + rho + n + rule +
                       correction, data = per_rep, FUN = mean)
summary$reps <- aggregate(det ~ id + k + rho + n + rule + correction,
                          data = per_rep, FUN = length)$det

untest <- aggregate(cbind(na = is.na(p)) ~ id + rule + misfit, data = res,
                    FUN = mean, na.action = na.pass)
untest <- reshape(untest, idvar = c("id", "rule"), timevar = "misfit",
                  direction = "wide")
names(untest) <- sub("na.TRUE", "untest_mis", sub("na.FALSE", "untest_fit",
                                                  names(untest)))
summary <- merge(summary, untest, by = c("id", "rule"), all.x = TRUE)

# Detection per misfitting item (by location) under WY.
mis <- res[res$misfit, ]
by_item <- aggregate(cbind(det = flag(padj_wy), untest = is.na(p)) ~
                       id + k + rho + n + rule + item + location,
                     data = mis, FUN = mean, na.action = na.pass)

cost <- aggregate(cbind(draws_dropped, secs) ~ id,
                  data = unique(res[, c("id", "rep", "draws_dropped", "secs")]),
                  FUN = mean)
cost <- merge(cost, skipped, by = "id")

summary <- summary[order(summary$correction, summary$k, summary$rho,
                         summary$n, summary$rule), ]
out <- list(summary = summary, by_item = by_item, cost = cost,
            errors = unlist(lapply(L, `[[`, "errors")),
            B = L[[1]]$B, easyRasch2 = L[[1]]$easyRasch2,
            psychotools = L[[1]]$psychotools, date = Sys.Date())
stem <- if (SMOKE) "step2a_smoke_summary" else "step2a_summary"
saveRDS(out, file.path(DIR, paste0(stem, ".rds")))
saveRDS(out, file.path(DIR, paste0(stem, "_", format(Sys.Date(), "%Y-%m-%d"), ".rds")))
print(summary[summary$correction == "wy", ], digits = 3, row.names = FALSE)
print(cost, digits = 3, row.names = FALSE)
