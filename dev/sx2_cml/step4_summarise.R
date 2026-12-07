## Summarise step 4 (polytomous misfit, blind-spot cells) into a slim, tracked
## file. Run from easyRasch2/ after step4_poly.R:
##   Rscript dev/sx2_cml/step4_summarise.R
##   SX2CML_SMOKE=1 Rscript dev/sx2_cml/step4_summarise.R
## Writes results/step4_summary.rds (+ dated copy), or the smoke equivalent.
##
## misfit: per cell and method (CML S-X2 per rule, infit), Westfall-Young at
##   .05: det (share of misfitting items flagged), fit_any (datasets with a
##   fitting item flagged), perfect, and untestable shares for S-X2.
## blind: per cell and method, the share of datasets with any item flagged
##   and the per-item rate (no item misfits on its own), and for Q3 the share
##   of datasets with a within-half pair flagged and with a between-half pair
##   flagged.

SMOKE <- identical(Sys.getenv("SX2CML_SMOKE"), "1")
DIR <- "dev/sx2_cml/results"
IN  <- file.path(DIR, if (SMOKE) "step4_smoke_cells" else "step4_cells")
L <- lapply(list.files(IN, "\\.rds$", full.names = TRUE), readRDS)
items <- do.call(rbind, lapply(L, `[[`, "items"))
q3 <- do.call(rbind, lapply(L, function(x) {
  if (is.null(x$q3)) NULL else cbind(id = x$cell$id, x$q3)
}))
flag <- function(x) !is.na(x) & x < 0.05
# The blind-spot cells have no misfitting items (k = NA), and aggregate()
# drops NA groups, so they get k = 0.
items$k[is.na(items$k)] <- 0L

# Infit does not depend on the rule: one row per item and rep.
inf <- items[items$rule == "OT1", ]
inf$rule <- "infit"
inf$padj_wy <- inf$padj_infit
inf$p <- inf$p_infit
long <- rbind(items, inf)
long$f <- flag(long$padj_wy)

key <- c("id", "part", "mech", "k", "n", "items", "rule")
per_rep <- aggregate(cbind(fm = f & misfit, ff = f & !misfit, m = misfit,
                           fl = f, ni = 1) ~
                       id + part + mech + k + n + items + rule + rep,
                     data = long, FUN = sum, na.action = na.pass)
per_rep$det <- ifelse(per_rep$m > 0, per_rep$fm / per_rep$m, NA)
per_rep$fit_any <- per_rep$ff > 0
per_rep$perfect <- per_rep$fm == per_rep$m & per_rep$ff == 0
per_rep$item_rate <- per_rep$fl / per_rep$ni

summary <- aggregate(cbind(det, fit_any, perfect, item_rate) ~
                       id + part + mech + k + n + items + rule,
                     data = per_rep, FUN = mean, na.action = na.pass)
nreps <- aggregate(cbind(reps = rep) ~ id + rule, data = per_rep, FUN = length)
summary <- merge(summary, nreps, by = c("id", "rule"))
unt <- aggregate(cbind(untestable = is.na(p)) ~ id + rule + misfit, data = items,
                 FUN = mean, na.action = na.pass)
unt <- reshape(unt, idvar = c("id", "rule"), timevar = "misfit", direction = "wide")
names(unt) <- sub("untestable.TRUE", "untest_mis",
                  sub("untestable.FALSE", "untest_fit", names(unt)))
summary <- merge(summary, unt, by = c("id", "rule"), all.x = TRUE)

q3sum <- NULL
if (!is.null(q3)) {
  qr <- aggregate(cbind(within = flag(padj) & within,
                        between = flag(padj) & !within) ~ id + rep,
                  data = q3, FUN = max)
  q3sum <- aggregate(cbind(within, between) ~ id, data = qr, FUN = mean)
  q3sum$reps <- aggregate(rep ~ id, data = qr, FUN = length)$rep
}

rep_level <- unique(items[, c("id", "rep", "regenerated", "draws_dropped",
                              "secs_sx2", "secs_infit",
                              intersect("secs_q3", names(items)))])
cost <- aggregate(. ~ id, data = rep_level[, setdiff(names(rep_level), "rep")],
                  FUN = mean, na.action = na.pass)

out <- list(summary = summary, q3 = q3sum, cost = cost,
            errors = unlist(lapply(L, `[[`, "errors")),
            infit_failed = sum(vapply(L, `[[`, numeric(1), "infit_failed")),
            q3_failed = sum(vapply(L, `[[`, numeric(1), "q3_failed")),
            B = L[[1]]$B, reps = L[[1]]$reps,
            easyRasch2 = L[[1]]$easyRasch2, psychotools = L[[1]]$psychotools,
            date = Sys.Date())
stem <- if (SMOKE) "step4_smoke_summary" else "step4_summary"
saveRDS(out, file.path(DIR, paste0(stem, ".rds")))
saveRDS(out, file.path(DIR, paste0(stem, "_", format(Sys.Date(), "%Y-%m-%d"), ".rds")))
print(summary[order(summary$part, summary$mech, summary$k, summary$n, summary$rule), ],
      digits = 3, row.names = FALSE)
print(q3sum, digits = 3, row.names = FALSE)
print(cost, digits = 3, row.names = FALSE)
