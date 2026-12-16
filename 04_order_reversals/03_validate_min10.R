#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Validation of monotonic candidates (>= 10 exposed cases): change in the directional-preference score
# (log RR A -> B minus log RR B -> A) between the earliest forward-only and backward-only strata.
# Usage: Rscript 04_order_reversals/03_validate_min10.R

suppressPackageStartupMessages({library(data.table)})

AGE_LEVELS <- c("0-10","10-20","20-30","30-40","40-50",
                "50-60","60-70","70-80","80-90","90+")
SIG_FILTER <- quote(lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10)
POP_LABEL_TO_DATA <- c(Combined = "total", Men = "hombres", Women = "mujeres")

monotonic <- fread("age_manuscript_figures_tables/SupplementaryTable_monotonic_reversal_pairs.csv")
cat(sprintf("Monotonic pairs: %d\n", nrow(monotonic)))
cat("Columns:\n"); print(colnames(monotonic))
print(head(monotonic, 3))

stopifnot(all(c("fwd_only_bands", "bwd_only_bands", "disease_x", "disease_y") %in% colnames(monotonic)))

cat("\nReading all_rr_shrunk_by_age.rds...\n")
all_rr <- readRDS("results_by_age_rr/all_rr_shrunk_by_age.rds")
cat(sprintf("  OK (%d rows)\n", nrow(all_rr)))
cat("Indexing...\n")
setkey(all_rr, disease_a, disease_b, age_band, population, window)

get_rr_se <- function(da, db, ab, pop_data) {
  row <- all_rr[.(da, db, ab, pop_data, "0_5")]
  if (nrow(row) == 0 || is.na(row$RR_shrunk[1])) return(list(logRR = NA_real_, SE = NA_real_))
  list(logRR = log(row$RR_shrunk[1]), SE = row$SE_RR_shrunk[1])
}

resultados <- list()
for (i in seq_len(nrow(monotonic))) {
  pop_data <- POP_LABEL_TO_DATA[[monotonic$population[i]]]
  da <- monotonic$disease_x[i]; db <- monotonic$disease_y[i]

  fwd_bands <- strsplit(as.character(monotonic$fwd_only_bands[i]), ",\\s*")[[1]]
  bwd_bands <- strsplit(as.character(monotonic$bwd_only_bands[i]), ",\\s*")[[1]]
  fwd_bands <- fwd_bands[fwd_bands %in% AGE_LEVELS]
  bwd_bands <- bwd_bands[bwd_bands %in% AGE_LEVELS]
  if (length(fwd_bands) == 0 || length(bwd_bands) == 0) next

  fwd_bands <- fwd_bands[order(match(fwd_bands, AGE_LEVELS))]
  bwd_bands <- bwd_bands[order(match(bwd_bands, AGE_LEVELS))]

  ab_fwd <- fwd_bands[1]; ab_bwd <- bwd_bands[1]

  r_fwd_at_fwd <- get_rr_se(da, db, ab_fwd, pop_data)
  r_bwd_at_fwd <- get_rr_se(db, da, ab_fwd, pop_data)
  r_fwd_at_bwd <- get_rr_se(da, db, ab_bwd, pop_data)
  r_bwd_at_bwd <- get_rr_se(db, da, ab_bwd, pop_data)

  if (any(is.na(c(r_fwd_at_fwd$logRR, r_bwd_at_fwd$logRR, r_fwd_at_bwd$logRR, r_bwd_at_bwd$logRR)))) next

  dir_en_fwd <- r_fwd_at_fwd$logRR - r_bwd_at_fwd$logRR
  dir_en_bwd <- r_fwd_at_bwd$logRR - r_bwd_at_bwd$logRR
  se_dir_fwd <- sqrt(r_fwd_at_fwd$SE^2 + r_bwd_at_fwd$SE^2)
  se_dir_bwd <- sqrt(r_fwd_at_bwd$SE^2 + r_bwd_at_bwd$SE^2)

  z <- (dir_en_bwd - dir_en_fwd) / sqrt(se_dir_fwd^2 + se_dir_bwd^2)
  p <- 2 * pnorm(-abs(z))

  resultados[[i]] <- data.table(population = monotonic$population[i], disease_x = da, disease_y = db,
                                  ab_fwd, ab_bwd, dir_en_fwd, dir_en_bwd, z, p)
}

resultados_dt <- rbindlist(resultados, fill = TRUE)
resultados_dt[, fdr := p.adjust(p, method = "BH")]

cat(sprintf("\nPairs with complete data in both directions and strata: %d of %d\n", nrow(resultados_dt), nrow(monotonic)))
cat(sprintf("Significant change in direction beyond precision (FDR<0.05): %d (%.1f%%)\n",
            sum(resultados_dt$fdr < 0.05, na.rm = TRUE), 100 * mean(resultados_dt$fdr < 0.05, na.rm = TRUE)))
cat(sprintf("Not distinguishable from precision noise: %d (%.1f%%)\n",
            sum(resultados_dt$fdr >= 0.05, na.rm = TRUE), 100 * mean(resultados_dt$fdr >= 0.05, na.rm = TRUE)))

fwrite(resultados_dt, "age_manuscript_figures_tables/power_check_directional_reversal_v2.csv")
cat("\nSaved: power_check_directional_reversal_v2.csv\n")
