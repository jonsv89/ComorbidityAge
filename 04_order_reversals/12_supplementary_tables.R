#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Supplementary Tables S8 (threshold sensitivity), S9 (validated pairs) and S10 (chapter enrichment).
# Usage: Rscript 04_order_reversals/12_supplementary_tables.R

suppressPackageStartupMessages(library(data.table))
out_dir <- "age_manuscript_figures_tables/"
icd_labels <- fread("icd10_3char_labels.csv")

cat("=== S7 ===\n")

cand1  <- fread(paste0(out_dir, "reversal_reconstructed_mincases1.csv"))
cand10 <- fread(paste0(out_dir, "reversal_reconstructed_mincases10.csv"))
cand20 <- fread(paste0(out_dir, "reversal_reconstructed_mincases20.csv"))

val1  <- fread(paste0(out_dir, "power_check_reversal_mincases1.csv"))
val10 <- fread(paste0(out_dir, "power_check_directional_reversal_v2.csv"))
val20 <- fread(paste0(out_dir, "power_check_reversal_mincases20.csv"))

resumen_candidatos <- function(cand_dt, min_cases_val) {
  cand_dt[, .(min_cases = min_cases_val, n_candidates = .N, n_monotonic = sum(monotono)), by = population]
}
resumen_validados <- function(val_dt, min_cases_val) {
  val_dt[, .(min_cases = min_cases_val, n_tested = .N, n_validated = sum(fdr < 0.05, na.rm = TRUE)), by = population]
}

s7_cand <- rbindlist(list(resumen_candidatos(cand1, 1), resumen_candidatos(cand10, 10), resumen_candidatos(cand20, 20)))
s7_val <- rbindlist(list(resumen_validados(val1, 1), resumen_validados(val10, 10), resumen_validados(val20, 20)))

s7 <- merge(s7_cand, s7_val, by = c("population", "min_cases"))
s7[, pct_monotonic := round(100 * n_monotonic / n_candidates, 1)]
s7[, pct_validated := round(100 * n_validated / n_tested, 1)]
setcolorder(s7, c("population", "min_cases", "n_candidates", "n_monotonic", "pct_monotonic", "n_tested", "n_validated", "pct_validated"))
setorder(s7, population, min_cases)
print(s7)
fwrite(s7, paste0(out_dir, "SupplementaryTable_S7_threshold_sensitivity.csv"))
cat("Saved: SupplementaryTable_S7_threshold_sensitivity.csv\n")

cat("\n=== S8 ===\n")
s8 <- val10[fdr < 0.05]
s8 <- merge(s8, icd_labels[, .(code, description)], by.x = "disease_x", by.y = "code", all.x = TRUE)
setnames(s8, "description", "description_x")
s8 <- merge(s8, icd_labels[, .(code, description)], by.x = "disease_y", by.y = "code", all.x = TRUE)
setnames(s8, "description", "description_y")
setcolorder(s8, c("population", "disease_x", "description_x", "disease_y", "description_y",
                   "ab_fwd", "ab_bwd", "dir_en_fwd", "dir_en_bwd", "z", "p", "fdr"))
s8 <- s8[order(-abs(z))]
print(head(s8, 5))
cat(sprintf("Total rows: %d\n", nrow(s8)))
fwrite(s8, paste0(out_dir, "SupplementaryTable_S8_validated_pairs_full_list.csv"))
cat("Saved: SupplementaryTable_S8_validated_pairs_full_list.csv\n")

cat("\n=== S9 ===\n")
enr10 <- fread(paste0(out_dir, "AA_enrichment_validated_mincases10.csv"))
enr10[, threshold := "cases_event>=10 (n=84)"]
enr20 <- fread(paste0(out_dir, "AA_enrichment_validated_mincases20.csv"))
enr20[, threshold := "cases_event>=20 (n=76)"]

s9 <- rbindlist(list(enr10, enr20), fill = TRUE)
setcolorder(s9, c("threshold", setdiff(colnames(s9), "threshold")))
setorder(s9, threshold, fdr)
print(s9)
fwrite(s9, paste0(out_dir, "SupplementaryTable_S9_chapter_enrichment_validated.csv"))
cat("Saved: SupplementaryTable_S9_chapter_enrichment_validated.csv\n")
