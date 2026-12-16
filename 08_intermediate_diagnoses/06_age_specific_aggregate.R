#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Aggregates the age-specific screen (Supplementary Table S24; Data 7).
# Usage: Rscript 08_intermediate_diagnoses/06_age_specific_aggregate.R

library(data.table)

RESULTS_DIR <- "age_manuscript_figures_tables/mediation_full_byage/results"
OUT_DIR     <- "age_manuscript_figures_tables/mediation_full_byage"
FDR_THRESHOLD <- 0.05

files <- list.files(RESULTS_DIR, pattern = "^result_.*\\.csv$", full.names = TRUE)
cat("Files found:", length(files), "\n")
stopifnot(length(files) == 379)

all_results <- rbindlist(lapply(files, fread), use.names = TRUE, fill = TRUE)
cat("Total rows (all tested A-D-B-age_band triplets):", nrow(all_results), "\n")

cat("NAs in fdr:", sum(is.na(all_results$fdr)), "\n")
setkey(all_results, A, B, D, age_band)
dup_groups <- all_results[, .N, by = .(A, B, D, age_band)][N > 1]
cat("(A, B, D, age_band) groups with more than one row:", nrow(dup_groups),
    "| extra duplicated rows:", sum(dup_groups$N - 1), "\n")
rm(dup_groups)

saveRDS(all_results, file.path(OUT_DIR, "all_mediation_results_byage.rds"))

sig_mediators <- all_results[fdr < FDR_THRESHOLD]
cat("Significant A-D-B-age_band triplets (fdr <", FDR_THRESHOLD, "):",
    nrow(sig_mediators), "\n")

saveRDS(sig_mediators, file.path(OUT_DIR, "significant_mediators_byage.rds"))
fwrite(sig_mediators, file.path(OUT_DIR, "significant_mediators_byage.csv"))

summary_by_band <- all_results[, .(
  n_tests       = .N,
  n_significant = sum(fdr < FDR_THRESHOLD),
  n_A           = uniqueN(A),
  n_B           = uniqueN(B),
  n_D           = uniqueN(D),
  n_AB_pairs    = uniqueN(paste(A, B))
), by = age_band][order(age_band)]

cat("\n=== By age stratum ===\n")
print(summary_by_band)
fwrite(summary_by_band, file.path(OUT_DIR, "summary_by_age_band.csv"))

cat("\nSaved in:", OUT_DIR, "\n")
cat("  - all_mediation_results_byage.rds          (all tested triplets)\n")
cat("  - significant_mediators_byage.rds / .csv   (fdr <", FDR_THRESHOLD, ")\n")
cat("  - summary_by_age_band.csv                  (counts by stratum)\n")
