#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Age-specific intermediate diagnoses not detected in the pooled analysis.
# Usage: POOLED_FILE=age_manuscript_figures_tables/mediation_all/mediation_significant_triplets.csv Rscript 08_intermediate_diagnoses/11_not_in_pooled.R

suppressPackageStartupMessages(library(data.table))
OUT_DIR <- Sys.getenv("OUT_DIR", "age_manuscript_figures_tables/mediation_full_byage/negative_controls_v2/")
POOLED  <- Sys.getenv("POOLED_FILE")
x  <- fread(paste0(OUT_DIR, "negctl_intermediates_flagged.csv.gz"))
pl <- unique(fread(POOLED)[, .(A, B, D)]); pl[, in_pooled := TRUE]
cat(sprintf("Age-specific intermediate diagnoses: %d; unique pooled triplets: %d\n", nrow(x), nrow(pl)))
y <- merge(x, pl, by = c("A", "B", "D"), all.x = TRUE)
y[is.na(in_pooled), in_pooled := FALSE]
y[, usable_h := !is.na(n_neg) & n_neg >= 5]
f <- function(d) sprintf("%d de %d (%.1f%%)", sum(!d$in_pooled), nrow(d), 100 * mean(!d$in_pooled))
cat("Not detected in the pooled analysis:\n")
cat("  all age-specific intermediate diagnoses:", f(y), "\n")
cat("  evaluable (hierarchical threshold):", f(y[usable_h == TRUE]), "\n")
cat("  above background (hierarchical threshold):", f(y[beyond_h == TRUE]), "\n")
cat("  not above background (evaluable):", f(y[usable_h == TRUE & beyond_h == FALSE]), "\n")
cat("  by stratum, all:\n"); print(y[, .(n = .N, pct_no_detectado = round(100 * mean(!in_pooled), 1)), by = age_band][order(age_band)])
cat("  by stratum, above background:\n"); print(y[beyond_h == TRUE, .(n = .N, pct_no_detectado = round(100 * mean(!in_pooled), 1)), by = age_band][order(age_band)])
