#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Supplementary Data 7: age-specific intermediate diagnoses with the contact-background columns.
# Usage: POOLED_FILE=age_manuscript_figures_tables/mediation_all/mediation_significant_triplets.csv Rscript 08_intermediate_diagnoses/13_supplementary_data7.R

suppressPackageStartupMessages(library(data.table))
RES_DIR <- "age_manuscript_figures_tables/mediation_full_byage/results/"
OUT_DIR <- Sys.getenv("OUT_DIR", "age_manuscript_figures_tables/mediation_full_byage/negative_controls_v2/")
POOLED  <- Sys.getenv("POOLED_FILE")
MIN_NEG <- 20L; MIN_NEG_MED <- 5L

neg <- rbindlist(lapply(list.files(OUT_DIR, "^negctl_[^_]+\\.csv$", full.names = TRUE),
                        function(f) { d <- fread(f); if (nrow(d)) d else NULL }), fill = TRUE)
res <- rbindlist(lapply(list.files(RES_DIR, "^result_.*\\.csv$", full.names = TRUE),
                        function(f) { d <- fread(f); if (nrow(d)) d else NULL }), fill = TRUE)
x <- res[fdr < 0.05 & specific_enrichment >= 1.5]
spread <- neg[n_neg >= MIN_NEG, .(spread95 = median(q95_log_enr_neg - med_log_enr_neg)), by = age_band]
x <- merge(x, neg[, .(A, B, age_band, n_neg, med_log_enr_neg)], by = c("A", "B", "age_band"), all.x = TRUE)
x <- merge(x, spread, by = "age_band", all.x = TRUE)
x[, evaluable := !is.na(n_neg) & n_neg >= MIN_NEG_MED & !is.na(spread95)]
x[, beyond_background := fifelse(evaluable, log(specific_enrichment) > med_log_enr_neg + spread95, NA)]
x[, `:=`(n_negative_controls = fifelse(is.na(n_neg), 0L, as.integer(n_neg)),
         background_median_enrichment = round(exp(med_log_enr_neg), 3),
         background_threshold = round(exp(med_log_enr_neg + spread95), 3),
         excess_over_background_median = round(specific_enrichment / exp(med_log_enr_neg), 2))]
if (nzchar(POOLED) && file.exists(POOLED)) {
  pl <- unique(fread(POOLED)[, .(A, B, D)]); pl[, in_pooled := TRUE]
  x <- merge(x, pl, by = c("A", "B", "D"), all.x = TRUE); x[is.na(in_pooled), in_pooled := FALSE]
} else x[, in_pooled := NA]
drop <- c("n_neg", "med_log_enr_neg", "spread95")
x <- x[, setdiff(names(x), drop), with = FALSE]
setcolorder(x, c("A", "B", "D", "age_band"))
setorder(x, age_band, A, B, D)
fwrite(x, paste0(OUT_DIR, "Supplementary_Data_7.csv.gz"))
cat(sprintf("Rows: %d; evaluable: %d; beyond background: %d; in pooled: %s\n", nrow(x), sum(x$evaluable),
            sum(x$beyond_background, na.rm = TRUE), if (all(is.na(x$in_pooled))) "NA" else sum(x$in_pooled)))
