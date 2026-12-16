#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Age-specific intermediate diagnoses compared with the contact background (Supplementary Table S27).
# Usage: POOLED_FILE=age_manuscript_figures_tables/mediation_all/mediation_significant_triplets.csv Rscript 08_intermediate_diagnoses/10_negative_controls_aggregate.R

suppressPackageStartupMessages(library(data.table))
RES_DIR <- "age_manuscript_figures_tables/mediation_full_byage/results/"
OUT_DIR <- Sys.getenv("OUT_DIR", "age_manuscript_figures_tables/mediation_full_byage/negative_controls_v2/")
POOLED  <- Sys.getenv("POOLED_FILE", "")
MIN_NEG <- 20L

neg <- rbindlist(lapply(list.files(OUT_DIR, "^negctl_[^_]+\\.csv$", full.names = TRUE),
                        function(f) { d <- fread(f); if (nrow(d)) d else NULL }), fill = TRUE)
res <- rbindlist(lapply(list.files(RES_DIR, "^result_.*\\.csv$", full.names = TRUE),
                        function(f) { d <- fread(f); if (nrow(d)) d else NULL }), fill = TRUE)
inter <- res[fdr < 0.05 & specific_enrichment >= 1.5]
cat(sprintf("Age-specific intermediate diagnoses: %d\n", nrow(inter)))

x <- merge(inter, neg, by = c("A", "B", "age_band"), all.x = TRUE)
x[, log_enr := log(specific_enrichment)]
x[, usable := !is.na(n_neg) & n_neg >= MIN_NEG]
x[, beyond_bg := usable & log_enr > q95_log_enr_neg]
x[, excess := exp(log_enr - med_log_enr_neg)]
x[, usable_strict := !is.na(n_strict) & n_strict >= MIN_NEG]
x[, beyond_strict := usable_strict & log_enr > q95_log_enr_strict]
x[, ge_bg_median := usable & log_enr > med_log_enr_neg]

MIN_NEG_MED <- as.integer(Sys.getenv("MIN_NEG_MED", "5"))
spread <- neg[n_neg >= MIN_NEG, .(spread95 = median(q95_log_enr_neg - med_log_enr_neg)), by = age_band]
x <- merge(x, spread, by = "age_band", all.x = TRUE)
x[, usable_h := !is.na(n_neg) & n_neg >= MIN_NEG_MED & !is.na(spread95)]
x[, beyond_h := usable_h & log_enr > med_log_enr_neg + spread95]

cat(sprintf("(A, B, stratum) sets: %d; with >= %d controls: %d; median number of controls: %s\n",
            nrow(neg), MIN_NEG, nrow(neg[n_neg >= MIN_NEG]), median(neg$n_neg)))
bg <- neg[n_neg >= MIN_NEG, .(triplet_sets = .N,
                              median_bg_enrichment = round(exp(median(med_log_enr_neg)), 3),
                              median_bg_q95 = round(exp(median(q95_log_enr_neg)), 3),
                              pct_neg_ge_1.5 = round(100 * median(frac_neg_ge_1.5), 1)), by = age_band][order(age_band)]
fwrite(bg, paste0(OUT_DIR, "negctl_background_by_band.csv"))

ib <- x[, .(intermediates = .N, with_background = sum(usable),
            beyond_bg = sum(beyond_bg),
            pct_beyond_bg = round(100 * sum(beyond_bg) / sum(usable), 1),
            pct_above_bg_median = round(100 * sum(ge_bg_median) / sum(usable), 1),
            median_excess = round(median(excess, na.rm = TRUE), 2),
            with_strict = sum(usable_strict),
            pct_beyond_strict = round(100 * sum(beyond_strict) / sum(usable_strict), 1),
            with_hier = sum(usable_h), pct_beyond_hier = round(100 * sum(beyond_h) / sum(usable_h), 1)), by = age_band][order(age_band)]
tot <- x[, .(age_band = "all", intermediates = .N, with_background = sum(usable), beyond_bg = sum(beyond_bg),
             pct_beyond_bg = round(100 * sum(beyond_bg) / sum(usable), 1),
             pct_above_bg_median = round(100 * sum(ge_bg_median) / sum(usable), 1),
             median_excess = round(median(excess, na.rm = TRUE), 2),
             with_strict = sum(usable_strict),
             pct_beyond_strict = round(100 * sum(beyond_strict) / sum(usable_strict), 1),
             with_hier = sum(usable_h), pct_beyond_hier = round(100 * sum(beyond_h) / sum(usable_h), 1))]
ib <- rbind(ib, tot)
fwrite(ib, paste0(OUT_DIR, "negctl_intermediates_by_band.csv"))

pairs_any <- x[usable_h == TRUE, .(any_beyond = any(beyond_h)), by = .(A, B, age_band)]

topD <- x[usable_h == TRUE, .(n_intermediate = .N, pct_beyond_hier = round(100 * mean(beyond_h), 1),
                            median_enrichment = round(median(specific_enrichment), 2),
                            median_excess = round(median(excess), 2)), by = D][order(-n_intermediate)]; topD <- head(topD, 30)
fwrite(topD, paste0(OUT_DIR, "negctl_top_intermediates.csv"))
agudos <- c("N76", "N30", "N39", "H65", "H66", "H60", "J06", "J02", "J03", "J20", "R10", "K02", "B37", "L30")
acute <- x[D %in% agudos, .(n_intermediate = .N, with_hier = sum(usable_h),
                            pct_beyond_hier = round(100 * sum(beyond_h) / sum(usable_h), 1),
                            median_enrichment = round(median(specific_enrichment), 2)), by = D][order(-n_intermediate)]
fwrite(acute, paste0(OUT_DIR, "negctl_acute_intermediates.csv"))

ej <- data.table(A = c("F17", "F17", "F32", "M65", "I10", "I10"),
                 D = c("J42", "J42", "F30", "M66", "N17", "N17"),
                 B = c("J44", "J44", "F31", "M75", "N18", "N18"),
                 age_band = c("30-40", "70-80", "30-40", "70-80", "30-40", "70-80"))
ejx <- merge(ej, x[, .(A, B, D, age_band, specific_enrichment, fdr, n_neg,
                       bg_median = round(exp(med_log_enr_neg), 2), bg_q95 = round(exp(q95_log_enr_neg), 2),
                       beyond_bg, beyond_h, excess = round(excess, 1))],
             by = c("A", "D", "B", "age_band"), all.x = TRUE)
fwrite(ejx, paste0(OUT_DIR, "negctl_text_examples.csv"))

fwrite(x[, .(A, B, D, age_band, specific_enrichment, fdr, n_neg, med_log_enr_neg, q95_log_enr_neg,
             beyond_bg, beyond_h, excess)], paste0(OUT_DIR, "negctl_intermediates_flagged.csv.gz"))

pooled_txt <- "POOLED_FILE not given: the fraction not detected in the pooled analysis is not computed."
if (nzchar(POOLED) && file.exists(POOLED)) {
  pl <- unique(fread(POOLED)[, .(A, B, D)]); pl[, in_pooled := TRUE]
  y <- merge(x[beyond_bg == TRUE], pl, by = c("A", "B", "D"), all.x = TRUE)
  y[is.na(in_pooled), in_pooled := FALSE]
  pooled_txt <- sprintf("Intermediate diagnoses above background not detected in the pooled analysis: %d of %d (%.1f%%); by stratum: %s",
                        sum(!y$in_pooled), nrow(y), 100 * mean(!y$in_pooled),
                        paste(y[, sprintf("%s %.1f%%", age_band[1], 100 * mean(!in_pooled)), by = age_band][order(age_band)]$V1,
                              collapse = "; "))
}

sink(paste0(OUT_DIR, "negctl_summary.txt"))
cat("Negative controls: diagnoses that could not be intermediate (no A->D or D->B in the 0-5 network, combined population); sensitivity: no association with A or B\n")
cat(sprintf("(A, B, stratum) sets: %d; with >= %d controls: %d; with >= %d: %d; median number of controls: %s\n",
            nrow(neg), MIN_NEG_MED, nrow(neg[n_neg >= MIN_NEG_MED]), MIN_NEG, nrow(neg[n_neg >= MIN_NEG]), median(neg$n_neg)))
cat(sprintf("Index diagnoses with results: %d\n", uniqueN(neg$A)))
cat("Spread of the stratum used in the hierarchical threshold (fold over the set median):\n")
print(spread[, .(age_band, factor_q95 = round(exp(spread95), 2))][order(age_band)])
cat("\n")
cat("Contact background by stratum (typical enrichment of an unrelated diagnosis):\n"); print(bg)
cat("\nIntermediate diagnoses above the 95th percentile of their negative controls:\n"); print(ib)
cat(sprintf("\n(A, B, stratum) with at least one intermediate diagnosis above background: %d of %d (%.1f%%)\n",
            sum(pairs_any$any_beyond), nrow(pairs_any), 100 * mean(pairs_any$any_beyond)))
cat("\nMost frequent intermediate diagnoses above background (hierarchical threshold):\n"); print(topD)
cat("\nDiagnosticos agudos frecuentes como intermedios:\n"); print(acute)
cat("\nExamples in the text:\n"); print(ejx)
cat("\n", pooled_txt, "\n")
sink()
cat(readLines(paste0(OUT_DIR, "negctl_summary.txt")), sep = "\n")
