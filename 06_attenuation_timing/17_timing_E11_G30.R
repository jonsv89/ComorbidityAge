#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Type 2 diabetes, Alzheimer's disease and thyroid disease: complications with earlier diagnosis by age stratum.
# Usage: Rscript 06_attenuation_timing/17_timing_E11_G30.R

library(data.table)

out_dir <- "./age_acceleration_results/"
by_age_shrunk <- readRDS(file.path(out_dir, "age_acceleration_by_age_shrunk.rds"))
icd_labels <- fread("icd10_3char_labels.csv")

age_levels <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")
by_age_shrunk[, age_band := factor(age_band, levels = age_levels)]
by_age_shrunk[, CI_high_shrunk := diff_anos_shrunk + 1.96 * se_shrunk]

show_by_age <- function(codes, label, th = 0.1) {
  cat(sprintf("\n=== %s, by age stratum (threshold >= %.2f years, lfsr<=0.05) ===\n", label, th))
  sub <- by_age_shrunk[disease_a %in% codes & lfsr <= 0.05 & CI_high_shrunk <= -th]
  if (nrow(sub) == 0) { cat("No pairs at this threshold.\n"); return(invisible(NULL)) }
  sub <- merge(sub, icd_labels[, .(code, description)], by.x = "disease_a", by.y = "code", all.x = TRUE)
  setnames(sub, "description", "desc_a")
  sub <- merge(sub, icd_labels[, .(code, description)], by.x = "disease_b", by.y = "code", all.x = TRUE)
  setnames(sub, "description", "desc_b")
  setorder(sub, disease_b, age_band)
  print(sub[, .(disease_a, desc_a, disease_b, desc_b, age_band,
                 adelanto_anos = round(-diff_anos_shrunk, 2), n_casos, n_controles,
                 lfsr = signif(lfsr, 3))])
}

show_by_age(c("E10", "E11"), "Diabetes (E10, E11)")
show_by_age(c("G30"), "Alzheimer (G30)")
