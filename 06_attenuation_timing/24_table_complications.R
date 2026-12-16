#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Supplementary Table S21 (complications of E11, G30 and E05/E06 by age stratum).
# Usage: Rscript 06_attenuation_timing/24_table_complications.R

suppressPackageStartupMessages(library(data.table))
out_dir <- "age_manuscript_figures_tables/"

redondear_numero <- function(x, umbral_pequeno = 0.001, decimales = 3, cifras_sig = 3) {
  ifelse(is.na(x) | x == 0, x, ifelse(abs(x) < umbral_pequeno, signif(x, cifras_sig), round(x, decimales)))
}
redondear_tabla <- function(dt, umbral_pequeno = 0.001, decimales = 3, cifras_sig = 3) {
  dt <- copy(dt)
  for (col in names(dt)[sapply(dt, is.numeric)]) dt[[col]] <- redondear_numero(dt[[col]], umbral_pequeno, decimales, cifras_sig)
  dt
}

INDICES <- c("E11", "G30", "E05", "E06")
UMBRAL <- 0.1

cat("Reading age_acceleration_global_shrunk.rds...\n")
global <- readRDS("age_acceleration_results/age_acceleration_global_shrunk.rds")
setDT(global)
cat(sprintf("  OK: %d rows\n", nrow(global)))

if (!"CI_low_shrunk" %in% colnames(global)) {
  global[, CI_low_shrunk := diff_anos_shrunk - 1.96 * se_shrunk]
  global[, CI_high_shrunk := diff_anos_shrunk + 1.96 * se_shrunk]
  cat("CI_low_shrunk/CI_high_shrunk from diff_anos_shrunk +/- 1.96*se_shrunk\n")
}
if (!"desc_a" %in% colnames(global) || !"desc_b" %in% colnames(global)) {
  icd_labels <- fread("icd10_3char_labels.csv")
  global <- merge(global, icd_labels[, .(code, description)], by.x = "disease_a", by.y = "code", all.x = TRUE)
  setnames(global, "description", "desc_a")
  global <- merge(global, icd_labels[, .(code, description)], by.x = "disease_b", by.y = "code", all.x = TRUE)
  setnames(global, "description", "desc_b")
  cat("desc_a/desc_b added from icd10_3char_labels.csv\n")
}

verificacion <- global[disease_a == "E11" & disease_b == "R80"]
cat("\n=== Sign check: E11->R80 (about 0.35 years earlier) ===\n")
print(verificacion[, .(disease_a, disease_b, diff_anos_shrunk, CI_low_shrunk, CI_high_shrunk, lfsr)])
cat(sprintf("-diff_anos_shrunk (interpretado como 'anos antes'): %.3f\n", -verificacion$diff_anos_shrunk))
cat("This value should be close to 0.35.\n\n")

s14_principal <- global[disease_a %in% INDICES & lfsr <= 0.05 & CI_high_shrunk <= -UMBRAL]
s14_principal[, years_earlier := -diff_anos_shrunk]
cat(sprintf("Complications found (0.1-year threshold): %d\n", nrow(s14_principal)))
print(s14_principal[order(disease_a, -years_earlier), .(disease_a, disease_b, desc_b, years_earlier, n_casos, n_controles, lfsr)])

cat("\nReading age_acceleration_by_age_shrunk.rds...\n")
by_age <- readRDS("age_acceleration_results/age_acceleration_by_age_shrunk.rds")
setDT(by_age)
cat("Columns:\n"); print(colnames(by_age))

col_franja <- intersect(c("age_band","rangos","franja"), colnames(by_age))
if (length(col_franja) == 0) {
  cat("WARNING: no age-stratum column found.\n")
} else {
  cat(sprintf("Age-stratum column: %s\n", col_franja[1]))
  setnames(by_age, col_franja[1], "age_band")

  if (!"CI_low_shrunk" %in% colnames(by_age)) {
    by_age[, CI_low_shrunk := diff_anos_shrunk - 1.96 * se_shrunk]
    by_age[, CI_high_shrunk := diff_anos_shrunk + 1.96 * se_shrunk]
    cat("CI_low_shrunk/CI_high_shrunk computed for by_age as well\n")
  }
  if (!"desc_a" %in% colnames(by_age) || !"desc_b" %in% colnames(by_age)) {
    icd_labels2 <- fread("icd10_3char_labels.csv")
    by_age <- merge(by_age, icd_labels2[, .(code, description)], by.x = "disease_a", by.y = "code", all.x = TRUE)
    setnames(by_age, "description", "desc_a")
    by_age <- merge(by_age, icd_labels2[, .(code, description)], by.x = "disease_b", by.y = "code", all.x = TRUE)
    setnames(by_age, "description", "desc_b")
    cat("desc_a/desc_b added to by_age as well\n")
  }

  s14_por_edad <- by_age[disease_a %in% INDICES & lfsr <= 0.05 & CI_high_shrunk <= -UMBRAL]
  s14_por_edad[, years_earlier := -diff_anos_shrunk]
  cat(sprintf("Rows by stratum: %d\n", nrow(s14_por_edad)))
}

s14_principal[, age_band := "All ages (main analysis)"]
cols_comunes <- c("disease_a","disease_b","desc_a","desc_b","age_band","years_earlier","n_casos","n_controles","lfsr","CI_low_shrunk","CI_high_shrunk")

if (exists("s14_por_edad") && nrow(s14_por_edad) > 0) {
  s14_final <- rbindlist(list(s14_principal[, ..cols_comunes], s14_por_edad[, ..cols_comunes]), fill = TRUE)
} else {
  s14_final <- s14_principal[, ..cols_comunes]
}

setnames(s14_final,
  old = c("disease_a","disease_b","desc_a","desc_b","n_casos","n_controles"),
  new = c("disease_a","disease_b","description_a","description_b","n_cases","n_controls"),
  skip_absent = TRUE)

s14_final <- redondear_tabla(s14_final)
setorder(s14_final, disease_a, -years_earlier)

fwrite(s14_final, paste0(out_dir, "SupplementaryTable_S14_complications_full_list.csv"))
cat(sprintf("\nSaved: SupplementaryTable_S14_complications_full_list.csv (%d rows)\n", nrow(s14_final)))
