#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Supplementary Table S20 (sensitivity to the minimum sample size).
# Usage: Rscript 06_attenuation_timing/23_table_min_sample.R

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

s13 <- fread("age_acceleration_results/sensitivity_min_events.csv")
cat("Original columns:\n"); print(colnames(s13))

setnames(s13,
  old = c("min_n_evento","n_pares_totales","n_pares_genuinos","pct_negativos"),
  new = c("min_n_events","n_total_pairs","n_genuine_pairs","pct_negative"),
  skip_absent = TRUE)

s13 <- redondear_tabla(s13)
fwrite(s13, paste0(out_dir, "SupplementaryTable_S13_minsample_sensitivity.csv"))
cat("\nSaved: SupplementaryTable_S13_minsample_sensitivity.csv\n")
print(s13)
