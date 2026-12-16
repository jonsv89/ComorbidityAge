#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Supplementary Table S19 (classification of the pairs with earlier diagnosis).
# Usage: Rscript 06_attenuation_timing/21_table_timing_pairs.R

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

s12 <- fread("age_acceleration_results/age_acceleration_classified.csv")
cat(sprintf("Rows read: %d\n", nrow(s12)))
cat("Original columns:\n"); print(colnames(s12))

setnames(s12,
  old = c("disease_b","disease_a","diff_anos","n_casos","n_controles","mean_edad_casos","sd_edad_casos",
          "mean_edad_controles","sd_edad_controles","diff_anos_crudo_sin_ajustar","diff_anos_shrunk",
          "se_shrunk","desc_a","desc_b","chapter_a","chapter_b","tipo"),
  new = c("disease_b","disease_a","diff_years_adjusted","n_cases","n_controls","mean_age_cases","sd_age_cases",
          "mean_age_controls","sd_age_controls","diff_years_unadjusted","diff_years_shrunk",
          "se_shrunk","description_a","description_b","chapter_a","chapter_b","classification"),
  skip_absent = TRUE)

if ("classification" %in% names(s12)) {
  s12[, classification := fcase(
    classification == "posible_complicacion_o_progresion", "possible_complication_or_progression",
    classification == "cascada_diagnostica (sintoma->diagnostico)", "diagnostic_cascade (symptom->diagnosis)",
    default = classification
  )]
}

setcolorder(s12, c("disease_a","description_a","disease_b","description_b","chapter_a","chapter_b","classification",
                    setdiff(colnames(s12), c("disease_a","description_a","disease_b","description_b","chapter_a","chapter_b","classification"))))

s12 <- redondear_tabla(s12)
s12 <- s12[order(-abs(diff_years_shrunk))]

fwrite(s12, paste0(out_dir, "SupplementaryTable_S12_acceleration_321_pairs.csv"))
cat(sprintf("\nSaved: SupplementaryTable_S12_acceleration_321_pairs.csv (%d rows)\n", nrow(s12)))
cat("\nClassification:\n"); print(table(s12$classification))
cat("\nPreview:\n"); print(head(s12, 3))
