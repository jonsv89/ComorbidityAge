#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Full initiator and sink classification for the supplementary material.
# Usage: Rscript 05_initiators_sinks/04_supplementary_table.R

suppressPackageStartupMessages(library(data.table))
out_dir <- "age_manuscript_figures_tables/"

redondear_numero <- function(x, umbral_pequeno = 0.001, decimales = 3, cifras_sig = 3) {
  ifelse(is.na(x) | x == 0, x,
         ifelse(abs(x) < umbral_pequeno, signif(x, cifras_sig), round(x, decimales)))
}
redondear_tabla <- function(dt, umbral_pequeno = 0.001, decimales = 3, cifras_sig = 3) {
  dt <- copy(dt)
  cols_numericas <- names(dt)[sapply(dt, is.numeric)]
  for (col in cols_numericas) dt[[col]] <- redondear_numero(dt[[col]], umbral_pequeno, decimales, cifras_sig)
  dt
}

s11 <- fread(paste0(out_dir, "initiator_sink_by_age_sex.csv"))
cat("Original columns:\n"); print(colnames(s11))

setcolorder(s11, c("age_band", "population", "disease", "description", "chapter_short",
                    "role", "z1", "z2", "z3", "z_mean",
                    "n_schemes_initiator", "n_schemes_sink"))

s11 <- redondear_tabla(s11)
setorder(s11, age_band, population, -z_mean)

fwrite(s11, paste0(out_dir, "SupplementaryTable_S11_initiator_sink_full_classification.csv"))
cat(sprintf("\nSaved: SupplementaryTable_S11_initiator_sink_full_classification.csv (%d rows)\n", nrow(s11)))
cat("\nPreview:\n"); print(head(s11, 5))
