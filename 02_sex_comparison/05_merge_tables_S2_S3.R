#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Merges the composition tables of 04_sex_specific_composition.R into Supplementary Tables S2 and S3.
# Usage: Rscript 02_sex_comparison/05_merge_tables_S2_S3.R

suppressPackageStartupMessages(library(data.table))

out_dir <- "./age_range_comorbidities/"
age_bands <- c("20-30", "60-70")
sexes <- c("mujeres", "hombres")
roles <- c("generadoras", "consecuencia")

merge_level <- function(level) {
  archivos <- CJ(age_band = age_bands, sex = sexes, role = roles)
  rbindlist(lapply(seq_len(nrow(archivos)), function(i) {
    ab <- archivos$age_band[i]; sx <- archivos$sex[i]; rl <- archivos$role[i]
    f <- file.path(out_dir, sprintf("detail_%s_%s_%s_%s.csv", ab, sx, rl, level))
    if (!file.exists(f)) { cat(sprintf("WARNING: not found %s\n", f)); return(NULL) }
    dt <- fread(f)
    dt[, `:=`(age_band = ab, sex = sx, role = rl)]
    dt
  }), fill = TRUE)
}

diseases_merged <- merge_level("diseases")
setcolorder(diseases_merged, c("age_band", "sex", "role", setdiff(colnames(diseases_merged), c("age_band","sex","role"))))
fwrite(diseases_merged, file.path(out_dir, "SupplementaryTable_S2a_diseases_by_role.csv"))
cat(sprintf("S2a (diagnosis level): %d rows -> SupplementaryTable_S2a_diseases_by_role.csv\n", nrow(diseases_merged)))

chapters_merged <- merge_level("chapters")
setcolorder(chapters_merged, c("age_band", "sex", "role", setdiff(colnames(chapters_merged), c("age_band","sex","role"))))
fwrite(chapters_merged, file.path(out_dir, "SupplementaryTable_S2b_chapters_by_role.csv"))
cat(sprintf("S2b (chapter level): %d rows -> SupplementaryTable_S2b_chapters_by_role.csv\n", nrow(chapters_merged)))

cat("\nPreview S2a:\n"); print(head(diseases_merged, 5))
cat("\nPreview S2b:\n"); print(head(chapters_merged, 5))
