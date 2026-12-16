#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Final labels (English) of Supplementary Tables S1-S3.
# Usage: Rscript 02_sex_comparison/06_translate_tables_S1_S3.R

suppressPackageStartupMessages(library(data.table))
out_dir <- "./age_range_comorbidities/"

SEX_MAP  <- c(mujeres = "Women", hombres = "Men")
ROLE_MAP <- c(generadoras = "preceding", consecuencia = "subsequent")

s1 <- fread(file.path(out_dir, "sex_jaccard_robustness.csv"))
cat("S1 -- original columns:\n"); print(colnames(s1))

setnames(s1,
  old = c("jaccard_original", "n_union_original", "jaccard_sin_sexoespecificos", "n_union_sin"),
  new = c("jaccard_with_sex_specific_codes", "n_union_with_sex_specific_codes",
          "jaccard_without_sex_specific_codes", "n_union_without_sex_specific_codes"),
  skip_absent = TRUE)

fwrite(s1, file.path(out_dir, "SupplementaryTable_S1_sex_jaccard_robustness_EN.csv"))
cat("Saved: SupplementaryTable_S1_sex_jaccard_robustness_EN.csv\n")
cat("Final columns:\n"); print(colnames(s1))

translate_role_table <- function(filename_in, filename_out) {
  dt <- fread(file.path(out_dir, filename_in))
  cat(sprintf("\n%s -- original columns:\n", filename_in)); print(colnames(dt))

  if ("sex" %in% colnames(dt))  dt[, sex  := SEX_MAP[sex]]
  if ("role" %in% colnames(dt)) dt[, role := ROLE_MAP[role]]

  setnames(dt, old = "age_band", new = "age_band", skip_absent = TRUE)

  fwrite(dt, file.path(out_dir, filename_out))
  cat(sprintf("Saved: %s\n", filename_out))
  print(head(dt, 3))
  dt
}

s2 <- translate_role_table("SupplementaryTable_S2_chapters_by_role.csv",
                             "SupplementaryTable_S2_chapters_by_role_EN.csv")
s3 <- translate_role_table("SupplementaryTable_S3_diseases_by_role.csv",
                             "SupplementaryTable_S3_diseases_by_role_EN.csv")
