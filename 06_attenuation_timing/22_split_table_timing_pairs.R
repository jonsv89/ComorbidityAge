#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Summary of Supplementary Table S19 and full list as Supplementary Data.
# Usage: Rscript 06_attenuation_timing/22_split_table_timing_pairs.R

suppressPackageStartupMessages(library(data.table))
out_dir <- "age_manuscript_figures_tables/"

completo <- fread(paste0(out_dir, "SupplementaryTable_S12_acceleration_321_pairs.csv"))

completo[, mismo_capitulo := fifelse(chapter_a == chapter_b, "Same chapter", "Different chapter")]
resumen <- dcast(completo[, .N, by = .(classification, mismo_capitulo)],
                  classification ~ mismo_capitulo, value.var = "N", fill = 0)
resumen[, Total := `Same chapter` + `Different chapter`]
fwrite(resumen, paste0(out_dir, "SupplementaryTable_S12_acceleration_summary.csv"))
cat("Table (summary):\n"); print(resumen)

file.rename(paste0(out_dir, "SupplementaryTable_S12_acceleration_321_pairs.csv"),
            paste0(out_dir, "SupplementaryData_S2_acceleration_321_pairs_full.csv"))
cat(sprintf("\nFull table (%d rows) written to SupplementaryData_S2_acceleration_321_pairs_full.csv\n", nrow(completo)))
