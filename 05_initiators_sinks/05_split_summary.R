#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Supplementary Table S12 (counts by stratum and population) and full classification as Supplementary Data.
# Usage: Rscript 05_initiators_sinks/05_split_summary.R

suppressPackageStartupMessages(library(data.table))
out_dir <- "age_manuscript_figures_tables/"

completo <- fread(paste0(out_dir, "SupplementaryTable_S11_initiator_sink_full_classification.csv"))

resumen <- dcast(completo[, .N, by = .(age_band, population, role)],
                  age_band + population ~ role, value.var = "N", fill = 0)
setnames(resumen, c("Initiator", "Sink"), c("n_initiators", "n_sinks"))
fwrite(resumen, paste0(out_dir, "SupplementaryTable_S11_initiator_sink_summary.csv"))
cat(sprintf("Table (summary): %d rows -> SupplementaryTable_S11_initiator_sink_summary.csv\n", nrow(resumen)))
print(resumen)

file.rename(paste0(out_dir, "SupplementaryTable_S11_initiator_sink_full_classification.csv"),
            paste0(out_dir, "SupplementaryData_S1_initiator_sink_full_classification.csv"))
cat(sprintf("\nFull table (%d rows) written to SupplementaryData_S1_initiator_sink_full_classification.csv\n", nrow(completo)))
