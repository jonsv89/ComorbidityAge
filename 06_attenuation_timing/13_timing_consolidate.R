#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Consolidates the per-pair timing results and applies BH correction (overall and by stratum).
# Usage: Rscript 06_attenuation_timing/13_timing_consolidate.R

library(data.table)
library(parallel)

out_dir <- "./age_acceleration_results/"
N_CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "8"))

files <- list.files(out_dir, pattern = "^ageacc_.*\\.rds$", full.names = TRUE)
cat(sprintf("Files to consolidate: %d\n", length(files)))

results <- mclapply(files, function(f) tryCatch(readRDS(f), error = function(e) NULL),
                     mc.cores = N_CORES)
results <- Filter(Negate(is.null), results)
cat(sprintf("Files read: %d\n", length(results)))

global_tab <- rbindlist(lapply(results, `[[`, "global"), fill = TRUE)
by_age_tab <- rbindlist(lapply(results, `[[`, "by_age"), fill = TRUE)

cat(sprintf("\nPairs with an overall estimate: %d\n", nrow(global_tab)))
cat(sprintf("Rows by age stratum: %d\n", nrow(by_age_tab)))

global_tab[, fdr := p.adjust(p_value, method = "BH")]

by_age_tab[, fdr := p.adjust(p_value, method = "BH"), by = age_band]

saveRDS(global_tab, file.path(out_dir, "age_acceleration_global.rds"))
saveRDS(by_age_tab, file.path(out_dir, "age_acceleration_by_age.rds"))
fwrite(global_tab, file.path(out_dir, "age_acceleration_global.csv.gz"), compress = "gzip")
fwrite(by_age_tab, file.path(out_dir, "age_acceleration_by_age.csv.gz"), compress = "gzip")

cat(sprintf("\nPairs with significantly earlier diagnosis overall (FDR<=0.05, diff_anos<0): %d\n",
            global_tab[fdr <= 0.05 & diff_anos < 0, .N]))
cat(sprintf("Stratum-pair rows with significantly earlier diagnosis (FDR<=0.05, diff_anos<0): %d\n",
            by_age_tab[fdr <= 0.05 & diff_anos < 0, .N]))

cat("\nSignificant pairs by age stratum:\n")
print(by_age_tab[fdr <= 0.05 & diff_anos < 0, .N, by = age_band][order(age_band)])

sig_global <- global_tab[fdr <= 0.05 & diff_anos < 0]
sig_by_age <- by_age_tab[fdr <= 0.05 & diff_anos < 0]
fwrite(sig_global, file.path(out_dir, "age_acceleration_global_significant.csv.gz"), compress = "gzip")
fwrite(sig_by_age, file.path(out_dir, "age_acceleration_by_age_significant.csv.gz"), compress = "gzip")

cat("\nSaved in ./age_acceleration_results/\n")
