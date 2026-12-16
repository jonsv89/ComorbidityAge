#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Significant edges of the window 0-5 by population and age stratum, input of the multilayer analysis.
# Usage: Rscript 07_multilayer_modules/01_export_edges.R

suppressPackageStartupMessages(library(data.table))
sig <- readRDS("results_by_age_rr/significant_rr_by_age.rds")
e <- sig[window == "0_5" & lfsr < 0.05 & cases_event >= 10 & CI_low_RR_shrunk >= 1.01,
         .(population, age_band, disease_a, disease_b, RR_shrunk, CI_low_RR_shrunk)]
dir.create("multilayer_modules", showWarnings = FALSE)
fwrite(e, "multilayer_modules/edges_0_5.csv.gz")
print(e[, .N, by = .(population, age_band)][order(population, age_band)])
