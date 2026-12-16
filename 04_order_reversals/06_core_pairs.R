#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Reversals validated at the three thresholds (>= 1, >= 10 and >= 20 exposed cases).
# Usage: Rscript 04_order_reversals/06_core_pairs.R

suppressPackageStartupMessages(library(data.table))
T <- "age_manuscript_figures_tables/"
core <- function(suffix1, suffix20, label) {
  f <- c(`1` = paste0("power_check_reversal_mincases1", suffix1, ".csv"),
         `10` = "power_check_directional_reversal_v2.csv",
         `20` = paste0("power_check_reversal_mincases20", suffix20, ".csv"))
  v <- rbindlist(lapply(names(f), function(k) fread(paste0(T, f[[k]]))[fdr < 0.05,
                 .(population, disease_x, disease_y, k = k)]))
  cnt <- v[, .(thr = uniqueN(k)), by = .(population, disease_x, disease_y)]
  cat(sprintf("\n== %s\n", label))
  cat(sprintf("validated by threshold: >=1: %d | >=10: %d | >=20: %d\n",
              v[k == "1", .N], v[k == "10", .N], v[k == "20", .N]))
  cat(sprintf("pair x population validated at any threshold: %d | at all three: %d | distinct pairs at all three (same population): %d | distinct pairs at all three in any population: %d\n",
              nrow(cnt), sum(cnt$thr == 3), uniqueN(cnt[thr == 3, .(disease_x, disease_y)]),
              uniqueN(v[, .(thr = uniqueN(k)), by = .(disease_x, disease_y)][thr == 3, .(disease_x, disease_y)])))
  cat("M81-N95:\n"); print(cnt[(disease_x == "M81" & disease_y == "N95") | (disease_x == "N95" & disease_y == "M81")])
  invisible(cnt)
}
cnt <- core("", "", "Validated reversals")
core_pairs <- cnt[thr == 3]
cat(sprintf("\nPair x population combinations in the core: %d\n", nrow(core_pairs)))
fwrite(core_pairs[order(population, disease_x, disease_y)], paste0(T, "core_reversal_pairs.csv"))
