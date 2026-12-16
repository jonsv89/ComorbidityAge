#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Adaptive shrinkage of the differences in age at diagnosis.
# Usage: Rscript 06_attenuation_timing/14_timing_shrinkage.R

library(data.table)
library(ashr)

out_dir <- "./age_acceleration_results/"

global_tab <- readRDS(file.path(out_dir, "age_acceleration_global.rds"))
by_age_tab <- readRDS(file.path(out_dir, "age_acceleration_by_age.rds"))

age_levels <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")
by_age_tab[, age_band := factor(age_band, levels = age_levels)]

valid_g <- global_tab[is.finite(diff_anos) & is.finite(se) & se > 0]
cat(sprintf("Global: %d / %d pairs with a valid SE for shrinkage\n", nrow(valid_g), nrow(global_tab)))

ash_g <- ash(valid_g$diff_anos, valid_g$se, mixcompdist = "normal")
valid_g[, `:=`(diff_anos_shrunk = get_pm(ash_g), se_shrunk = get_psd(ash_g), lfsr = get_lfsr(ash_g))]

saveRDS(valid_g, file.path(out_dir, "age_acceleration_global_shrunk.rds"))
fwrite(valid_g, file.path(out_dir, "age_acceleration_global_shrunk.csv.gz"), compress = "gzip")

cat(sprintf("Global: significantly earlier diagnosis after shrinkage (lfsr<=0.05 & diff_anos_shrunk<0): %d\n",
            valid_g[lfsr <= 0.05 & diff_anos_shrunk < 0, .N]))

by_age_shrunk <- rbindlist(lapply(age_levels, function(ab) {
  sub <- by_age_tab[age_band == ab & is.finite(diff_anos) & is.finite(se) & se > 0]
  if (nrow(sub) < 10) {
    cat(sprintf("SKIP stratum %s: only %d valid pairs\n", ab, nrow(sub)))
    return(NULL)
  }
  ash_fit <- ash(sub$diff_anos, sub$se, mixcompdist = "normal")
  sub[, `:=`(diff_anos_shrunk = get_pm(ash_fit), se_shrunk = get_psd(ash_fit), lfsr = get_lfsr(ash_fit))]
  sub
}))

saveRDS(by_age_shrunk, file.path(out_dir, "age_acceleration_by_age_shrunk.rds"))
fwrite(by_age_shrunk, file.path(out_dir, "age_acceleration_by_age_shrunk.csv.gz"), compress = "gzip")

totals <- by_age_shrunk[, .N, by = age_band]
setnames(totals, "N", "n_total")

sig_before <- by_age_tab[fdr <= 0.05 & diff_anos < 0, .N, by = age_band]
setnames(sig_before, "N", "n_sig_sin_shrinkage")

sig_after <- by_age_shrunk[lfsr <= 0.05 & diff_anos_shrunk < 0, .N, by = age_band]
setnames(sig_after, "N", "n_sig_con_shrinkage")

comparison <- merge(totals, sig_before, by = "age_band", all.x = TRUE)
comparison <- merge(comparison, sig_after, by = "age_band", all.x = TRUE)
comparison[is.na(n_sig_sin_shrinkage), n_sig_sin_shrinkage := 0]
comparison[is.na(n_sig_con_shrinkage), n_sig_con_shrinkage := 0]
comparison[, pct_sin_shrinkage := round(100 * n_sig_sin_shrinkage / n_total, 2)]
comparison[, pct_con_shrinkage := round(100 * n_sig_con_shrinkage / n_total, 2)]
setorder(comparison, age_band)

cat("\n=== Proportion significant before and after shrinkage ===\n")
print(comparison)
