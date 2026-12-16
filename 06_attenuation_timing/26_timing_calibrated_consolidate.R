#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Consolidates the calibrated estimates, applies shrinkage to the excess and compares with the uncalibrated pairs.
# Usage: Rscript 06_attenuation_timing/26_timing_calibrated_consolidate.R

suppressPackageStartupMessages({library(data.table); library(ashr); library(parallel)})

IN_DIR  <- "./age_acceleration_calibrated/"
OLD     <- "./age_acceleration_results/age_acceleration_global_shrunk.rds"
N_CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "8"))

files <- list.files(IN_DIR, pattern = "^ageacc_cal_.*\\.rds$", full.names = TRUE)
cat(sprintf("Files: %d\n", length(files)))
res <- mclapply(files, function(f) tryCatch(readRDS(f), error = function(e) NULL), mc.cores = N_CORES)
res <- Filter(Negate(is.null), res)
glob  <- rbindlist(lapply(res, `[[`, "global"), fill = TRUE)
byage <- rbindlist(lapply(res, `[[`, "by_age"), fill = TRUE)
cat(sprintf("Pairs with global estimate: %d\n", nrow(glob)))

saveRDS(glob,  file.path(IN_DIR, "calibrated_global_raw.rds"))
saveRDS(byage, file.path(IN_DIR, "calibrated_by_age_raw.rds"))

g <- glob[is.finite(diff_obs) & is.finite(expected_diff) & is.finite(excess)]
cat("\n=== Observed shift vs shift expected from the RR alone (global, all pairs) ===\n")
print(g[, .(n = .N,
            median_observed = median(diff_obs),
            median_expected = median(expected_diff),
            median_excess   = median(excess),
            pct_observed_neg = round(100 * mean(diff_obs < 0), 1),
            pct_excess_neg   = round(100 * mean(excess < 0), 1),
            spearman_obs_vs_expected = round(cor(diff_obs, expected_diff, method = "spearman"), 3))])

v <- g[is.finite(se_excess) & se_excess > 0]
fit <- ash(v$excess, v$se_excess, mixcompdist = "normal")
v[, `:=`(excess_shrunk = get_pm(fit), se_excess_shrunk = get_psd(fit), lfsr = get_lfsr(fit))]
v[, CI_high_excess := excess_shrunk + 1.96 * se_excess_shrunk]

fit_o <- ash(v$diff_obs, v$se_diff_obs, mixcompdist = "normal")
v[, `:=`(diff_obs_shrunk = get_pm(fit_o), lfsr_obs = get_lfsr(fit_o),
         CI_high_obs = get_pm(fit_o) + 1.96 * get_psd(fit_o))]

saveRDS(v, file.path(IN_DIR, "calibrated_global_shrunk.rds"))
fwrite(v, file.path(IN_DIR, "calibrated_global_shrunk.csv.gz"), compress = "gzip")

summ <- rbindlist(lapply(c(0.1, 0.5), function(th) data.table(
  threshold_years = th,
  n_observed_time_based = v[lfsr_obs <= 0.05 & CI_high_obs <= -th, .N],
  n_excess_calibrated   = v[lfsr <= 0.05 & CI_high_excess <= -th, .N])))
cat("\n=== Pairs meeting lfsr <= 0.05 and whole 95% interval beyond the threshold ===\n")
print(summ)
fwrite(summ, file.path(IN_DIR, "calibrated_summary_counts.csv"))

if (file.exists(OLD)) {
  old <- readRDS(OLD)
  if (!"CI_high_shrunk" %in% names(old)) old[, CI_high_shrunk := diff_anos_shrunk + 1.96 * se_shrunk]
  old321 <- old[lfsr <= 0.05 & CI_high_shrunk <= -0.5, .(disease_a, disease_b,
                                                         diff_anos_shrunk_original = diff_anos_shrunk)]
  cat(sprintf("\nOriginal pairs reconstructed: %d (manuscript: 321)\n", nrow(old321)))
  m <- merge(old321, v, by = c("disease_a", "disease_b"), all.x = TRUE)
  m[, status := fcase(is.na(excess), "not estimable",
                      lfsr <= 0.05 & CI_high_excess <= -0.5, "survives at 0.5 y",
                      lfsr <= 0.05 & CI_high_excess <= -0.1, "survives at 0.1 y only",
                      default = "explained by RR / not significant")]
  print(m[, .N, by = status])
  cat("\nMedian share of the original shift explained by the RR alone (expected/observed):\n")
  print(m[is.finite(expected_diff) & diff_obs != 0, .(median_share = median(expected_diff / diff_obs))])
  fwrite(m[order(status, excess_shrunk)], file.path(IN_DIR, "original_321_vs_calibrated.csv"))

  cat("\nTop preceding diagnoses among the ORIGINAL 321:\n")
  print(head(old321[, .N, by = disease_a][order(-N)], 10))
  cat("\nTop preceding diagnoses among CALIBRATED survivors (0.5 y):\n")
  print(head(v[lfsr <= 0.05 & CI_high_excess <= -0.5, .N, by = disease_a][order(-N)], 10))
} else {
  cat("\nOriginal file not found -- skipping comparison with the 321.\n")
}
cat("\nDone.\n")
