#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Adaptive shrinkage (ashr) of log RR, fitted separately for each age stratum, population and window,
# and significance filter (lfsr < 0.05, shrunk RR lower bound >= 1.01, >= 10 exposed cases).
# Writes results_by_age_rr/all_rr_shrunk_by_age.rds and significant_rr_by_age.rds.
# Usage: Rscript 01_networks/04_shrinkage_by_age.R --valid_file ./rr_ct_by_age_events.csv.gz --out_dir ./results_by_age_rr/ --min_cases_event 10

library(data.table)
library(ashr)
library(parallel)

args    <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- which(args == flag)
  if (length(i) == 0) return(default)
  args[i + 1]
}
valid_file      <- get_arg("--valid_file")
out_dir         <- get_arg("--out_dir")
min_cases_event <- as.integer(get_arg("--min_cases_event", "10"))

N_CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "4"))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Reading the consolidated file...\n")
all_rr <- fread(valid_file)
cat(sprintf("Estimates passing prescreening: %d\n", nrow(all_rr)))
cat(sprintf("Unique A->B pairs:             %d\n",
            all_rr[, uniqueN(paste(disease_a, disease_b))]))

groups <- unique(all_rr[, .(window, method, population, age_band)])
cat(sprintf("Shrinkage groups: %d\n", nrow(groups)))

apply_shrinkage <- function(i) {
  g   <- groups[i]
  sub <- all_rr[window     == g$window &
                 method     == g$method &
                 population == g$population &
                 age_band   == g$age_band]

  if (nrow(sub) < 10) {
    cat(sprintf("  SKIP group %s/%s/%s/%s: only %d estimates\n",
                g$window, g$method, g$population, g$age_band, nrow(sub)))
    return(NULL)
  }

  tryCatch({
    ash_fit <- ash(sub$log_RR, sub$SE_RR, mixcompdist = "normal")

    sub[, `:=`(
      log_RR_shrunk = get_pm(ash_fit),
      SE_RR_shrunk  = get_psd(ash_fit),
      lfsr          = get_lfsr(ash_fit)
    )]
    sub[, `:=`(
      RR_shrunk      = exp(log_RR_shrunk),
      CI_low_RR_shrunk  = exp(log_RR_shrunk - 1.96 * SE_RR_shrunk),
      CI_high_RR_shrunk = exp(log_RR_shrunk + 1.96 * SE_RR_shrunk)
    )]

    sub
  }, error = function(e) {
    cat(sprintf("  ERROR in group %s/%s/%s/%s: %s\n",
                g$window, g$method, g$population, g$age_band, e$message))
    NULL
  })
}

cat("Applying shrinkage (parallel)...\n")
shrunk_list <- mclapply(seq_len(nrow(groups)), apply_shrinkage, mc.cores = N_CORES)

final <- rbindlist(Filter(Negate(is.null), shrunk_list), fill = TRUE)
rm(shrunk_list); gc()

setorder(final, disease_a, disease_b, age_band, window, method, population)
cat(sprintf("\nShrunk estimates: %d\n", nrow(final)))

out_full <- file.path(out_dir, "all_rr_shrunk_by_age.rds")
saveRDS(final, out_full)
cat(sprintf("Saved: %s\n", out_full))

out_csv <- file.path(out_dir, "all_rr_shrunk_by_age.csv.gz")
fwrite(final[, .(disease_a, disease_b, age_band, window, window_type,
                  population, method,
                  RR, CI_low_RR, CI_high_RR, p_RR,
                  RR_shrunk, CI_low_RR_shrunk, CI_high_RR_shrunk, lfsr,
                  n_cases, cases_event, ctrl_events)],
       out_csv, compress = "gzip")
cat(sprintf("Saved CSV: %s\n", out_csv))

cat(sprintf("\n=== Significant (lfsr<0.05 & CI_low_RR_shrunk>=1.01 & cases_event>=%d) ===\n",
            min_cases_event))

sig <- final[lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= min_cases_event]

cat(sprintf("Significant associations: %d\n", nrow(sig)))
cat("\nBy age stratum, window and population:\n")
print(sig[, .N, by = .(age_band, window, population)][order(age_band, window, population)])

out_sig <- file.path(out_dir, "significant_rr_by_age.rds")
saveRDS(sig, out_sig)
fwrite(sig, file.path(out_dir, "significant_rr_by_age.csv.gz"), compress = "gzip")
cat(sprintf("\nSaved: %s\n", out_sig))
