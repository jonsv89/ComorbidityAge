#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Reads the per-pair RR files in batches and writes one table with the estimates that pass
# the events prescreening, as input for the shrinkage.
# Usage: Rscript 01_networks/03_consolidate_by_age.R --rr_dir ./rr_ct_by_age/ --out_file ./rr_ct_by_age_events.csv --batch_size 50000

library(data.table)
library(parallel)

args    <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- which(args == flag)
  if (length(i) == 0) return(default)
  args[i + 1]
}
rr_dir     <- get_arg("--rr_dir")
out_file   <- get_arg("--out_file")
batch_size <- as.integer(get_arg("--batch_size", "50000"))

N_CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "8"))

if (file.exists(out_file)) file.remove(out_file)

rr_files <- list.files(rr_dir, pattern = "^rr_ct_by_age_.*\\.rds$", full.names = TRUE)
n_files  <- length(rr_files)
cat(sprintf("Files to consolidate: %d\n", n_files))

n_batches      <- ceiling(n_files / batch_size)
total_rows     <- 0
total_valid    <- 0
header_written <- FALSE
t0             <- Sys.time()

for (b in seq_len(n_batches)) {
  idx_start   <- (b - 1) * batch_size + 1
  idx_end     <- min(b * batch_size, n_files)
  batch_files <- rr_files[idx_start:idx_end]

  batch_list <- mclapply(batch_files, function(f) {
    tryCatch(readRDS(f), error = function(e) NULL)
  }, mc.cores = N_CORES)

  batch_dt <- rbindlist(Filter(Negate(is.null), batch_list), fill = TRUE)
  rm(batch_list)

  batch_dt[, valid := is.finite(log_RR) & is.finite(SE_RR) & SE_RR > 0 &
                        (cases_event > 0 | ctrl_events > 0)]

  total_rows  <- total_rows  + nrow(batch_dt)
  total_valid <- total_valid + batch_dt[, sum(valid)]

  valid_dt <- batch_dt[valid == TRUE]
  valid_dt[, valid := NULL]

  if (nrow(valid_dt) > 0) {
    fwrite(valid_dt, out_file, append = header_written)
    header_written <- TRUE
  }

  rm(batch_dt, valid_dt); gc(full = TRUE)

  if (b %% 5 == 0 || b == n_batches) {
    elapsed <- round(difftime(Sys.time(), t0, units = "mins"), 1)
    cat(sprintf("Batch %d/%d (%s min). Rows read: %d, passing prescreening: %d\n",
                b, n_batches, elapsed, total_rows, total_valid))
  }
}

cat(sprintf("\nRows read:                      %.0f\n", total_rows))
cat(sprintf("Rows passing prescreening:      %.0f (%.2f%%)\n",
            total_valid, 100*total_valid/total_rows))

system(sprintf("gzip -f %s", out_file))
cat(sprintf("Saved: %s.gz\n", out_file))
