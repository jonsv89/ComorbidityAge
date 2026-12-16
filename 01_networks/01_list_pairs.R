#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Lists the A -> B pairs with a matched exposed-unexposed set (matched_complete_A_B.rds),
# one line per pair, as input for 02_compute_rr_by_age.R.
# Usage: Rscript 01_networks/01_list_pairs.R --matched_dir ./matched/ --out pairs_all.txt

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default) { i <- which(args == flag); if (length(i) == 0) default else args[i + 1] }
matched_dir <- get_arg("--matched_dir", "./matched/")
out_file <- get_arg("--out", "pairs_all.txt")

files <- list.files(matched_dir, pattern = "^matched_complete_.+_.+\\.rds$")
pairs <- do.call(rbind, strsplit(sub("^matched_complete_(.+)\\.rds$", "\\1", files), "_"))
stopifnot(ncol(pairs) == 2)
write.table(pairs, out_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
cat(sprintf("Pairs: %d -> %s\n", nrow(pairs), out_file))
