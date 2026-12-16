#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Lists the pairs of the non-stratified network (window 0-5) for the timing analyses.
# Usage: Rscript 06_attenuation_timing/11_list_pairs_timing.R --network ComorbidityNetworks/RR_net_both_0_5.txt --out pairs_age_acceleration.txt

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default) { i <- which(args == flag); if (length(i) == 0) default else args[i + 1] }
network <- get_arg("--network", "ComorbidityNetworks/RR_net_both_0_5.txt")
out_file <- get_arg("--out", "pairs_age_acceleration.txt")

net <- read.delim(network, colClasses = "character")
write.table(net[, 1:2], out_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
cat(sprintf("Pairs: %d -> %s\n", nrow(net), out_file))
