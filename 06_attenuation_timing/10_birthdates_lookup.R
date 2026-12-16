#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Date of birth by individual, as an rds lookup for the timing analyses.
# Usage: Rscript 06_attenuation_timing/10_birthdates_lookup.R

library(data.table)

pop_file <- "./BSCCOMOR_entregable_poblacio_20190730_112647.txt"
out_file <- "./pop_birthdates.rds"

pop <- fread(pop_file, sep = "|", select = c("idp", "dnaix"), colClasses = "character")
pop[, dnaix := as.IDate(dnaix, format = "%Y%m%d")]
setkey(pop, idp)

saveRDS(pop, out_file)
cat(sprintf("Saved: %s (%d individuals)\n", out_file, nrow(pop)))
