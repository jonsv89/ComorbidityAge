#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Overlap between the reversals validated at each threshold (Supplementary Text S3).
# Usage: Rscript 04_order_reversals/07_overlap_thresholds.R

suppressPackageStartupMessages(library(data.table))
out_dir <- "age_manuscript_figures_tables/"

val1  <- fread(paste0(out_dir, "power_check_reversal_mincases1.csv"))[fdr < 0.05]
val10 <- fread(paste0(out_dir, "power_check_directional_reversal_v2.csv"))[fdr < 0.05]
val20 <- fread(paste0(out_dir, "power_check_reversal_mincases20.csv"))[fdr < 0.05]

crear_id <- function(dt) paste(dt$population, pmin(dt$disease_x, dt$disease_y), pmax(dt$disease_x, dt$disease_y), sep = "_")
id1 <- crear_id(val1); id10 <- crear_id(val10); id20 <- crear_id(val20)

cat(sprintf("Validated: >=1: %d | >=10: %d | >=20: %d\n", length(id1), length(id10), length(id20)))
cat(sprintf("\nAt >=20 and also at >=10: %d of %d (%.1f%%)\n", sum(id20 %in% id10), length(id20), 100*mean(id20 %in% id10)))
cat(sprintf("At >=10 and also at >=1: %d of %d (%.1f%%)\n", sum(id10 %in% id1), length(id10), 100*mean(id10 %in% id1)))
cat(sprintf("At >=20 and also at >=1: %d of %d (%.1f%%)\n", sum(id20 %in% id1), length(id20), 100*mean(id20 %in% id1)))
cat(sprintf("\nIn all three: %d\n", length(Reduce(intersect, list(id1, id10, id20)))))
cat(sprintf("Only at >=10 (neither >=1 nor >=20): %d\n", sum(!(id10 %in% id1) & !(id10 %in% id20))))
