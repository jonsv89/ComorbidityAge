#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Final names of the attenuation-persistence patterns in Supplementary Data 2.
# Usage: Rscript 06_attenuation_timing/04_rename_patterns.R input.csv [output.csv]

suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
x <- fread(a[1])
map <- c("Episodic" = "Faster attenuation, lower persistence",
         "Chronic stable" = "Slower attenuation, lower persistence",
         "Chronic progressive" = "Slower attenuation, higher persistence",
         "Late-emerging" = "Faster attenuation, higher persistence")
n <- 0L
for (j in names(x)[vapply(x, is.character, logical(1))]) {
  hit <- x[[j]] %in% names(map)
  if (any(hit)) { set(x, which(hit), j, unname(map[x[[j]][hit]])); n <- n + sum(hit); cat("columna", j, ":", sum(hit), "rows\n") }
}
out <- if (length(a) > 1) a[2] else sub("(\\.csv(\\.gz)?)$", "_renamed.csv", a[1])
fwrite(x, out); cat("Relabelled", n, "celdas ->", out, "\n")
