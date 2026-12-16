#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Segmented linear regression of the women-men Jaccard index across the nine age strata below 90 years
# (one and two breakpoints, R package segmented) and Davies' test (Methods; Supplementary Text S1).
# Usage: Rscript 02_sex_comparison/09_segmented_regression.R

suppressPackageStartupMessages({library(data.table); library(segmented)})

WINDOW <- "0_5"; MIN_CASES <- 10
AGE <- c("0-10","10-20","20-30","30-40","40-50","50-60","60-70","70-80","80-90")
OUT <- "age_manuscript_figures_tables"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## Jaccard index of women and men by age stratum (same definition as Figure 1) ##
sig <- as.data.table(readRDS("results_by_age_rr/significant_rr_by_age.rds"))
sig <- sig[window == WINDOW & cases_event >= MIN_CASES & population %in% c("mujeres", "hombres")]
sig[, pair := paste(disease_a, disease_b, sep = "->")]
jac <- rbindlist(lapply(AGE, function(ab) {
  w <- unique(sig[age_band == ab & population == "mujeres", pair])
  m <- unique(sig[age_band == ab & population == "hombres", pair])
  data.table(age_band = ab, jaccard = length(intersect(w, m)) / length(union(w, m)))
}))
jac[, x := seq_len(.N) - 1]
print(jac)

## Segmented regression with one and two breakpoints ##
fit0 <- lm(jaccard ~ x, data = jac)
r2 <- function(f) 1 - sum(residuals(f)^2) / sum((jac$jaccard - mean(jac$jaccard))^2)
fit1 <- segmented(fit0, seg.Z = ~x, npsi = 1)
fit2 <- segmented(fit0, seg.Z = ~x, npsi = 2)
dav <- davies.test(fit0, seg.Z = ~x)

psi_lab <- function(f) {
  age <- 5 + 10 * f$psi[, "Est."]
  paste(sprintf("%.1f years (%s)", age, AGE[pmin(floor(age / 10) + 1, length(AGE))]), collapse = "; ")
}
res <- data.table(model = c("linear", "one breakpoint", "two breakpoints"),
                  r_squared = c(r2(fit0), r2(fit1), r2(fit2)),
                  breakpoints = c(NA, psi_lab(fit1), psi_lab(fit2)))
print(res)
cat(sprintf("\nDavies' test (at least one change in slope): p = %.3f\n", dav$p.value))
cat("Strata are placed at their midpoints (5, 15, ..., 85 years); in brackets, the stratum that contains each breakpoint.\n")

res[, davies_p := dav$p.value]
fwrite(res, file.path(OUT, "sex_jaccard_segmented_regression.csv"))
fwrite(jac, file.path(OUT, "sex_jaccard_by_age_0_5.csv"))
