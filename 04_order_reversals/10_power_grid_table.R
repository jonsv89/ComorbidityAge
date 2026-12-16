#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Supplementary Table S7 (power grid).
# Usage: Rscript 04_order_reversals/10_power_grid_table.R

set.seed(42)
N_REPLICATES <- 1000
RATIO_CONTROLES <- 5

simular_potencia <- function(n_casos, p0, rr_verdadero, n_rep = N_REPLICATES) {
  n_controles <- n_casos * RATIO_CONTROLES
  p1 <- min(p0 * rr_verdadero, 0.99)
  detecciones <- replicate(n_rep, {
    a <- rbinom(1, n_casos, p1)
    c <- rbinom(1, n_controles, p0)
    a_c <- a + 0.5; b_c <- (n_casos - a) + 0.5
    c_c <- c + 0.5; d_c <- (n_controles - c) + 0.5
    log_rr <- log((a_c / (a_c + b_c)) / (c_c / (c_c + d_c)))
    se_log_rr <- sqrt(1/a_c - 1/(a_c+b_c) + 1/c_c - 1/(c_c+d_c))
    ci_low <- exp(log_rr - 1.96 * se_log_rr)
    ci_low >= 1.01
  })
  mean(detecciones)
}

P0_VALUES <- c(0.01, 0.03, 0.05, 0.10)
RR_VALUES <- c(1.5, 2, 3, 5)
N_CASOS_GRID <- c(5, 10, 15, 20, 30, 50, 100)

cat("Generating the full grid...\n")

rejilla <- expand.grid(p0 = P0_VALUES, rr_verdadero = RR_VALUES, n_casos = N_CASOS_GRID)
rejilla$potencia <- mapply(function(p0, rr, n) simular_potencia(n, p0, rr), rejilla$p0, rejilla$rr_verdadero, rejilla$n_casos)
rejilla$potencia <- round(rejilla$potencia, 3)

rejilla <- rejilla[order(rejilla$p0, rejilla$rr_verdadero, rejilla$n_casos), ]
print(head(rejilla, 10))
cat(sprintf("\nTotal rows: %d\n", nrow(rejilla)))

write.csv(rejilla, "age_manuscript_figures_tables/SupplementaryTable_S10_power_curve_grid.csv", row.names = FALSE)
cat("Saved: SupplementaryTable_S10_power_curve_grid.csv\n")
