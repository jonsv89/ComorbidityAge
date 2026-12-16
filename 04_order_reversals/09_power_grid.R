#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Simulated power to detect a shrunk-RR lower bound >= 1.01 under a 1:5 design, by number of cases,
# background incidence and true RR.
# Usage: Rscript 04_order_reversals/09_power_grid.R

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

cat("=== Power to detect CI_low_RR >= 1.01 by number of cases, p0 and true RR ===\n\n")

for (p0 in P0_VALUES) {
  cat(sprintf("--- Background incidence in unexposed (p0) = %.0f%% ---\n", 100*p0))
  resultados <- sapply(RR_VALUES, function(rr) {
    sapply(N_CASOS_GRID, function(n) simular_potencia(n, p0, rr))
  })
  colnames(resultados) <- paste0("RR=", RR_VALUES)
  rownames(resultados) <- paste0("n_casos=", N_CASOS_GRID)
  print(round(resultados, 2))
  cat("\n")
}

cat("=== Number of cases needed for 80% power, by p0 and RR ===\n")
resumen <- expand.grid(p0 = P0_VALUES, rr = RR_VALUES)
resumen$n_para_80pct <- mapply(function(p0, rr) {
  n_grid_fino <- c(5,10,15,20,25,30,40,50,75,100,150,200)
  potencias <- sapply(n_grid_fino, function(n) simular_potencia(n, p0, rr, n_rep = 300))
  primero <- which(potencias >= 0.8)[1]
  if (is.na(primero)) ">200" else n_grid_fino[primero]
}, resumen$p0, resumen$rr)
print(resumen)
