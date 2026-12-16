#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Number of candidate reversals by minimum-case threshold (Supplementary Table S8).
# Usage: Rscript 04_order_reversals/08_threshold_sensitivity.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1)

AGE_LEVELS <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")
UMBRALES <- c(5, 10, 20, 30, 50)

cat("Reading all_rr_shrunk_by_age.rds...\n")
all_rr <- readRDS("results_by_age_rr/all_rr_shrunk_by_age.rds")
cat(sprintf("  OK (%d rows)\n", nrow(all_rr)))

all_rr_05 <- all_rr[window == "0_5" & !is.na(RR_shrunk)]
rm(all_rr); gc()

contar_candidatos_brutos <- function(min_casos) {
  sig <- all_rr_05[lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= min_casos]

  resultado <- rbindlist(lapply(c("mujeres", "hombres", "total"), function(pop) {
    sub <- sig[population == pop]
    sub[, pair_ordenado := paste(pmin(disease_a, disease_b), pmax(disease_a, disease_b), sep = "_")]
    sub[, direccion := fifelse(disease_a < disease_b, "fwd", "bwd")]

    resumen_par <- sub[, .(direcciones = list(unique(direccion)),
                            franjas_fwd = list(unique(age_band[direccion == "fwd"])),
                            franjas_bwd = list(unique(age_band[direccion == "bwd"]))),
                        by = pair_ordenado]

    candidatos <- resumen_par[sapply(direcciones, function(d) all(c("fwd","bwd") %in% d))]
    data.table(population = pop, min_casos = min_casos, n_candidatos_brutos = nrow(candidatos))
  }))
  resultado
}

resultados <- rbindlist(lapply(UMBRALES, contar_candidatos_brutos))
cat("\n=== Candidates by minimum-case threshold ===\n")
print(dcast(resultados, population ~ min_casos, value.var = "n_candidatos_brutos"))

fwrite(resultados, "age_manuscript_figures_tables/sensitivity_reversal_threshold.csv")
cat("\nSaved: sensitivity_reversal_threshold.csv\n")
