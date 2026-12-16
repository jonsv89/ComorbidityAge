#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Pairs significant in all five central strata (30-79 years) in both women and men (17,424 pairs).
# Usage: Rscript 08_intermediate_diagnoses/01_pair_set.R

suppressPackageStartupMessages(library(data.table))

SIG_FILTER <- quote(lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10)
FRANJAS_CENTRALES <- c("30-40","40-50","50-60","60-70","70-80")

sig <- readRDS("results_by_age_rr/significant_rr_by_age.rds")
sig_05 <- sig[window == "0_5" & eval(SIG_FILTER) & age_band %in% FRANJAS_CENTRALES]

resultados_persistentes <- list()
for (pop in c("mujeres", "hombres", "total")) {
  sub <- sig_05[population == pop]
  sub[, pair_key := paste(disease_a, disease_b, sep = "_")]

  franjas_por_pareja <- sub[, .(n_franjas = uniqueN(age_band)), by = pair_key]
  n_persistentes <- franjas_por_pareja[n_franjas == 5, .N]
  persistentes_pop <- franjas_por_pareja[n_franjas == 5, pair_key]
  resultados_persistentes[[pop]] <- persistentes_pop

  cat(sprintf("%s: %d directed pairs significant in at least one central stratum | %d in all five central strata\n",
              pop, uniqueN(sub$pair_key), n_persistentes))
}

interseccion <- intersect(resultados_persistentes[["mujeres"]], resultados_persistentes[["hombres"]])
cat(sprintf("\n=== Pairs significant in all five central strata in both women and men ===\n"))
cat(sprintf("Total: %d pairs\n", length(interseccion)))

fwrite(data.table(pair_key = interseccion), "age_manuscript_figures_tables/persistent_pairs_both_sexes.csv")
cat("Saved: persistent_pairs_both_sexes.csv\n")
