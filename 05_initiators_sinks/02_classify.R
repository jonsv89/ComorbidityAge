#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Initiators and sinks: PageRank rank minus out-degree rank, standardised within each network;
# |z| > 2 in at least two of three weighting schemes. Writes initiator_sink_by_age_sex.csv.
# Usage: Rscript 05_initiators_sinks/02_classify.R

suppressPackageStartupMessages({library(data.table); library(igraph)})

AGE_LEVELS <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")
SIG_FILTER <- quote(lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10)
EXCLUIR_HUB <- c("M54", "J00", "T14")
POP_MAP <- c(mujeres = "Women", hombres = "Men", total = "Combined")

sig <- readRDS("results_by_age_rr/significant_rr_by_age.rds")
icd_labels <- fread("icd10_3char_labels.csv")

clasificar_iniciador_sumidero <- function(pop_data, pop_label, ab) {
  edges <- sig[age_band == ab & population == pop_data & window == "0_5" & eval(SIG_FILTER),
               .(disease_a, disease_b, RR_shrunk, cases_event)]
  edges <- edges[!(disease_a %in% EXCLUIR_HUB) & !(disease_b %in% EXCLUIR_HUB)]
  if (nrow(edges) < 100) return(NULL)

  edges[, w1 := RR_shrunk]
  edges[, w2 := cases_event]
  edges[, w3 := RR_shrunk * cases_event]

  calcular_z_discrepancy <- function(weight_col) {
    g <- graph_from_data_frame(edges[, .(disease_a, disease_b, weight = get(weight_col))], directed = TRUE)
    aislados <- V(g)[degree(g, mode = "all") == 0]
    if (length(aislados) > 0) g <- delete_vertices(g, aislados)

    outdeg <- strength(g, mode = "out", weights = E(g)$weight)
    pr <- page_rank(g, weights = E(g)$weight, damping = 0.85)$vector

    rank_outdeg <- rank(-outdeg)
    rank_pr <- rank(-pr[names(outdeg)])
    discrepancy <- rank_pr - rank_outdeg
    z <- as.numeric(scale(discrepancy))
    names(z) <- names(outdeg)
    z
  }

  z1 <- calcular_z_discrepancy("w1")
  z2 <- calcular_z_discrepancy("w2")
  z3 <- calcular_z_discrepancy("w3")

  todos_nodos <- unique(c(names(z1), names(z2), names(z3)))
  z_dt <- data.table(disease = todos_nodos,
                      z1 = z1[todos_nodos], z2 = z2[todos_nodos], z3 = z3[todos_nodos])
  z_dt[, n_esquemas_iniciador := rowSums(cbind(z1 > 2, z2 > 2, z3 > 2), na.rm = TRUE)]
  z_dt[, n_esquemas_sumidero := rowSums(cbind(z1 < -2, z2 < -2, z3 < -2), na.rm = TRUE)]
  z_dt[, rol := fcase(n_esquemas_iniciador >= 2, "Initiator",
                       n_esquemas_sumidero >= 2, "Sink",
                       default = NA_character_)]
  z_dt[, z_mean := rowMeans(cbind(z1,z2,z3), na.rm = TRUE)]
  z_dt <- z_dt[!is.na(rol)]
  z_dt[, `:=`(population = pop_label, age_band = ab)]
  z_dt
}

cat("Classifying initiators and sinks in the 30 networks...\n")
todas_combinaciones <- CJ(pop = names(POP_MAP), ab = AGE_LEVELS)
resultados <- rbindlist(lapply(seq_len(nrow(todas_combinaciones)), function(i) {
  pop <- todas_combinaciones$pop[i]; ab <- todas_combinaciones$ab[i]
  r <- clasificar_iniciador_sumidero(pop, POP_MAP[pop], ab)
  if (!is.null(r)) cat(sprintf("  %s / %s: %d iniciadoras, %d sumidero\n",
                                POP_MAP[pop], ab, sum(r$rol=="Initiator"), sum(r$rol=="Sink")))
  r
}), fill = TRUE)

resultados <- merge(resultados, icd_labels[, .(code, description, chapter_short)],
                     by.x = "disease", by.y = "code", all.x = TRUE)
fwrite(resultados, "age_manuscript_figures_tables/initiator_sink_by_age_sex.csv")
cat(sprintf("\nSaved: initiator_sink_by_age_sex.csv (%d rows)\n", nrow(resultados)))

cat("\n=== Initiators and sinks by stratum and population ===\n")
print(dcast(resultados[, .N, by = .(age_band, population, rol)], age_band + population ~ rol, value.var = "N", fill = 0))
