#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Weighted out-degree and PageRank of each diagnosis in the 30 stratum x population networks under
# three edge weights (M54, J00 and T14 excluded).
# Usage: Rscript 05_initiators_sinks/01_centrality.R

suppressPackageStartupMessages({library(data.table); library(igraph)})

AGE_LEVELS <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")
SIG_FILTER <- quote(lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10)
EXCLUIR_HUB <- c("M54", "J00", "T14")
POP_MAP <- c(mujeres = "Women", hombres = "Men", total = "Combined")

sig <- readRDS("results_by_age_rr/significant_rr_by_age.rds")
icd_labels <- fread("icd10_3char_labels.csv")

calcular_centralidad <- function(pop_data, pop_label, ab) {
  edges <- sig[age_band == ab & population == pop_data & window == "0_5" & eval(SIG_FILTER),
               .(disease_a, disease_b, weight = log(RR_shrunk))]
  edges <- edges[!(disease_a %in% EXCLUIR_HUB) & !(disease_b %in% EXCLUIR_HUB)]
  if (nrow(edges) < 50) return(NULL)

  g <- graph_from_data_frame(edges, directed = TRUE)
  aislados <- V(g)[degree(g, mode = "all") == 0]
  if (length(aislados) > 0) g <- delete_vertices(g, aislados)

  outdeg_ponderado <- strength(g, mode = "out", weights = E(g)$weight)
  pagerank <- page_rank(g, weights = E(g)$weight)$vector

  data.table(disease = names(outdeg_ponderado), outdegree_weighted = outdeg_ponderado,
             pagerank = pagerank, population = pop_label, age_band = ab)
}

cat("Computing centrality for the 30 networks...\n")
todas_combinaciones <- CJ(pop = names(POP_MAP), ab = AGE_LEVELS)
resultados <- rbindlist(lapply(seq_len(nrow(todas_combinaciones)), function(i) {
  pop <- todas_combinaciones$pop[i]; ab <- todas_combinaciones$ab[i]
  r <- calcular_centralidad(pop, POP_MAP[pop], ab)
  if (!is.null(r)) cat(sprintf("  %s / %s: %d nodes\n", POP_MAP[pop], ab, nrow(r)))
  r
}), fill = TRUE)

resultados <- merge(resultados, icd_labels[, .(code, description, chapter_short)],
                     by.x = "disease", by.y = "code", all.x = TRUE)
fwrite(resultados, "age_manuscript_figures_tables/centrality_all_combinations.csv")
cat(sprintf("\nSaved: centrality_all_combinations.csv (%d rows)\n", nrow(resultados)))

cat("\n=== PageRank correlation between women and men, by stratum ===\n")
corr_sexo <- rbindlist(lapply(AGE_LEVELS, function(ab) {
  w <- resultados[population == "Women" & age_band == ab, .(disease, pagerank_w = pagerank)]
  m <- resultados[population == "Men" & age_band == ab, .(disease, pagerank_m = pagerank)]
  comp <- merge(w, m, by = "disease")
  if (nrow(comp) < 10) return(NULL)
  test <- suppressWarnings(cor.test(comp$pagerank_w, comp$pagerank_m, method = "spearman"))
  data.table(age_band = ab, n_diseases = nrow(comp), spearman_rho = test$estimate, p_value = test$p.value)
}))
corr_sexo[, age_band := factor(age_band, levels = AGE_LEVELS)]
setorder(corr_sexo, age_band)
print(corr_sexo)
fwrite(corr_sexo, "age_manuscript_figures_tables/centrality_correlation_by_sex.csv")

cat("\n=== PageRank correlation between consecutive strata, by population ===\n")
corr_edad <- rbindlist(lapply(c("Women","Men","Combined"), function(pop) {
  rbindlist(lapply(1:(length(AGE_LEVELS)-1), function(i) {
    ab1 <- AGE_LEVELS[i]; ab2 <- AGE_LEVELS[i+1]
    d1 <- resultados[population == pop & age_band == ab1, .(disease, pagerank_1 = pagerank)]
    d2 <- resultados[population == pop & age_band == ab2, .(disease, pagerank_2 = pagerank)]
    comp <- merge(d1, d2, by = "disease")
    if (nrow(comp) < 10) return(NULL)
    test <- suppressWarnings(cor.test(comp$pagerank_1, comp$pagerank_2, method = "spearman"))
    data.table(population = pop, from_band = ab1, to_band = ab2, n_diseases = nrow(comp), spearman_rho = test$estimate)
  }))
}))
print(corr_edad)
fwrite(corr_edad, "age_manuscript_figures_tables/centrality_correlation_by_age_transition.csv")

cat("\nSaved: centrality_correlation_by_sex.csv, centrality_correlation_by_age_transition.csv\n")
