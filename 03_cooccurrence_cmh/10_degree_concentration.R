#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Concentration of the degree distribution by age stratum: Gini coefficient and share of edges
# involving the most connected diagnoses (Supplementary Table S5).
# Usage: Rscript 03_cooccurrence_cmh/10_degree_concentration.R

suppressPackageStartupMessages(library(data.table))

SIG_FILTER <- quote(lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10)
AGE_LEVELS <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")

sig <- readRDS("results_by_age_rr/significant_rr_by_age.rds")
sig_total <- sig[window == "0_5" & population == "total" & eval(SIG_FILTER)]

gini <- function(x) {
  x <- sort(x)
  n <- length(x)
  if (n <= 1 || sum(x) == 0) return(NA_real_)
  (2 * sum(seq_len(n) * x) / (n * sum(x))) - (n + 1) / n
}

resultados <- rbindlist(lapply(AGE_LEVELS, function(ab) {
  sub <- sig_total[age_band == ab]
  if (nrow(sub) == 0) return(NULL)

  grados <- rbindlist(list(sub[, .(disease = disease_a)], sub[, .(disease = disease_b)]))[, .N, by = disease]
  setnames(grados, "N", "degree")
  setorder(grados, -degree)

  n_diseases <- nrow(grados)
  n_edges <- nrow(sub)

  pct_top <- function(n_top) {
    top_diseases <- grados$disease[seq_len(min(n_top, n_diseases))]
    n_involved <- sub[disease_a %in% top_diseases | disease_b %in% top_diseases, .N]
    100 * n_involved / n_edges
  }

  data.table(age_band = ab, n_diseases = n_diseases, n_edges = n_edges,
             pct_edges_top10 = pct_top(10), pct_edges_top20 = pct_top(20), pct_edges_top50 = pct_top(50),
             max_degree = max(grados$degree), median_degree = median(grados$degree),
             gini_degree = gini(grados$degree))
}))

resultados[, age_band := factor(age_band, levels = AGE_LEVELS)]
setorder(resultados, age_band)
cat("=== Degree-distribution concentration by age (combined population) ===\n")
print(resultados)

fwrite(resultados, "age_manuscript_figures_tables/SupplementaryTable_S4_degree_concentration.csv")
cat("\nSaved: SupplementaryTable_S4_degree_concentration.csv\n")
