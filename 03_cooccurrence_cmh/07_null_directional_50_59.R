#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Degree-preserving null model for the overlap (directional network randomised by directed
# double-edge swaps), 50-59 years, combined population.
# Usage: Rscript 03_cooccurrence_cmh/07_null_directional_50_59.R

suppressPackageStartupMessages({library(data.table); library(igraph)})

AGE_BAND <- "50-60"
POPULATION <- "total"
N_NULL <- 1000
SIG_FILTER <- quote(lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10)

cat("Reading the directional network...\n")
sig <- readRDS("results_by_age_rr/significant_rr_by_age.rds")
ours <- sig[age_band == AGE_BAND & population == POPULATION & window == "0_5" & eval(SIG_FILTER),
            .(disease_a, disease_b)]
cat(sprintf("Directional network: %d directed edges, %d nodes\n",
            nrow(ours), uniqueN(c(ours$disease_a, ours$disease_b))))

cmh_file <- "dervic_cmh_results/dervic_style_significant_all_windows.csv"
if (!file.exists(cmh_file)) stop(sprintf("File not found: %s", cmh_file))
cmh_raw <- fread(cmh_file)
cat("Columns of the CMH file:\n")
print(colnames(cmh_raw))
cat("\nFirst rows:\n")
print(head(cmh_raw))

cat("\nValues of 'sex':\n")
print(table(cmh_raw$sex))
cat("\nValues of 'age_group':\n")
print(table(cmh_raw$age_group))

AGE_LEVELS <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")
AGE_GROUP_MAP <- setNames(1:10, AGE_LEVELS)
age_group_buscado <- AGE_GROUP_MAP[[AGE_BAND]]
cat(sprintf("\nUsing age_group=%d for stratum '%s'\n", age_group_buscado, AGE_BAND))

if (POPULATION == "total") {
  cmh_total_file <- "dervic_cmh_results/dervic_style_significant_all_windows_total.csv"
  if (!file.exists(cmh_total_file)) stop(sprintf("No se encuentra %s", cmh_total_file))
  cmh_total_raw <- fread(cmh_total_file)
  cat("\nColumns of the combined CMH file:\n"); print(colnames(cmh_total_raw))
  cmh <- cmh_total_raw[age_group == age_group_buscado]
} else {
  sexo_buscado <- if (POPULATION == "mujeres") "F" else "M"
  cmh <- cmh_raw[age_group == age_group_buscado & sex == sexo_buscado]
}
cat(sprintf("CMH network (stratum %s, population %s): %d undirected pairs\n", AGE_BAND, POPULATION, nrow(cmh)))

cmh_pairs <- unique(paste(pmin(cmh$disease_a, cmh$disease_b), pmax(cmh$disease_a, cmh$disease_b), sep = "_"))

compute_overlap <- function(edges_directed) {
  pares_no_dirigidos <- unique(paste(pmin(edges_directed$disease_a, edges_directed$disease_b),
                                       pmax(edges_directed$disease_a, edges_directed$disease_b), sep = "_"))
  length(intersect(pares_no_dirigidos, cmh_pairs))
}

overlap_observado <- compute_overlap(ours)
cat(sprintf("\nObserved overlap: %d pairs\n", overlap_observado))

g <- graph_from_data_frame(ours, directed = TRUE)
cat(sprintf("Graph: %d nodes, %d edges\n", vcount(g), ecount(g)))

cat(sprintf("Generating %d null networks (directed double-edge swap preserving in- and out-degree)...\n", N_NULL))
set.seed(1)
overlaps_nulos <- integer(N_NULL)
for (r in seq_len(N_NULL)) {
  g_null <- tryCatch(
    rewire(g, keeping_degseq(loops = FALSE, niter = ecount(g) * 10)),
    error = function(e) NULL
  )
  if (is.null(g_null)) { overlaps_nulos[r] <- NA; next }
  edges_null <- as_data_frame(g_null, what = "edges")
  setDT(edges_null)
  setnames(edges_null, c("from", "to"), c("disease_a", "disease_b"))
  overlaps_nulos[r] <- compute_overlap(edges_null)
  if (r %% 100 == 0) cat(sprintf("  ...%d/%d\n", r, N_NULL))
}

overlaps_nulos <- overlaps_nulos[!is.na(overlaps_nulos)]
cat(sprintf("\n=== Result (%d valid replicates) ===\n", length(overlaps_nulos)))
cat(sprintf("Observed overlap: %d\n", overlap_observado))
cat(sprintf("Degree-preserving null: mean=%.1f, range=[%d, %d]\n",
            mean(overlaps_nulos), min(overlaps_nulos), max(overlaps_nulos)))
p_empirico <- mean(overlaps_nulos >= overlap_observado)
cat(sprintf("Empirical p (null >= observed): %.4f\n", p_empirico))
cat(sprintf("Enrichment over the degree-preserving null: %.2fx\n", overlap_observado / mean(overlaps_nulos)))

fwrite(data.table(overlap_nulo = overlaps_nulos), "dervic_cmh_results/degree_preserving_null_50_60_total.csv")
cat("\nSaved: dervic_cmh_results/degree_preserving_null_50_60_total.csv\n")
