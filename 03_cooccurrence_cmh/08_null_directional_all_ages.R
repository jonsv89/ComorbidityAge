#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Degree-preserving null model with the directional network randomised, all age strata and populations
# (Supplementary Table S4; Supplementary Figure S4).
# Usage: Rscript 03_cooccurrence_cmh/08_null_directional_all_ages.R

suppressPackageStartupMessages({library(data.table); library(igraph)})

AGE_LEVELS <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")
AGE_GROUP_MAP <- setNames(1:10, AGE_LEVELS)
SIG_FILTER <- quote(lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10)
N_NULL <- 1000

cat("Reading the directional network (all strata)...\n")
sig <- readRDS("results_by_age_rr/significant_rr_by_age.rds")

cat("Reading the CMH networks (by sex and combined)...\n")
cmh_sex <- fread("dervic_cmh_results/dervic_style_significant_all_windows.csv")
cmh_total <- fread("dervic_cmh_results/dervic_style_significant_all_windows_total.csv")

compute_overlap <- function(edges_directed, cmh_pairs) {
  pares <- unique(paste(pmin(edges_directed$disease_a, edges_directed$disease_b),
                          pmax(edges_directed$disease_a, edges_directed$disease_b), sep = "_"))
  length(intersect(pares, cmh_pairs))
}

run_one <- function(ab, pop_ours, pop_cmh_label) {
  ours <- sig[age_band == ab & population == pop_ours & window == "0_5" & eval(SIG_FILTER),
              .(disease_a, disease_b)]
  if (nrow(ours) < 20) return(NULL)

  age_group_val <- AGE_GROUP_MAP[[ab]]
  if (pop_cmh_label == "total") {
    cmh_sub <- cmh_total[age_group == age_group_val]
  } else {
    sexo <- if (pop_cmh_label == "mujeres") "F" else "M"
    cmh_sub <- cmh_sex[age_group == age_group_val & sex == sexo]
  }
  if (nrow(cmh_sub) < 20) return(NULL)
  cmh_pairs <- unique(paste(pmin(cmh_sub$disease_a, cmh_sub$disease_b), pmax(cmh_sub$disease_a, cmh_sub$disease_b), sep = "_"))

  overlap_obs <- compute_overlap(ours, cmh_pairs)

  g <- graph_from_data_frame(ours, directed = TRUE)
  set.seed(1)
  overlaps_null <- integer(N_NULL)
  for (r in seq_len(N_NULL)) {
    g_null <- tryCatch(rewire(g, keeping_degseq(loops = FALSE, niter = ecount(g) * 10)), error = function(e) NULL)
    if (is.null(g_null)) { overlaps_null[r] <- NA; next }
    edges_null <- setDT(as_data_frame(g_null, what = "edges"))
    setnames(edges_null, c("from", "to"), c("disease_a", "disease_b"))
    overlaps_null[r] <- compute_overlap(edges_null, cmh_pairs)
  }
  overlaps_null <- overlaps_null[!is.na(overlaps_null)]

  data.table(age_band = ab, population = pop_ours, n_ours = nrow(ours), n_cmh = nrow(cmh_sub),
             overlap_observado = overlap_obs, overlap_nulo_medio = mean(overlaps_null),
             p_empirico = mean(overlaps_null >= overlap_obs),
             enriquecimiento = overlap_obs / mean(overlaps_null))
}

resultados <- list()
for (pop_ours in c("mujeres", "hombres", "total")) {
  pop_cmh_label <- pop_ours
  for (ab in AGE_LEVELS) {
    cat(sprintf("%s / %s...\n", pop_ours, ab))
    r <- tryCatch(run_one(ab, pop_ours, pop_cmh_label), error = function(e) { cat(sprintf("  ERROR: %s\n", conditionMessage(e))); NULL })
    if (!is.null(r)) resultados[[paste(pop_ours, ab)]] <- r
  }
}

resultados_dt <- rbindlist(resultados, fill = TRUE)
setorder(resultados_dt, population, age_band)
print(resultados_dt)
fwrite(resultados_dt, "dervic_cmh_results/degree_preserving_null_all_ages.csv")
cat("\nSaved: dervic_cmh_results/degree_preserving_null_all_ages.csv\n")
