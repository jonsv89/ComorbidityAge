#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Similarity between the networks of women and men in each age stratum: Jaccard index of significant
# directed pairs and Spearman correlation of shrunk RR in shared pairs (windows 0-1 and 0-5).
# Usage: Rscript 02_sex_comparison/01_sex_similarity.R

library(data.table)
library(ggplot2)

out_dir <- "./age_range_comorbidities/"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sig <- readRDS("results_by_age_rr/significant_rr_by_age.rds")

age_levels <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")
sig[, age_band := factor(age_band, levels = age_levels)]

window_sel <- "0_5"
min_cases  <- 10

get_edge_set <- function(dt, ab, pop, window_sel, min_cases) {
  sub <- dt[age_band == ab & population == pop & window == window_sel &
              cases_event >= min_cases]
  unique(paste(sub$disease_a, sub$disease_b, sep = "->"))
}

sex_similarity <- rbindlist(lapply(age_levels, function(ab) {
  edges_w <- get_edge_set(sig, ab, "mujeres", window_sel, min_cases)
  edges_m <- get_edge_set(sig, ab, "hombres", window_sel, min_cases)

  n_w <- length(edges_w); n_m <- length(edges_m)
  n_int   <- length(intersect(edges_w, edges_m))
  n_union <- length(union(edges_w, edges_m))
  jaccard <- if (n_union > 0) n_int / n_union else NA_real_

  data.table(age_band = ab, n_mujeres = n_w, n_hombres = n_m,
             n_interseccion = n_int, n_union = n_union, jaccard = jaccard)
}))
sex_similarity[, age_band := factor(age_band, levels = age_levels)]
setorder(sex_similarity, age_band)

sex_similarity[, delta_jaccard := jaccard - shift(jaccard, 1)]

print(sex_similarity)
fwrite(sex_similarity, file.path(out_dir, "sex_jaccard_by_age.csv"))

cat("\nLargest drops in similarity from the previous stratum:\n")
print(sex_similarity[order(delta_jaccard)][!is.na(delta_jaccard)])

p_jaccard <- ggplot(sex_similarity, aes(x = age_band, y = jaccard, group = 1)) +
  geom_line(color = "#39767E", linewidth = 1) +
  geom_point(aes(size = n_union), color = "#39767E") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Structural similarity (Jaccard) of women and men by age group",
       subtitle = "Point size = number of pairs in the union",
       x = "Age group", y = "Jaccard index", size = "Pairs\n(union)")
p_jaccard
ggsave(file.path(out_dir, "sex_jaccard_by_age.pdf"), p_jaccard, width = 9, height = 6)

rr_correlation <- rbindlist(lapply(age_levels, function(ab) {
  sub_w <- sig[age_band == ab & population == "mujeres" & window == window_sel &
                 cases_event >= min_cases]
  sub_m <- sig[age_band == ab & population == "hombres" & window == window_sel &
                 cases_event >= min_cases]
  sub_w[, pair := paste(disease_a, disease_b, sep = "->")]
  sub_m[, pair := paste(disease_a, disease_b, sep = "->")]

  merged <- merge(sub_w[, .(pair, RR_w = RR_shrunk)],
                   sub_m[, .(pair, RR_m = RR_shrunk)], by = "pair")

  if (nrow(merged) < 5) {
    return(data.table(age_band = ab, n_shared = nrow(merged),
                       rho = NA_real_, p_value = NA_real_))
  }
  test <- suppressWarnings(cor.test(merged$RR_w, merged$RR_m, method = "spearman"))
  data.table(age_band = ab, n_shared = nrow(merged),
             rho = unname(test$estimate), p_value = test$p.value)
}))
rr_correlation[, age_band := factor(age_band, levels = age_levels)]
setorder(rr_correlation, age_band)

print(rr_correlation)
fwrite(rr_correlation, file.path(out_dir, "sex_rr_correlation_by_age.csv"))

p_rr_corr <- ggplot(rr_correlation, aes(x = age_band, y = rho, group = 1)) +
  geom_line(color = "#B6453A", linewidth = 1) +
  geom_point(aes(size = n_shared), color = "#B6453A") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "RR correlation in shared pairs, women vs men",
       subtitle = "Pairs significant in both sexes; point size = number of shared pairs",
       x = "Age group", y = "Spearman correlation (shrunk RR)",
       size = "Shared\npairs")
p_rr_corr
ggsave(file.path(out_dir, "sex_rr_correlation_by_age.pdf"), p_rr_corr, width = 9, height = 6)

run_enrichment <- FALSE

if (run_enrichment) {
  all_rr <- readRDS("results_by_age_rr/all_rr_shrunk_by_age.rds")

  enrichment_tab <- rbindlist(lapply(age_levels, function(ab) {
    universe <- all_rr[age_band == ab & window == window_sel &
                          population %in% c("mujeres", "hombres") & is.finite(log_RR)]
    N <- uniqueN(paste(universe$disease_a, universe$disease_b, sep = "->"))

    edges_w <- get_edge_set(sig, ab, "mujeres", window_sel, min_cases)
    edges_m <- get_edge_set(sig, ab, "hombres", window_sel, min_cases)
    K <- length(edges_w); n <- length(edges_m); k <- length(intersect(edges_w, edges_m))

    expected   <- if (N > 0) (K * n) / N else NA_real_
    enrichment <- if (!is.na(expected) && expected > 0) k / expected else NA_real_
    p_val      <- if (N > 0) phyper(k - 1, K, N - K, n, lower.tail = FALSE) else NA_real_

    data.table(age_band = ab, N_universo = N, K_mujeres = K, n_hombres = n,
               k_observado = k, expected_overlap = expected,
               enrichment = enrichment, p_hypergeom = p_val)
  }))
  enrichment_tab[, age_band := factor(age_band, levels = age_levels)]
  print(enrichment_tab)
  fwrite(enrichment_tab, file.path(out_dir, "sex_enrichment_by_age.csv"))

  p_enrich <- ggplot(enrichment_tab, aes(x = age_band, y = enrichment, group = 1)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
    geom_line(color = "#39767E", linewidth = 1) +
    geom_point(color = "#39767E", size = 2) +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = "Enrichment of the women-men overlap over chance",
         subtitle = "Dashed line: overlap expected by chance (enrichment = 1)",
         x = "Age group", y = "Enrichment (observed / expected)")
  p_enrich
  ggsave(file.path(out_dir, "sex_enrichment_by_age.pdf"), p_enrich, width = 9, height = 6)
}

if (requireNamespace("changepoint", quietly = TRUE)) {
  library(changepoint)

  sex_similarity_reliable <- sex_similarity[age_band != "90+"]
  jac_vec <- sex_similarity_reliable$jaccard

  cat("\n--- AMOC (single change point), without 90+ ---\n")
  if (sum(!is.na(jac_vec)) >= 4) {
    cpt_amoc <- cpt.mean(jac_vec[!is.na(jac_vec)], method = "AMOC")
    idx <- cpts(cpt_amoc)
    if (length(idx) == 0) {
      cat("With the default penalty (MBIC), no change in mean\n")
      cat("exceeds the significance threshold with n=9. Full object:\n")
      print(cpt_amoc)
    } else {
      cat(sprintf("Change point: between '%s' and '%s'\n",
                  sex_similarity_reliable$age_band[idx],
                  sex_similarity_reliable$age_band[idx + 1]))
    }
  }

  cat("\n--- AMOC with AIC penalty (exploratory) ---\n")
  cpt_amoc_aic <- cpt.mean(jac_vec[!is.na(jac_vec)], method = "AMOC", penalty = "AIC")
  idx_aic <- cpts(cpt_amoc_aic)
  if (length(idx_aic) > 0) {
    cat(sprintf("Best change point (not necessarily significant): between '%s' and '%s'\n",
                sex_similarity_reliable$age_band[idx_aic],
                sex_similarity_reliable$age_band[idx_aic + 1]))
  } else {
    cat("No change point with the AIC penalty either.\n")
  }

  cat("\n--- BinSeg with Q=2 (two change points), without 90+ ---\n")
  if (sum(!is.na(jac_vec)) >= 6) {
    cpt_binseg <- cpt.mean(jac_vec[!is.na(jac_vec)], method = "BinSeg", Q = 2)
    idx2 <- cpts(cpt_binseg)
    for (i in idx2) {
      cat(sprintf("Change point: between '%s' and '%s'\n",
                  sex_similarity_reliable$age_band[i],
                  sex_similarity_reliable$age_band[i + 1]))
    }
  }
} else {
  cat("\nPaquete 'changepoint' no instalado -- install.packages('changepoint') si quieres esta parte.\n")
}

library(patchwork)

p1 <- ggplot(sex_similarity, aes(x = age_band, y = jaccard, group = 1)) +
  geom_line(color = "#39767E", linewidth = 1) +
  geom_point(aes(size = n_union), color = "#39767E") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank()) +
  labs(y = "Jaccard index", size = "Pairs\n(union)",
       title = "Similitud estructural (Jaccard)")

p2 <- ggplot(rr_correlation, aes(x = age_band, y = rho, group = 1)) +
  geom_line(color = "#B6453A", linewidth = 1) +
  geom_point(aes(size = n_shared), color = "#B6453A") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Age group", y = "Spearman correlation (RR)",
       size = "Shared\npairs",
       title = "Magnitude correlation (shared pairs)")

p_combined <- (p1 / p2) +
  plot_annotation(title = "Convergencia y divergencia entre sexos por edad",
                   subtitle = "90+ is shown but is based on few pairs")
p_combined

ggsave(file.path(out_dir, "sex_convergence_combined.pdf"), p_combined, width = 9, height = 9)
