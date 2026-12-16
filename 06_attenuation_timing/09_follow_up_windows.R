#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Network size and sex similarity across follow-up windows (Supplementary Figure S10; Tables S17-S18).
# Usage: Rscript 06_attenuation_timing/09_follow_up_windows.R

library(data.table)
library(ggplot2)

age_range_dir  <- "./age_range_comorbidities/"
manuscript_dir <- "./age_manuscript_figures_tables/"
dir.create(manuscript_dir, recursive = TRUE, showWarnings = FALSE)

age_levels <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")
cumulative_windows <- c("0_1","0_2","0_3","0_4","0_5")
pop_label_en <- c(mujeres = "Women", hombres = "Men", total = "Combined")

sig <- readRDS("results_by_age_rr/significant_rr_by_age.rds")
sig[, age_band := factor(age_band, levels = age_levels)]

network_by_window <- sig[window %in% cumulative_windows & population %in% c("mujeres", "hombres", "total"),
                          .(n_edges = .N, n_nodes = uniqueN(c(disease_a, disease_b))),
                          by = .(age_band, population, window)]
network_by_window[, window_n := as.integer(gsub("0_", "", window))]
network_by_window[, population_en := factor(pop_label_en[population], levels = c("Women", "Men", "Combined"))]

cat("=== Network size by stratum x sex x window ===\n")
print(network_by_window[order(population, age_band, window_n)])
fwrite(network_by_window, file.path(age_range_dir, "network_size_by_window_age_sex.csv"))

growth_rate <- dcast(network_by_window, age_band + population_en ~ window,
                      value.var = "n_edges")
growth_rate[, ratio_0_5_vs_0_1 := `0_5` / `0_1`]
setorder(growth_rate, population_en, age_band)

cat("\n=== Network growth (ratio 0-5 / 0-1), by stratum x sex ===\n")
print(growth_rate[, .(age_band, population_en, n_0_1 = `0_1`, n_0_5 = `0_5`, ratio_0_5_vs_0_1)])
fwrite(growth_rate, file.path(age_range_dir, "network_growth_rate_by_age_sex.csv"))

p_growth <- ggplot(network_by_window, aes(x = window_n, y = n_edges, color = age_band, group = age_band)) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.5) +
  facet_wrap(~population_en, scales = "free_y") +
  scale_color_viridis_d(option = "plasma") +
  scale_x_continuous(breaks = 1:5, labels = cumulative_windows) +
  theme_minimal(base_size = 11) +
  labs(title = "Network growth across cumulative follow-up windows, by age and sex",
       subtitle = "Does widening the follow-up window add proportionally more pairs at some ages than others?",
       x = "Cumulative window", y = "N significant pairs", color = "Age band")
p_growth
ggsave(file.path(manuscript_dir, "Figure_CC_network_growth_by_window.pdf"), p_growth, width = 12, height = 5)

p_ratio <- ggplot(growth_rate[age_band != "90+"], aes(x = age_band, y = ratio_0_5_vs_0_1, color = population_en, group = population_en)) +
  geom_line(linewidth = 0.7) + geom_point(size = 2) +
  scale_color_manual(values = c(Women = "#B6453A", Men = "#4A75A9", Combined = "#39767E")) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Network growth rate (0-5-year vs. 0-1-year window), by age and sex",
       subtitle = paste0("Higher ratio = wider window adds proportionally more pairs at that age. ",
                          "90+ excluded (small base: n=25 in men at 0-1y inflates the ratio to 21x; see text/table for exact value)."),
       x = "Age band", y = "Ratio: N pairs (0-5y) / N pairs (0-1y)", color = NULL)
p_ratio
ggsave(file.path(manuscript_dir, "Figure_CC2_network_growth_ratio.pdf"), p_ratio, width = 8, height = 6)

compute_sex_similarity <- function(win) {
  jaccard_tab <- rbindlist(lapply(age_levels, function(ab) {
    edges_w <- unique(paste(sig[age_band == ab & population == "mujeres" & window == win, disease_a],
                             sig[age_band == ab & population == "mujeres" & window == win, disease_b], sep = "->"))
    edges_m <- unique(paste(sig[age_band == ab & population == "hombres" & window == win, disease_a],
                             sig[age_band == ab & population == "hombres" & window == win, disease_b], sep = "->"))
    n_int <- length(intersect(edges_w, edges_m))
    n_union <- length(union(edges_w, edges_m))
    data.table(age_band = ab, window = win, n_union = n_union,
               jaccard = if (n_union > 0) n_int / n_union else NA_real_)
  }))

  rho_tab <- rbindlist(lapply(age_levels, function(ab) {
    sub_w <- sig[age_band == ab & population == "mujeres" & window == win]
    sub_m <- sig[age_band == ab & population == "hombres" & window == win]
    sub_w[, pair := paste(disease_a, disease_b, sep = "->")]
    sub_m[, pair := paste(disease_a, disease_b, sep = "->")]
    merged <- merge(sub_w[, .(pair, RR_w = RR_shrunk)], sub_m[, .(pair, RR_m = RR_shrunk)], by = "pair")
    if (nrow(merged) < 5) return(data.table(age_band = ab, window = win, n_shared = nrow(merged), rho = NA_real_))
    test <- suppressWarnings(cor.test(merged$RR_w, merged$RR_m, method = "spearman"))
    data.table(age_band = ab, window = win, n_shared = nrow(merged), rho = unname(test$estimate))
  }))

  merge(jaccard_tab, rho_tab, by = c("age_band", "window"))
}

cat("\nComputing sex similarity for window 0_1...\n")
sim_0_1 <- compute_sex_similarity("0_1")
cat("Computing sex similarity for window 0_5...\n")
sim_0_5 <- compute_sex_similarity("0_5")

sex_sim_compare <- rbind(sim_0_1, sim_0_5)
sex_sim_compare[, age_band := factor(age_band, levels = age_levels)]
sex_sim_compare[, window_label := fifelse(window == "0_1", "0-1 year", "0-5 years")]

cat("\n=== Jaccard and RR correlation, window 0-1 vs 0-5 ===\n")
print(sex_sim_compare[order(window, age_band)])
fwrite(sex_sim_compare, file.path(age_range_dir, "sex_similarity_window_comparison.csv"))

p_jaccard_cmp <- ggplot(sex_sim_compare, aes(x = age_band, y = jaccard, color = window_label, group = window_label)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Sex-specific network similarity (Jaccard): 0-1-year vs. 0-5-year window",
       subtitle = "Does the trough at 20-30 and secondary peak at 60-70 hold with a much shorter window?",
       x = "Age band", y = "Jaccard index", color = "Window")
p_jaccard_cmp
ggsave(file.path(manuscript_dir, "Figure_CC3_sex_jaccard_window_comparison.pdf"), p_jaccard_cmp, width = 9, height = 6)

p_rho_cmp <- ggplot(sex_sim_compare, aes(x = age_band, y = rho, color = window_label, group = window_label)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Sex-specific RR-magnitude concordance: 0-1-year vs. 0-5-year window",
       x = "Age band", y = "Spearman correlation (RR)", color = "Window")
p_rho_cmp
ggsave(file.path(manuscript_dir, "Figure_CC4_sex_rho_window_comparison.pdf"), p_rho_cmp, width = 9, height = 6)

cat("\nSaved in", manuscript_dir, ":\n")
cat("  Figure_CC_network_growth_by_window.pdf\n")
cat("  Figure_CC2_network_growth_ratio.pdf\n")
cat("  Figure_CC3_sex_jaccard_window_comparison.pdf\n")
cat("  Figure_CC4_sex_rho_window_comparison.pdf\n")
