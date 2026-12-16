#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Recovery of directional pairs by the co-occurrence network and RR concordance, by age stratum.
# Usage: Rscript 03_cooccurrence_cmh/06_overlap_plots.R

library(data.table)
library(ggplot2)

out_dir <- "./dervic_cmh_results/"
age_levels <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")

comparison <- fread(file.path(out_dir, "ours_vs_dervic_comparison.csv"))
comparison[, age_band := factor(age_band, levels = age_levels)]

p_recovery <- ggplot(comparison, aes(x = age_band, y = pct_ours_recuperado_por_dervic,
                                      color = population, group = population)) +
  geom_line(linewidth = 1) + geom_point(size = 2) +
  scale_color_manual(values = c(mujeres = "#B6453A", hombres = "#4A75A9")) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ylim(0, 100) +
  labs(title = "Percentage of directional pairs also detected by the CMH network",
       subtitle = "100% = every directional pair is also found by the CMH network",
       x = "Age group", y = "% recuperado", color = "Population")
p_recovery
ggsave(file.path(out_dir, "recovery_rate_by_age.pdf"), p_recovery, width = 9, height = 6)

ours <- readRDS("results_by_age_rr/significant_rr_by_age.rds")
ours <- ours[window == "0_5" & population %in% c("mujeres", "hombres"),
             .(disease_a, disease_b, age_band, population, RR_ours = RR_shrunk)]

dervic <- fread(file.path(out_dir, "dervic_style_significant_all_windows.csv"))
dervic[, age_band := age_levels[age_group]]
dervic[, population := fifelse(sex == "F", "mujeres", "hombres")]
dervic <- dervic[, .(disease_a, disease_b, age_band, population, RR_dervic = RR)]

shared <- merge(ours, dervic, by = c("disease_a", "disease_b", "age_band", "population"))
cat(sprintf("Pairs shared by both methods (combined): %d\n", nrow(shared)))

rr_concordance <- shared[, {
  if (.N < 5) {
    list(n_shared = .N, rho = NA_real_)
  } else {
    test <- suppressWarnings(cor.test(RR_ours, RR_dervic, method = "spearman"))
    list(n_shared = .N, rho = unname(test$estimate))
  }
}, by = .(age_band, population)]
rr_concordance[, age_band := factor(age_band, levels = age_levels)]
setorder(rr_concordance, age_band, population)
print(rr_concordance)
fwrite(rr_concordance, file.path(out_dir, "rr_concordance_by_age.csv"))

p_concordance <- ggplot(rr_concordance, aes(x = age_band, y = rho, color = population, group = population)) +
  geom_line(linewidth = 1) + geom_point(aes(size = n_shared)) +
  scale_color_manual(values = c(mujeres = "#B6453A", hombres = "#4A75A9")) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "RR concordance in shared pairs: directional (shrunk) vs CMH",
       x = "Age group", y = "Spearman correlation (RR)",
       color = "Population", size = "Shared\npairs")
p_concordance
ggsave(file.path(out_dir, "rr_concordance_by_age.pdf"), p_concordance, width = 9, height = 6)

example_ab <- "60-70"; example_pop <- "mujeres"
p_scatter <- ggplot(shared[age_band == example_ab & population == example_pop],
                     aes(x = RR_dervic, y = RR_ours)) +
  geom_point(alpha = 0.15, size = 0.5) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
  scale_x_log10() + scale_y_log10() +
  theme_minimal(base_size = 11) +
  labs(title = sprintf("Directional RR vs CMH RR, %s, %s (shared pairs)", example_pop, example_ab),
       x = "RR Dervic-style (CMH)", y = "RR nuestro (shrunk)")
p_scatter
ggsave(file.path(out_dir, sprintf("rr_scatter_%s_%s.pdf", example_pop, example_ab)), p_scatter, width = 7, height = 7)
