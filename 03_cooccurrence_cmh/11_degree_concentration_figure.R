#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Supplementary Figure S3 (degree concentration across age).
# Usage: Rscript 03_cooccurrence_cmh/11_degree_concentration_figure.R

suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})

AGE_LEVELS <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")
manuscript_dir <- "./age_manuscript_figures_tables/"

dat <- fread(file.path(manuscript_dir, "SupplementaryTable_S4_degree_concentration.csv"))
dat[, age_band := factor(age_band, levels = AGE_LEVELS)]

p_a <- ggplot(dat, aes(x = age_band, y = gini_degree, group = 1)) +
  geom_hline(yintercept = mean(dat$gini_degree), linetype = "dashed", color = "grey60") +
  geom_line(color = "#39767E", linewidth = 0.8) +
  geom_point(color = "#39767E", size = 2.5) +
  coord_cartesian(ylim = c(0.55, 0.68)) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "(a) Gini coefficient of degree distribution",
       subtitle = "Stable across the life course (0.60-0.65)",
       x = "Age band", y = "Gini coefficient")

plot_data_b <- melt(dat, id.vars = "age_band",
                     measure.vars = c("pct_edges_top10", "pct_edges_top20", "pct_edges_top50"),
                     variable.name = "top_n", value.name = "pct")
plot_data_b[, top_n := factor(fcase(
  top_n == "pct_edges_top10", "Top 10 diseases",
  top_n == "pct_edges_top20", "Top 20 diseases",
  top_n == "pct_edges_top50", "Top 50 diseases"
), levels = c("Top 10 diseases", "Top 20 diseases", "Top 50 diseases"))]

p_b <- ggplot(plot_data_b, aes(x = age_band, y = pct, color = top_n, group = top_n)) +
  geom_line(linewidth = 0.7) + geom_point(size = 2) +
  scale_color_manual(values = c("Top 10 diseases" = "#B6453A", "Top 20 diseases" = "#D98B3F", "Top 50 diseases" = "#4A75A9")) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "(b) Share of edges involving the highest-degree diseases",
       subtitle = "More variable, reflecting differences in overall network size",
       x = "Age band", y = "% of all edges", color = NULL)

p_combined <- p_a + p_b
p_combined
ggsave(file.path(manuscript_dir, "Figure_S2_degree_concentration.pdf"), p_combined, width = 13, height = 5.5)
cat("Saved: Figure_S2_degree_concentration.pdf\n")
