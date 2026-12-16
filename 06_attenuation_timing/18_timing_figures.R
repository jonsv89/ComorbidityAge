#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Figures of the timing analysis (Supplementary Figure S11).
# Usage: Rscript 06_attenuation_timing/18_timing_figures.R

library(data.table)
library(ggplot2)

out_dir <- "./age_acceleration_results/"
global_shrunk <- readRDS(file.path(out_dir, "age_acceleration_global_shrunk.rds"))
icd_labels <- fread("icd10_3char_labels.csv")

global_shrunk[, CI_low_shrunk  := diff_anos_shrunk - 1.96 * se_shrunk]
global_shrunk[, CI_high_shrunk := diff_anos_shrunk + 1.96 * se_shrunk]

vignette_codes <- list("Type 2 diabetes (E11)" = "E11", "Alzheimer disease (G30)" = "G30")

vignette_data <- rbindlist(lapply(names(vignette_codes), function(nm) {
  code <- vignette_codes[[nm]]
  sub <- global_shrunk[disease_a == code & lfsr <= 0.05 & CI_high_shrunk <= -0.1]
  if (nrow(sub) == 0) return(NULL)
  sub <- merge(sub, icd_labels[, .(code, description)], by.x = "disease_b", by.y = "code", all.x = TRUE)
  sub[, indice := nm]
  sub[, adelanto := -diff_anos_shrunk]
  sub[, ci_low  := -CI_high_shrunk]
  sub[, ci_high := -CI_low_shrunk]
  sub
}))

vignette_data[, etiqueta := sprintf("%s (%s)", description, disease_b)]
vignette_data[, etiqueta := factor(etiqueta, levels = etiqueta[order(adelanto)])]

p1 <- ggplot(vignette_data, aes(x = adelanto, y = etiqueta)) +
  geom_pointrange(aes(xmin = ci_low, xmax = ci_high), size = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  facet_wrap(~indice, scales = "free_y", ncol = 1) +
  theme_minimal(base_size = 11) +
  labs(title = "Age-of-onset acceleration of complications following diagnosis",
       subtitle = "Shrunk estimate +/- 95% CI; positive = earlier diagnosis than matched controls",
       x = "Years earlier than matched controls", y = NULL)
p1
ggsave(file.path(out_dir, "forest_plot_diabetes_alzheimer.pdf"), p1, width = 8, height = 7)

p2 <- ggplot(global_shrunk, aes(x = diff_anos_shrunk)) +
  geom_histogram(bins = 200, fill = "#39767E", alpha = 0.8) +
  geom_vline(xintercept = c(-0.1, -0.5), linetype = "dashed", color = c("grey40", "black")) +
  annotate("text", x = -0.1, y = Inf, label = "0.1 anos", vjust = 2, hjust = 1.1, size = 3, color = "grey40") +
  annotate("text", x = -0.5, y = Inf, label = "0.5 anos", vjust = 2, hjust = 1.1, size = 3, color = "black") +
  coord_cartesian(xlim = c(-3, 3)) +
  theme_minimal(base_size = 11) +
  labs(title = "Distribution of shrunk age-acceleration estimates across all 144,018 tested pairs",
       subtitle = "Narrow peak near zero reflects a pervasive, small, likely surveillance-driven signal;\nthe long tail beyond the magnitude threshold reflects genuine clinical complications",
       x = "Shrunk difference in years (negative = earlier in exposed group)", y = "Number of pairs")
p2
ggsave(file.path(out_dir, "distribution_threshold_justification.pdf"), p2, width = 9, height = 6)
