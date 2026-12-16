#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Supplementary Figure S12 (power of the timing analysis).
# Usage: Rscript 06_attenuation_timing/20_timing_power_figure.R

suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
out_dir <- "age_manuscript_figures_tables/"

set.seed(42)
SD_OBSERVADA <- 12.44
N_GRID <- c(10, 50, 100, 250, 500, 1000, 2500, 5000)
EFECTOS <- c(0.1, 0.3, 0.5, 1.0, 1.5)

simular_potencia_t <- function(n, efecto, sd, n_rep = 1000) {
  mean(replicate(n_rep, t.test(rnorm(n, 0, sd), rnorm(n, efecto, sd))$p.value < 0.05))
}

rejilla <- expand.grid(n = N_GRID, efecto = EFECTOS)
rejilla$potencia <- mapply(function(n, e) simular_potencia_t(n, e, SD_OBSERVADA), rejilla$n, rejilla$efecto)

p_a <- ggplot(rejilla, aes(x = n, y = potencia, color = factor(efecto))) +
  geom_hline(yintercept = 0.8, linetype = "dashed", color = "grey50") +
  geom_line(linewidth = 0.8) + geom_point(size = 2) +
  scale_x_log10() +
  theme_minimal(base_size = 10) +
  labs(title = "(a) Theoretical power to detect age-acceleration by conventional testing",
       subtitle = sprintf("SD fixed at observed median (%.2f years); dashed line = 80%% power", SD_OBSERVADA),
       x = "N per group (log scale)", y = "Power", color = "True effect\n(years)")

power_test <- fread(paste0("age_acceleration_results/power_test_v2_321_pairs.csv"))
plot_data <- melt(power_test, id.vars = c("disease_a","disease_b"),
                   measure.vars = c("detection_rate_frac_50","detection_rate_frac_20","detection_rate_frac_10","detection_rate_frac_5"),
                   variable.name = "fraccion", value.name = "tasa_deteccion")
plot_data[, fraccion := factor(fcase(
  fraccion=="detection_rate_frac_50", "50%", fraccion=="detection_rate_frac_20", "20%",
  fraccion=="detection_rate_frac_10", "10%", fraccion=="detection_rate_frac_5", "5%"
), levels = c("50%","20%","10%","5%"))]

p_b <- ggplot(plot_data, aes(x = fraccion, y = tasa_deteccion)) +
  geom_boxplot(fill = "#39767E", alpha = 0.6, outlier.size = 0.5) +
  theme_minimal(base_size = 10) +
  labs(title = "(b) Detectability of the 321 primary-threshold pairs under proportional resampling",
       subtitle = "Median detection: 99.8% (50%), 82.4% (20%), 53.0% (10%), 28.4% (5%)",
       x = "Proportion of original sample size", y = "Detection rate across replicates")

figura_s5 <- p_a / p_b
ggsave(paste0(out_dir, "SuppFigure_S5_power_robustness.pdf"), figura_s5, width = 9, height = 9)
cat("Saved: SuppFigure_S5_power_robustness.pdf\n")
