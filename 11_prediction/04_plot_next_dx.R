#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Figure of the next-diagnosis exercise from next_dx_results*.csv (aggregated results only, can be run on any computer).
# Panel a: hit@10 by model and age stratum of the index diagnosis.
# Panel b: difference in hit@10 (percentage points) of each model with respect to the age-frequency baseline (M1).
# Panel c: difference in hit@10 (percentage points) of the age-specific network (M4) with respect to M2, M3 and M1.
# Bars are 95% bootstrap intervals over individuals (200 resamples). Colour follows the model in every panel.
# Usage: Rscript 11_prediction/04_plot_next_dx.R --results next_dx_results_shrink20.csv --out next_dx_figure.png
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
args <- commandArgs(trailingOnly = TRUE)
get <- function(flag, default) { i <- match(flag, args); if (is.na(i)) default else args[i + 1] }
R <- fread(get("--results", "next_dx_results_shrink20.csv")); OUT <- get("--out", "next_dx_figure.png")
lv <- c("0-9", "10-19", "20-29", "30-39", "40-49", "50-59", "60-69", "70-79", "80-89", "90+", "All")
R[, stratum := factor(stratum, lv)]
# One colour and one shape per model; blue, orange and aqua are the first three slots of the validated categorical palette.
lab <- c(M1 = "M1 frequency by age", M2 = "M2 pooled network", M3 = "M3 pooled network x age frequency", M4 = "M4 age-specific network")
col <- c(M1 = "#333333", M2 = "#f47230", M3 = "#00b894", M4 = "#257de0")
shp <- c(M1 = 18, M2 = 16, M3 = 15, M4 = 17)
cl <- setNames(col, lab); sl <- setNames(shp, lab)
th <- theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
  axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom", plot.title = element_text(face = "bold", size = 9))
pd <- position_dodge(0.65)
scl <- function() list(scale_colour_manual(values = cl), scale_shape_manual(values = sl))
a <- R[kind == "model" & metric == "hit10" & model %in% names(lab)]
a[, `:=`(mean = mean * 100, lo = lo * 100, hi = hi * 100, model = factor(lab[model], lab))]
ga <- ggplot(a, aes(stratum, mean, colour = model, shape = model)) +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.3, linewidth = 0.4, position = pd) + scl() +
  labs(x = NULL, y = "hit@10 (% of index diagnoses)", colour = NULL, shape = NULL, title = "a  Next recorded diagnosis ranked in the top ten") +
  th + guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
# panel b: each model minus M1
b <- R[kind == "difference" & metric == "hit10" & model %in% c("M2_M1", "M3_M1", "M4_M1")]
b[, `:=`(m = sub("_M1", "", model), mean = mean * 100, lo = lo * 100, hi = hi * 100)]
b[, model := factor(lab[m], lab)]
gb <- ggplot(b, aes(stratum, mean, colour = model, shape = model)) + geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.3, linewidth = 0.4, position = position_dodge(0.6)) + scl() +
  labs(x = "Age stratum of the index diagnosis", y = "Difference in hit@10 (points)", colour = NULL, shape = NULL,
       title = "b  Each model relative to age frequency (M1)") + th + guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
# panel c: M4 minus each reference
cc <- R[kind == "difference" & metric == "hit10" & model %in% c("M4_M2", "M4_M3", "M4_M1")]
cc[, `:=`(m = sub("M4_", "", model), mean = mean * 100, lo = lo * 100, hi = hi * 100)]
cc[, model := factor(lab[m], lab[c("M2", "M3", "M1")])]
gc <- ggplot(cc, aes(stratum, mean, colour = model, shape = model)) + geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.3, linewidth = 0.4, position = position_dodge(0.6)) + scl() +
  labs(x = "Age stratum of the index diagnosis", y = "Gain of M4 in hit@10 (points)", colour = "M4 minus:", shape = "M4 minus:",
       title = "c  Gain of the age-specific network over each reference") + th + guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
if (requireNamespace("patchwork", quietly = TRUE)) {
  g <- ga / (gb | gc) + patchwork::plot_layout(heights = c(1, 1))
  ggsave(OUT, g, width = 11, height = 9, dpi = 200)
  ggsave(sub("\\.png$", ".pdf", OUT), g, width = 11, height = 9)
} else {
  ggsave(sub("\\.png$", "_a.png", OUT), ga, width = 6, height = 5, dpi = 200)
  ggsave(sub("\\.png$", "_b.png", OUT), gb, width = 6, height = 5, dpi = 200)
  ggsave(sub("\\.png$", "_c.png", OUT), gc, width = 6, height = 5, dpi = 200)
}
cat("written:", OUT, "\n")
