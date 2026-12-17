#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Figure of the next-diagnosis exercise from next_dx_results.csv (aggregated results only, can be run on any computer).
# Panel a: hit@10 by model; panel b: difference in hit@10 (percentage points); panel c: difference in MRR.
# Usage: Rscript 11_prediction/04_plot_next_dx.R --results next_dx_results.csv --out next_dx_figure.png
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
args <- commandArgs(trailingOnly = TRUE)
get <- function(flag, default) { i <- match(flag, args); if (is.na(i)) default else args[i + 1] }
R <- fread(get("--results", "next_dx_results.csv")); OUT <- get("--out", "next_dx_figure.png")
lv <- c("0-9", "10-19", "20-29", "30-39", "40-49", "50-59", "60-69", "70-79", "80-89", "90+", "All")
R[, stratum := factor(stratum, lv)]
lab <- c(M0 = "M0 global frequency", M1 = "M1 frequency by age", M2 = "M2 pooled network",
         M3 = "M3 pooled network x age frequency", M4 = "M4 age-specific network")
a <- R[kind == "model" & metric == "hit10" & model %in% names(lab)]
a[, model := factor(lab[model], lab)]
dlab <- c(M4_M2 = "age-specific vs pooled network", M4_M3 = "age-specific vs pooled network x age frequency")
mk <- function(m, scale) { d <- R[kind == "difference" & metric == m]
  d[, `:=`(mean = mean * scale, lo = lo * scale, hi = hi * scale, comparison = dlab[model])]; d }
dd <- rbind(mk("hit10", 100)[, panel := "b  hit@10 (percentage points)"], mk("mrr", 1)[, panel := "c  MRR"])
th <- theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1))
pd <- position_dodge(0.5)
ga <- ggplot(a, aes(stratum, mean, colour = model)) + geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.25, position = pd) +
  labs(x = NULL, y = "hit@10, next diagnosis", colour = NULL, title = "a  hit@10 by model") + th + theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 3))
gb <- ggplot(dd, aes(stratum, mean, colour = comparison)) + geom_hline(yintercept = 0, linetype = 2) +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.25, position = pd) + facet_wrap(~panel, ncol = 1, scales = "free_y") +
  labs(x = "Age stratum of the index diagnosis", y = "Difference", colour = NULL) + th + theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2))
if (requireNamespace("patchwork", quietly = TRUE)) {
  g <- patchwork::wrap_plots(ga, gb, widths = c(1, 1))
  ggsave(OUT, g, width = 11, height = 6, dpi = 200)
} else {
  ggsave(sub("\\.png$", "_a.png", OUT), ga, width = 6, height = 5, dpi = 200)
  ggsave(sub("\\.png$", "_bc.png", OUT), gb, width = 6, height = 6, dpi = 200)
}
cat("written:", OUT, "\n")
