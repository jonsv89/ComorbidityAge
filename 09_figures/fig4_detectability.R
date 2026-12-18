#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Figure 4. Persistence of risk mostly reflects detectability; some age patterns do not.
#   a  median position of the ICD-10 categories by age group (attenuation against persistence)
#   b  persistence of each category against exposed sample size and background incidence
#   c  overlap between the networks of women and men with follow-up of up to one and up to five years
# Inputs are aggregated files: Supplementary Data 1, the category-level file written by
# 06_attenuation_timing/08_persistence_category_adjusted.R, and the values of Supplementary Table S18.
# Usage: Rscript 09_figures/fig4_detectability.R --data1 Supplementary_Data_1_category_position_robustness.csv \
#          --conf age_range_comorbidities/v2_persist_vs_confounders_by_category.csv \
#          --windows sex_similarity_by_window.csv

source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "fig_style.R"))
suppressPackageStartupMessages(library(ggrepel))
args <- commandArgs(trailingOnly = TRUE)
get <- function(flag, default) { i <- match(flag, args); if (is.na(i)) default else args[i + 1] }
D1   <- fread(get("--data1", "Supplementary_Data_1_category_position_robustness.csv"))
CONF <- fread(get("--conf", "age_range_comorbidities/v2_persist_vs_confounders_by_category.csv"))
WIN  <- fread(get("--windows", "sex_similarity_by_window.csv"))
X_REF <- -0.047; Y_REF <- 25.2   # reference of the pooled network (Supplementary Text S4)
# All categories of the files are used by default, as in Supplementary Table S13 and Supplementary Text S4.
# The non-stratified analysis leaves Perinatal out (8 pairs); --drop-perinatal does the same here.
# Correlations are always printed with and without Perinatal.
CONF_ALL <- copy(CONF)
if ("--drop-perinatal" %in% args) {
  D1   <- D1[`ICD-10 category` != "Perinatal"]
  CONF <- CONF[catA != "Perinatal"]
}

# a ---------------------------------------------------------------------------------------------
setnames(D1, c("Age stratum", "Median slope", "% persistent"), c("age_band", "slope", "pct"))
pos <- D1[!is.na(slope) & !is.na(pct), .(slope = median(slope), pct = median(pct), n_cat = .N), by = age_band]
pos[, age := age_factor(age_band)]; setorder(pos, age)
cat("Median position by age group (compare with Supplementary Table S13, combined population):\n")
print(pos[, .(age, slope = round(slope, 4), pct = round(pct, 2), n_cat)])
pa <- ggplot(pos, aes(slope, pct)) +
  geom_vline(xintercept = X_REF, linetype = "dashed", colour = "grey55") +
  geom_hline(yintercept = Y_REF, linetype = "dashed", colour = "grey55") +
  geom_path(colour = "grey70") +
  geom_point(aes(colour = as.integer(age)), size = 2.6) +
  geom_text_repel(aes(label = age), size = 2.8, min.segment.length = 0, segment.colour = "grey70") +
  scale_colour_gradient(low = "#9ECAE1", high = "#08306B", guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.10, 0.05))) +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.03))) +
  labs(x = "Attenuation: median slope of relative risk across windows", y = "Persistent conditional risk: % of pairs",
       title = "Median position of the categories by age group") +
  theme(plot.title = element_text(size = 9, face = "plain"))

# b ---------------------------------------------------------------------------------------------
cb <- melt(CONF, id.vars = c("catA", "pct_persist"), measure.vars = c("median_exposed_n", "median_incidence_proxy"))
cb[, measure := factor(variable, c("median_exposed_n", "median_incidence_proxy"),
                       c("Exposed cases (median per pair)", "Control events (median per pair)"))]
cb[, lx := log10(value)]
rr <- cb[, .(r = cor(lx, pct_persist)), by = measure]
cat("Correlation of persistence with log10 of each quantity:\n"); print(rr)
chk <- melt(CONF_ALL, id.vars = c("catA", "pct_persist"), measure.vars = c("median_exposed_n", "median_incidence_proxy"))
cat("Correlations with Perinatal (n =", nrow(CONF_ALL), ") and without it:\n")
print(rbind(chk[, .(set = "all categories", r = cor(log10(value), pct_persist)), by = variable],
            chk[catA != "Perinatal", .(set = "without Perinatal", r = cor(log10(value), pct_persist)), by = variable]))
rr[, lab := sprintf("r = %.2f", r)]
pb <- ggplot(cb, aes(lx, pct_persist)) +
  geom_smooth(method = "lm", se = FALSE, colour = "grey50", linewidth = 0.5) +
  geom_point(colour = POP_COL[["Combined"]], size = 1.8) +
  geom_text(data = rr, aes(label = lab), x = -Inf, y = Inf, hjust = -0.2, vjust = 1.6, size = 3, inherit.aes = FALSE) +
  facet_wrap(~measure, scales = "free_x") +
  labs(x = "log10 of the median", y = "Persistent conditional risk: % of pairs", title = "Pooled network, one point per ICD-10 category") +
  theme(plot.title = element_text(size = 9, face = "plain"))

# c ---------------------------------------------------------------------------------------------
WIN[, age := age_factor(age_band)]
WIN <- WIN[age %in% AGE_LAB[1:9]]
WIN[, window := factor(window, c("0-1 year", "0-5 years"))]
mn <- WIN[, .SD[which.min(jaccard)], by = window]
pc <- ggplot(WIN, aes(age, jaccard, colour = window, group = window)) +
  geom_line() + geom_point(size = 2) +
  geom_point(data = mn, shape = 1, size = 4.5, colour = "black") +
  scale_colour_manual(values = c("0-1 year" = "#E69F00", "0-5 years" = "#39767E"), name = "Follow-up") +
  labs(x = "Age group", y = "Jaccard index, women against men", title = "Overlap of women's and men's networks") +
  theme(plot.title = element_text(size = 9, face = "plain"), legend.position = "right")

fig <- ((pa | pb) / pc) + plot_annotation(tag_levels = "a") + plot_layout(heights = c(1, 0.75))
save_fig(fig, file.path(FIG_OUT, "Figure4_detectability.pdf"), 10, 8)
