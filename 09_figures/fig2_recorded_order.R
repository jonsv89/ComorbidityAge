#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Figure 2. Age-dependent reversal of the recorded order of disease pairs.
# Usage: Rscript 09_figures/fig2_recorded_order.R

source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "fig_style.R"))
D <- "age_manuscript_figures_tables/"

STAGES <- c("Significant in opposite orders\nat different ages",
            "Within 30-79 years",
            "Same pattern up to one year\nand up to five years",
            "One order at younger ages,\nthe other at older ages",
            "Validated against the precision\nof the estimates")
funnel <- data.table(stage = rep(STAGES, each = 3), population = rep(c("Women", "Men", "Combined"), 5),
                     n = c(21270, 16352, 26291, 12065, 9607, 14716, 651, 490, 797, 562, 424, 671, 34, 15, 35))
funnel[, stage := factor(stage, levels = rev(STAGES))]
funnel[, population := factor(population, levels = c("Combined", "Men", "Women"))]
pa <- ggplot(funnel, aes(n, stage, fill = population)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_text(aes(label = scales::comma(n)), position = position_dodge(0.8), hjust = -0.15, size = 2.3) +
  scale_x_log10(labels = scales::comma, expand = expansion(mult = c(0, 0.15))) +
  scale_fill_manual(values = POP_COL, breaks = c("Women", "Men", "Combined"), name = NULL) +
  labs(x = "Pairs (log scale)", y = NULL)

s7 <- fread(file.path(D, "SupplementaryTable_S7_threshold_sensitivity.csv"))
s7[, population := factor(POP_EN[as.character(population)], levels = c("Women", "Men", "Combined"))]
s7[, min_cases := factor(min_cases, levels = c(1, 10, 20))]
pb1 <- ggplot(s7, aes(min_cases, n_monotonic, colour = population, group = population)) +
  geom_line(linewidth = 0.7) + geom_point(size = 2) + scale_y_log10(labels = scales::comma) +
  scale_colour_manual(values = POP_COL, guide = "none") +
  labs(x = "Minimum exposed cases", y = "Candidate pairs (log scale)")
pb2 <- ggplot(s7, aes(min_cases, n_validated, colour = population, group = population)) +
  geom_line(linewidth = 0.7) + geom_point(size = 2) + coord_cartesian(ylim = c(0, NA)) +
  scale_colour_manual(values = POP_COL, guide = "none") +
  labs(x = "Minimum exposed cases", y = "Validated pairs")

cand <- fread(file.path(D, "reversal_reconstructed_mincases10.csv"))
bands <- function(x) trimws(strsplit(gsub("\\|", ",", as.character(x)), ",")[[1]])
EX <- data.table(pkey = c("M81_N95", "H54_S63", "E61_H40", "E03_R55"),
                 a = c("Osteoporosis (M81)", "Visual impairment (H54)", "Nutrient deficiency (E61)", "Hypothyroidism (E03)"),
                 b = c("Menopausal disorders (N95)", "Wrist/hand sprain (S63)", "Glaucoma (H40)", "Syncope/collapse (R55)"),
                 who = c("women", "men", "women", "men"))
ex <- rbindlist(lapply(seq_len(nrow(EX)), function(i) {
  r <- cand[pair_key == EX$pkey[i]][1]
  rbind(data.table(order = sprintf("%s before %s", EX$a[i], EX$b[i]), age_band = bands(r$fwd_bands)),
        data.table(order = sprintf("%s before %s", EX$b[i], EX$a[i]), age_band = bands(r$bwd_bands)))[
    , `:=`(pair = sprintf("%s and %s (%s)", sub(" \\(.*", "", EX$a[i]), tolower(sub(" \\(.*", "", EX$b[i])), EX$who[i]))]
}))
ex[, age := age_factor(age_band)]
ex[, order := factor(order, levels = rev(unique(order)))]
ex[, pair := factor(pair, levels = unique(pair))]
pc <- ggplot(ex, aes(age, order, colour = pair)) +
  geom_point(size = 3) +
  scale_x_discrete(drop = FALSE) +
  scale_colour_manual(values = c("#B6453A", "#4A75A9", "#D98B3F", "#6B4C9A"), guide = "none") +
  labs(x = "Age group in which this order is significant (years)", y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.text.y = element_text(size = 7))

fig <- (pa | (pb1 / pb2)) / pc +
  plot_layout(heights = c(1.15, 1)) + plot_annotation(tag_levels = list(c("a", "b", "", "c")))
save_fig(fig, file.path(FIG_OUT, "Figure2_recorded_order.pdf"), 10, 9)
