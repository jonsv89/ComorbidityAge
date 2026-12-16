#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Supplementary Figures S7 and S8. Attenuation and detectability of comorbidity risk by age.
# Usage: Rscript 09_figures/figS7_S8_attenuation.R

source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "fig_style.R"))
D <- "age_range_comorbidities"
cat_short <- c("Blood/Immune" = "Blood/immune", "Endocrine/Metabolic" = "Endocrine/metabolic", Mental = "Mental/behavioural",
               Injury = "Injury/poisoning")
fix_cat <- function(x) ifelse(x %in% names(cat_short), cat_short[x], x)
byage <- readRDS(file.path(D, "biological_clock_by_age_v2.rds"))
byage[, `:=`(age = age_factor(age_band), population_en = factor(POP_EN[population], levels = c("Women", "Men", "Combined")),
             idx = match(age_band, AGE) - 1L, cat = fix_cat(catA))]
ref <- fread(file.path(D, "biological_clock_REFERENCE.csv"))
XR <- median(ref$med_slope); YR <- median(ref$pct_persist)
X_LAB <- "Median slope of relative risk across\ncumulative windows (attenuation)"
Y_LAB <- "Pairs with persistent\nconditional risk (%)"

reg <- fread(file.path(D, "biological_clock_reference_registry.csv"))
reg[, `:=`(population_en = factor(POP_EN[population], levels = c("Women", "Men", "Combined")), idx = match(age_band, AGE) - 1L)]
setorder(reg, population_en, idx)
pa <- ggplot(reg, aes(x_mid_local, y_mid_local, colour = population_en, group = population_en)) +
  geom_vline(xintercept = XR, linetype = "dashed", colour = "grey60") + geom_hline(yintercept = YR, linetype = "dashed", colour = "grey60") +
  geom_path(linewidth = 0.6, arrow = arrow(length = unit(0.12, "cm"), type = "closed")) +
  geom_label(aes(label = idx), size = 2.6, fontface = "bold", label.padding = unit(0.08, "lines"), show.legend = FALSE) +
  scale_colour_manual(values = POP_COL, name = NULL) +
  labs(x = X_LAB, y = Y_LAB)

focus <- c("Musculoskeletal", "Circulatory", "Endocrine/metabolic", "Symptoms")
tr <- byage[cat %in% focus & population %in% c("mujeres", "hombres")]
tr[, population_en := droplevels(population_en)]
tw <- dcast(tr, cat + idx ~ population_en, value.var = c("med_slope", "pct_persist"))
pb <- ggplot() +
  geom_vline(xintercept = XR, linetype = "dashed", colour = "grey70") + geom_hline(yintercept = YR, linetype = "dashed", colour = "grey70") +
  geom_segment(data = tw, aes(med_slope_Women, pct_persist_Women, xend = med_slope_Men, yend = pct_persist_Men),
               colour = "grey45", linewidth = 0.35, arrow = arrow(length = unit(0.1, "cm"), type = "closed")) +
  geom_label(data = tr, aes(med_slope, pct_persist, label = idx, colour = population_en), size = 2.4, fontface = "bold",
             label.padding = unit(0.06, "lines"), show.legend = FALSE) +
  facet_wrap(~ factor(cat, levels = focus), scales = "free") +
  scale_colour_manual(values = POP_COL[c("Women", "Men")]) +
  labs(x = X_LAB, y = Y_LAB)

args <- commandArgs(trailingOnly = TRUE)
CONF <- if ("--confounder" %in% args) args[which(args == "--confounder") + 1] else file.path(D, "confounder_diagnostic_sex_by_age_full.rds")
if (!file.exists(CONF)) {
  hit <- list.files(".", pattern = "^confounder_diagnostic_sex_by_age_full\\.rds$", recursive = TRUE, full.names = TRUE)
  if (length(hit)) CONF <- hit[1]
}
HAS_C <- file.exists(CONF)
if (!HAS_C) message("confounder_diagnostic_sex_by_age_full.rds not found: panel (c) left out. ",
                    "Copy it from MareNostrum or pass its path with --confounder <file>")
if (HAS_C) {
res <- readRDS(CONF)
pc_d <- rbindlist(lapply(names(res), function(ab) copy(res[[ab]]$sex_adjusted)[, age_band := ab]), fill = TRUE)
pc_d[, `:=`(age = age_factor(age_band), sex_en = factor(fifelse(sex == "mujeres", "Women", "Men"), levels = c("Women", "Men")),
            sig = factor(fifelse(p < 0.05, "Sex effect significant", "Not significant"), levels = c("Sex effect significant", "Not significant")))]
pc <- ggplot(pc_d, aes(age, residual_pct, colour = sex_en, group = sex_en)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = residual_pct - 1.96 * se_pct, ymax = residual_pct + 1.96 * se_pct, fill = sex_en), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.7) + geom_point(aes(shape = sig), size = 2.2) +
  scale_colour_manual(values = POP_COL[c("Women", "Men")], name = NULL) +
  scale_fill_manual(values = POP_COL[c("Women", "Men")], guide = "none") +
  scale_shape_manual(values = c("Sex effect significant" = 16, "Not significant" = 1), name = NULL, drop = FALSE) +
  labs(x = "Age group (years)", y = "Residual conditional persistence\n(observed minus predicted, points)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
}
fig <- if (HAS_C) (pa | pb) / pc + plot_layout(heights = c(1.3, 1)) + plot_annotation(tag_levels = "a") else
  (pa | pb) + plot_annotation(tag_levels = "a")
save_fig(fig, file.path(FIG_OUT, "SuppFigure_S7_attenuation_by_age.pdf"), 11, if (HAS_C) 9 else 5.2)

g <- byage[population == "total" & n_slope >= 10 & med_slope >= -0.22 & med_slope <= 0.02]
g[, lab := cat]
pS8 <- ggplot(g, aes(med_slope, pct_persist, label = lab)) +
  geom_vline(xintercept = XR, linetype = "dashed", colour = "grey55") + geom_hline(yintercept = YR, linetype = "dashed", colour = "grey55") +
  geom_point(aes(size = n_slope), colour = "grey35", alpha = 0.6) +
  (if (requireNamespace("ggrepel", quietly = TRUE))
     ggrepel::geom_text_repel(size = 1.8, max.overlaps = Inf, min.segment.length = 0, segment.colour = "grey70",
                              segment.size = 0.2, box.padding = 0.15, point.padding = 0.1, seed = 1)
   else geom_text(size = 1.8, vjust = -0.7, check_overlap = TRUE)) +
  facet_wrap(~ paste(age, "years"), ncol = 3) +
  coord_cartesian(xlim = c(-0.22, 0.02)) +
  scale_size_continuous(range = c(0.6, 3), guide = "none") +
  labs(x = "Median slope of relative risk across cumulative windows (attenuation)", y = "Pairs with persistent conditional risk (%)")
save_fig(pS8, file.path(FIG_OUT, "SuppFigure_S8_categories_by_age.pdf"), 10, 12)
