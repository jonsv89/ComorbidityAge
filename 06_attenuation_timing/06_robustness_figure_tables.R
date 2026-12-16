#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Supplementary Figure S9 and Tables S14-S15 from the outputs of 05_robustness.R.
# Usage: Rscript 06_attenuation_timing/06_robustness_figure_tables.R

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(ggrepel)
})

IN_DIR  <- "age_manuscript_figures_tables/clock_robustness_by_age"
OUT_DIR <- "age_manuscript_figures_tables"
X_REF <- -0.047; Y_REF <- 25.2; MIN_PAIRS <- 10; RET_MIN <- 90
AGE <- c("0-10","10-20","20-30","30-40","40-50","50-60","60-70","70-80","80-90","90+")

clk <- fread(file.path(IN_DIR, "clock_2d_by_age.csv"))
bt  <- fread(file.path(IN_DIR, "bootstrap_quadrant_retention_by_age.csv"))
loo <- fread(file.path(IN_DIR, "loo_quadrant_retention_by_age.csv"))

m <- merge(clk,
           bt[, .(catA, age_band, slope_lo, slope_hi, persist_lo, persist_hi,
                  bootstrap_retention = quadrant_retention)],
           by = c("catA","age_band"), all.x = TRUE)
m <- merge(m,
           loo[, .(catA, age_band, n_diseases, loo_retention = quadrant_retention, most_influential)],
           by = c("catA","age_band"), all.x = TRUE)
m[, min_retention := pmin(bootstrap_retention, loo_retention, na.rm = TRUE)]
m[, reported   := n_total_slope >= MIN_PAIRS & n_total_pat >= MIN_PAIRS]
m[, borderline := reported & min_retention < RET_MIN]
m[, age_band := factor(age_band, levels = AGE)]
setorder(m, age_band, catA)

rep <- m[reported == TRUE]
cat(sprintf("cells %d | reported %d | excluded (<%d pairs) %d | stable %d (%.0f%%) | borderline %d\n",
            nrow(m), nrow(rep), MIN_PAIRS, sum(!m$reported),
            sum(!rep$borderline), 100*mean(!rep$borderline), sum(rep$borderline)))
print(rep[, .(borderline = sum(borderline)), by = age_band])

tab <- m[, .(`Age band` = age_band, `ICD-10 category` = catA,
             `Pairs (slope axis)` = n_total_slope, `Pairs (persistence axis)` = n_total_pat,
             `Median slope` = signif(med_slope, 4),
             `Slope 95% bootstrap low` = signif(slope_lo, 4), `Slope 95% bootstrap high` = signif(slope_hi, 4),
             `% persistent` = round(pct_persist, 1),
             `Persist. 95% bootstrap low` = round(persist_lo, 1), `Persist. 95% bootstrap high` = round(persist_hi, 1),
             Region = quadrant,
             `Bootstrap retention (%)` = round(bootstrap_retention, 1),
             `Leave-one-out retention (%)` = round(loo_retention, 1),
             `Minimum retention (%)` = round(min_retention, 1),
             `Most influential index disease (LOO)` = most_influential,
             `Reported (>=10 pairs both axes)` = reported,
             `Borderline (<90% retention)` = borderline)]
fwrite(tab, file.path(OUT_DIR, "Table_S_clock_by_age_robustness.csv"))
if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(tab, file.path(OUT_DIR, "Table_S_clock_by_age_robustness.xlsx"))
} else if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(tab, file.path(OUT_DIR, "Table_S_clock_by_age_robustness.xlsx"))
} else message("writexl/openxlsx not installed: only the csv was written.")

need <- c("gap_statistic_by_age.csv", "silhouette_by_k_by_age.csv",
          "logrr_slope_comparison_by_age.csv", "logrr_quadrant_comparison_by_age.csv")
if (all(file.exists(file.path(IN_DIR, need)))) {
  gap <- fread(file.path(IN_DIR, need[1])); sil <- fread(file.path(IN_DIR, need[2]))
  sc  <- fread(file.path(IN_DIR, need[3])); qc  <- fread(file.path(IN_DIR, need[4]))
  sp  <- function(a, b) suppressWarnings(cor(a, b, method = "spearman"))
  band <- m[, .(`Pairs with slope (sum over categories)` = sum(n_total_slope),
                `Categories reported` = sum(reported), `Borderline cells` = sum(borderline)), by = age_band]
  band <- merge(band, unique(gap[, .(age_band = factor(age_band, AGE), `Optimal k (gap statistic)` = best_k)]), by = "age_band", all.x = TRUE)
  band <- merge(band, sil[, .SD[which.max(mean_silhouette_width)], by = age_band][, .(age_band = factor(age_band, AGE), `Best k (silhouette)` = k)], by = "age_band", all.x = TRUE)
  band <- merge(band, sc[, .(`Spearman raw vs log(RR)` = round(sp(med_slope_raw, med_slope_log), 2),
                             `Spearman log(RR) vs 2-point` = round(sp(med_slope_log, med_2pt), 2),
                             `Spearman raw vs 2-point` = round(sp(med_slope_raw, med_2pt), 2)),
                         by = .(age_band = factor(age_band, AGE))], by = "age_band", all.x = TRUE)
  band <- merge(band, qc[, .(`Region unchanged, 5-point vs 2-point (%)` = round(100 * mean(same), 1)),
                         by = .(age_band = factor(age_band, AGE))], by = "age_band", all.x = TRUE)
  setorder(band, age_band); setnames(band, "age_band", "Age band")
  fwrite(band, file.path(OUT_DIR, "Table_S_clock_by_age_band_summary.csv"))
  print(band)
} else message("Per-band summary skipped: cluster/scale CSVs not found in ", IN_DIR)

short <- c("Musculoskeletal" = "Musculoskel.", "Endocrine/Metabolic" = "Endocrine",
           "Genitourinary" = "Genitourin.", "Blood/Immune" = "Blood/Imm.")
rep[, lab := ifelse(catA %in% names(short), short[catA], catA)]
rep[, state := factor(ifelse(borderline, "Borderline (<90%)", "Stable (>=90%)"),
                      levels = c("Stable (>=90%)", "Borderline (<90%)"))]
ann <- data.table(age_band = factor(AGE[1], levels = AGE),
                  x = c(-0.205, 0.005, -0.205, 0.005), y = c(35.5, 35.5, -0.5, -0.5),
                  hj = c(0, 1, 0, 1),
                  lab = c("Late-emerging", "Chronic progressive", "Episodic", "Chronic stable"))
BLUE <- "#2a78d6"; MUTED <- "#52514e"

p <- ggplot(rep, aes(med_slope, pct_persist)) +
  geom_vline(xintercept = X_REF, linetype = "dashed", colour = MUTED, linewidth = 0.3) +
  geom_hline(yintercept = Y_REF, linetype = "dashed", colour = MUTED, linewidth = 0.3) +
  geom_point(aes(shape = state, fill = state), colour = BLUE, size = 2.1, stroke = 0.7) +
  scale_shape_manual(values = c(21, 21), name = NULL) +
  scale_fill_manual(values = c("Stable (>=90%)" = BLUE, "Borderline (<90%)" = "white"), name = NULL) +
  geom_text_repel(data = rep[borderline == TRUE], aes(label = lab), size = 2.1, colour = "black",
                  min.segment.length = 0, segment.size = 0.2, segment.colour = MUTED,
                  box.padding = 0.35, point.padding = 0.25, max.overlaps = Inf, seed = 1) +
  geom_text(data = ann, aes(x, y, label = lab, hjust = hj), inherit.aes = FALSE,
            size = 2, colour = MUTED, vjust = c(1, 1, 0, 0)) +
  facet_wrap(~ age_band, nrow = 2, labeller = labeller(age_band = function(x) paste0(x, " y"))) +
  coord_cartesian(xlim = c(-0.21, 0.01), ylim = c(-1, 36)) +
  labs(x = "Median weighted slope of RR",
       y = "% pairs with persistent conditional risk",
       title = "Category-level clock position by age stratum (combined population)",
       caption = paste0("Dashed lines: fixed reference (slope = -0.047; persistence = 25.2%). Open points: region retained in <90% of bootstrap or\n",
                        "leave-one-index-disease-out replicates (borderline). Categories with <10 pairs on either axis omitted ",
                        "(Perinatal 0-10, 20-30, 30-40; Neoplasms 90+).")) +
  theme_minimal(base_size = 8) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e6e5e1", linewidth = 0.3),
        strip.text = element_text(hjust = 0, face = "plain", size = 8.5),
        plot.title = element_text(face = "bold", size = 11), plot.caption = element_text(hjust = 0, colour = MUTED, size = 6.5),
        legend.position = "bottom", axis.line = element_line(colour = MUTED, linewidth = 0.3))

ggsave(file.path(OUT_DIR, "Figure_clock_by_age_robustness.pdf"), p, width = 13, height = 6.4, units = "in")
ggsave(file.path(OUT_DIR, "Figure_clock_by_age_robustness.png"), p, width = 13, height = 6.4, units = "in", dpi = 300)
cat("Saved figure and table in", OUT_DIR, "\n")
