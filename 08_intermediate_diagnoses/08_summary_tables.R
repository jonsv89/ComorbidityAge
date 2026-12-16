#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Summary tables of the comparison between age-specific and pooled intermediate diagnoses.
# Usage: Rscript 08_intermediate_diagnoses/08_summary_tables.R

library(data.table)
library(ggplot2)
library(scales)

OUT_DIR <- "age_manuscript_figures_tables/mediation_full_byage"
FIG_DIR <- file.path(OUT_DIR, "figures")
TAB_DIR <- file.path(OUT_DIR, "tables")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(TAB_DIR, showWarnings = FALSE, recursive = TRUE)

AGE_LEVELS <- c("30-40", "40-50", "50-60", "60-70", "70-80")
EXTREME_BANDS <- c("30-40", "70-80")

PAL <- c(
  blue    = "#2a78d6",
  orange  = "#eb6834",
  aqua    = "#1baf7a",
  yellow  = "#eda100",
  magenta = "#e87ba4",
  green   = "#008300",
  violet  = "#4a3aa7",
  red     = "#e34948"
)
SURFACE_LIGHT <- "#fcfcfb"
INK_PRIMARY   <- "#0b0b0b"
INK_SECONDARY <- "#52514e"
INK_MUTED     <- "#898781"
GRID_HAIRLINE <- "#e1e0d9"

theme_manuscript <- function() {
  theme_minimal(base_size = 11) +
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(color = GRID_HAIRLINE, linewidth = 0.3),
      axis.line   = element_line(color = INK_MUTED, linewidth = 0.3),
      axis.text   = element_text(color = INK_SECONDARY),
      axis.title  = element_text(color = INK_PRIMARY),
      plot.title    = element_text(color = INK_PRIMARY, face = "bold"),
      plot.subtitle = element_text(color = INK_SECONDARY),
      legend.position = "top",
      legend.title    = element_blank(),
      text = element_text(color = INK_PRIMARY)
    )
}

cat("\n========== FIGURE/TABLE B ==========\n")
tabB <- fread(file.path(OUT_DIR, "pooled_vs_age_specific_summary.csv"))
tabB[, age_band := factor(age_band, levels = AGE_LEVELS)]
tabB[, pct_replicates := 100 * n_replicates_pooled / n_significant]
tabB[, pct_new        := 100 * n_new_age_specific  / n_significant]
setorder(tabB, age_band)

fwrite(tabB, file.path(TAB_DIR, "table_B_pooled_vs_new_by_ageband.csv"))
cat("Saved: table_B_pooled_vs_new_by_ageband.csv\n")

plotB_long <- melt(tabB, id.vars = "age_band",
                    measure.vars = c("pct_replicates", "pct_new"),
                    variable.name = "tipo", value.name = "pct")
plotB_long[, tipo := factor(tipo,
  levels = c("pct_replicates", "pct_new"),
  labels = c("Already known (pooled)", "New (age-specific)"))]

plotB_long[, tipo_ord := as.integer(tipo)]
setorder(plotB_long, age_band, -tipo_ord)
plotB_long[, ymax := cumsum(pct), by = age_band]
plotB_long[, ymin := ymax - pct]
plotB_long[, ymid := (ymin + ymax) / 2]
plotB_long[, tipo_ord := NULL]

figB <- ggplot(plotB_long, aes(x = age_band, y = pct, fill = tipo)) +
  geom_col(width = 0.65, color = SURFACE_LIGHT, linewidth = 0.8,
           position = position_stack(reverse = FALSE)) +
  geom_text(data = plotB_long[tipo == "New (age-specific)"],
            aes(y = ymid, label = sprintf("%.1f%%", pct)),
            color = "white", size = 3.2, fontface = "bold") +
  geom_text(data = plotB_long[tipo == "Already known (pooled)"],
            aes(y = ymax, label = sprintf("%.1f%%", pct)),
            vjust = -0.6, color = INK_PRIMARY, size = 3.2, fontface = "bold") +
  scale_fill_manual(values = c("Already known (pooled)" = unname(PAL["blue"]),
                                "New (age-specific)"     = unname(PAL["orange"]))) +
  scale_y_continuous(labels = function(x) paste0(x, "%"),
                      expand = expansion(mult = c(0, 0.12))) +
  labs(title = "Most age-specific mediators are newly discovered",
       subtitle = "% of significant triads already known in the pooled analysis vs. new",
       x = "Age band", y = NULL) +
  theme_manuscript()

ggsave(file.path(FIG_DIR, "fig_B_pooled_vs_new.pdf"), figB, width = 7, height = 5)
cat("Saved: fig_B_pooled_vs_new.pdf\n")

cat("\n========== FIGURE/TABLE C ==========\n")
cmp <- fread(file.path(OUT_DIR, "mediator_change_extremes_30-40_vs_70-80.csv"))
tabC <- cmp[, .N, by = change_type][order(-N)]
tabC[, pct := 100 * N / sum(N)]
fwrite(tabC, file.path(TAB_DIR, "table_C_change_type_distribution.csv"))
cat("Saved: table_C_change_type_distribution.csv\n")

tabC_plot <- copy(tabC[change_type != "neither_significant"])
tabC_plot[, change_type := factor(change_type,
  levels = c("both_significant", "lost_significance_in_old", "gained_significance_in_old"),
  labels = c("Stable across both ages", "Lost with age", "Gained with age"))]

figC <- ggplot(tabC_plot, aes(x = change_type, y = N, fill = change_type)) +
  geom_col(width = 0.6, color = SURFACE_LIGHT, linewidth = 0.8) +
  geom_text(aes(label = comma(N)), vjust = -0.5, color = INK_PRIMARY, size = 3.5) +
  scale_fill_manual(values = c(
    "Stable across both ages" = unname(PAL["aqua"]),
    "Lost with age"           = unname(PAL["blue"]),
    "Gained with age"         = unname(PAL["orange"]))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(title = "Most mediators are specific to one age extreme",
       subtitle = paste0("30-40 vs 70-80 (excludes ",
                          comma(tabC[change_type == "neither_significant", N]),
                          " triads with no significance in either band)"),
       x = NULL, y = "Number of (A,D,B) triads") +
  theme_manuscript() +
  theme(legend.position = "none")

ggsave(file.path(FIG_DIR, "fig_C_change_type.pdf"), figC, width = 7, height = 5)
cat("Saved: fig_C_change_type.pdf\n")

cat("\n========== FIGURE/TABLE D ==========\n")
dom_wide        <- fread(file.path(OUT_DIR, "dominant_category_shift_extremes.csv"))
dom_wide_effect <- fread(file.path(OUT_DIR, "dominant_category_shift_extremes_by_effect.csv"))

distV <- dom_wide[, .N, by = dominant_cat_old][order(-N)]
setnames(distV, "dominant_cat_old", "category")
distV[, method := "Volume"]

distE <- dom_wide_effect[, .N, by = dominant_cat_by_effect_old][order(-N)]
setnames(distE, "dominant_cat_by_effect_old", "category")
distE[, method := "Effect"]

tabD <- rbindlist(list(distV, distE), use.names = TRUE)
fwrite(tabD, file.path(TAB_DIR, "table_D_volume_vs_effect_distribution_70-80.csv"))
cat("Saved: table_D_volume_vs_effect_distribution_70-80.csv\n")

top_cats <- distE[order(-N)][seq_len(min(8, .N)), category]
tabD_plot <- merge(
  CJ(category = top_cats, method = c("Volume", "Effect")),
  tabD, by = c("category", "method"), all.x = TRUE
)
tabD_plot[is.na(N), N := 0]
tabD_plot[, category := factor(category, levels = rev(top_cats))]
tabD_plot[, method := factor(method, levels = c("Volume", "Effect"))]

figD <- ggplot(tabD_plot, aes(x = category, y = N, fill = method)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6,
           color = SURFACE_LIGHT, linewidth = 0.8) +
  coord_flip() +
  scale_fill_manual(values = c("Volume" = unname(PAL["blue"]),
                                "Effect" = unname(PAL["orange"]))) +
  labs(title = "The dominant category depends on how it is measured",
       subtitle = "Number of (category A -> category B) pairs dominated by each category at 70-80",
       x = NULL, y = "Number of (category A -> category B) pairs") +
  theme_manuscript()

ggsave(file.path(FIG_DIR, "fig_D_volume_vs_effect.pdf"), figD, width = 7, height = 5)
cat("Saved: fig_D_volume_vs_effect.pdf\n")

cat("\n========== CURATED EXAMPLES ==========\n")

new_med <- fread(file.path(OUT_DIR, "new_age_specific_mediators.csv"))
new_med[, age_band := factor(age_band, levels = AGE_LEVELS)]
setorder(new_med, age_band, -specific_enrichment)
top_new <- new_med[, .SD[seq_len(min(10, .N))], by = age_band]
fwrite(top_new, file.path(TAB_DIR, "curated_top_new_mediators.csv"))
cat("Saved: curated_top_new_mediators.csv (top 10 per band, by specific_enrichment)\n")

gained <- fread(file.path(OUT_DIR, "mediators_gained_by_old_age.csv"))
fwrite(head(gained, 20), file.path(TAB_DIR, "curated_top_gained_old_age.csv"))

lost <- fread(file.path(OUT_DIR, "mediators_lost_by_old_age.csv"))
fwrite(head(lost, 20), file.path(TAB_DIR, "curated_top_lost_old_age.csv"))
cat("Saved: curated_top_gained_old_age.csv / curated_top_lost_old_age.csv (top 20 each)\n")

best_eff <- fread(file.path(OUT_DIR, "best_example_per_dominant_category_by_effect.csv"))
best_eff_extremes <- best_eff[age_band %in% EXTREME_BANDS]

young_ex <- best_eff_extremes[age_band == EXTREME_BANDS[1],
  .(catA, catB, dominant_cat_young = catD, A_young = A, D_young = D, B_young = B,
    enrich_young = specific_enrichment, pct_young = pct_g1)]
old_ex <- best_eff_extremes[age_band == EXTREME_BANDS[2],
  .(catA, catB, dominant_cat_old = catD, A_old = A, D_old = D, B_old = B,
    enrich_old = specific_enrichment, pct_old = pct_g1)]

curated_shift <- merge(young_ex, old_ex, by = c("catA", "catB"))
curated_shift[, category_shifted := dominant_cat_young != dominant_cat_old]
setorder(curated_shift, -category_shifted, catA, catB)

fwrite(curated_shift, file.path(TAB_DIR, "curated_category_shift_examples.csv"))
cat("Saved: curated_category_shift_examples.csv",
    "(concrete dominant disease per category, 30-40 vs 70-80)\n")

cat("\n========== DONE ==========\n")
cat("Tables in:", TAB_DIR, "\n")
cat("Figures in:", FIG_DIR, "\n")
