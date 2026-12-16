#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Network density by age stratum and population (Supplementary Figure S1).
# Usage: Rscript 02_sex_comparison/02_network_density.R

suppressPackageStartupMessages({library(data.table); library(ggplot2)})

SIG_FILTER <- quote(lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10)
AGE_LEVELS <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")
POP_LABEL_EN <- c(mujeres = "Women", hombres = "Men", total = "Combined")
manuscript_dir <- "./age_manuscript_figures_tables/"
dir.create(manuscript_dir, recursive = TRUE, showWarnings = FALSE)

sig <- readRDS("results_by_age_rr/significant_rr_by_age.rds")
icd_labels <- fread("icd10_3char_labels.csv")

sig_05 <- sig[window == "0_5" & eval(SIG_FILTER)]
sig_05 <- merge(sig_05, icd_labels[, .(code, chapter_short)], by.x = "disease_a", by.y = "code", all.x = TRUE)
setnames(sig_05, "chapter_short", "chapter_a")
sig_05 <- merge(sig_05, icd_labels[, .(code, chapter_short)], by.x = "disease_b", by.y = "code", all.x = TRUE)
setnames(sig_05, "chapter_short", "chapter_b")

cat("=== (1) Network density ===\n")
dens_global <- sig_05[, {
  n_nodes <- uniqueN(c(disease_a, disease_b))
  n_edges <- .N
  max_edges <- n_nodes * (n_nodes - 1)
  .(n_nodes = n_nodes, n_edges = n_edges, density = n_edges / max_edges)
}, by = .(age_band, population)]
dens_global[, age_band := factor(age_band, levels = AGE_LEVELS)]
dens_global[, population_en := factor(POP_LABEL_EN[population], levels = c("Women", "Men", "Combined"))]
print(dens_global[order(population, age_band)])
fwrite(dens_global, file.path(manuscript_dir, "network_density_global.csv"))

p1 <- ggplot(dens_global, aes(x = age_band, y = density, color = population_en, group = population_en)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2) +
  scale_color_manual(values = c(Women = "#B6453A", Men = "#4A75A9", Combined = "#39767E")) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Overall network density by age and sex",
       subtitle = "Density = significant directed pairs / maximum possible directed pairs (n\u00d7(n-1))",
       x = "Age band", y = "Network density", color = NULL)
p1
ggsave(file.path(manuscript_dir, "Figure_density_global.pdf"), p1, width = 8, height = 5.5)

cat("\n=== (2) Within-category density ===\n")

nodes_by_cat <- rbindlist(lapply(unique(sig_05$age_band), function(ab) {
  rbindlist(lapply(unique(sig_05$population), function(pop) {
    sub <- sig_05[age_band == ab & population == pop]
    all_nodes <- unique(c(sub$disease_a, sub$disease_b))
    node_cat <- icd_labels[code %in% all_nodes, .(code, chapter_short)]
    node_cat[, .(n_nodes = .N), by = chapter_short][, `:=`(age_band = ab, population = pop)]
  }))
}))

intra_edges <- sig_05[chapter_a == chapter_b, .N, by = .(age_band, population, chapter_a)]
setnames(intra_edges, c("chapter_a", "N"), c("chapter_short", "n_edges_intra"))

dens_intra <- merge(nodes_by_cat, intra_edges, by = c("age_band", "population", "chapter_short"), all.x = TRUE)
dens_intra[is.na(n_edges_intra), n_edges_intra := 0]
dens_intra[, max_edges_intra := n_nodes * (n_nodes - 1)]
dens_intra[, density_intra := fifelse(max_edges_intra > 0, n_edges_intra / max_edges_intra, NA_real_)]
dens_intra[, age_band := factor(age_band, levels = AGE_LEVELS)]
dens_intra[, population_en := factor(POP_LABEL_EN[population], levels = c("Women", "Men", "Combined"))]

fwrite(dens_intra, file.path(manuscript_dir, "network_density_intra_category.csv"))

p2 <- ggplot(dens_intra, aes(x = age_band, y = chapter_short, fill = density_intra)) +
  geom_tile() +
  facet_wrap(~population_en) +
  scale_fill_viridis_c(option = "magma", na.value = "grey90") +
  theme_minimal(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Intra-category network density, by age and sex",
       x = "Age band", y = "ICD-10 category", fill = "Density")
p2
ggsave(file.path(manuscript_dir, "Figure_density_intra_category.pdf"), p2, width = 12, height = 6)

cat("\n=== (3) Within vs between categories (combined population) ===\n")

sig_total <- sig_05[population == "total"]
all_cats <- unique(icd_labels$chapter_short)

inter_intra <- rbindlist(lapply(AGE_LEVELS, function(ab) {
  sub <- sig_total[age_band == ab]
  if (nrow(sub) == 0) return(NULL)
  all_nodes <- unique(c(sub$disease_a, sub$disease_b))
  node_cat <- icd_labels[code %in% all_nodes, .(code, chapter_short)]
  n_total_nodes <- length(all_nodes)

  rbindlist(lapply(all_cats, function(cat_c) {
    n_c <- node_cat[chapter_short == cat_c, .N]
    if (n_c == 0) return(NULL)
    n_rest <- n_total_nodes - n_c

    n_intra <- sub[chapter_a == cat_c & chapter_b == cat_c, .N]
    n_inter <- sub[(chapter_a == cat_c & chapter_b != cat_c) | (chapter_a != cat_c & chapter_b == cat_c), .N]

    max_intra <- n_c * (n_c - 1)
    max_inter <- 2 * n_c * n_rest

    data.table(age_band = ab, chapter_short = cat_c, n_c = n_c,
               density_intra = if (max_intra > 0) n_intra / max_intra else NA_real_,
               density_inter = if (max_inter > 0) n_inter / max_inter else NA_real_)
  }))
}))
inter_intra[, age_band := factor(age_band, levels = AGE_LEVELS)]
fwrite(inter_intra, file.path(manuscript_dir, "network_density_intra_vs_inter.csv"))

plot_data3 <- melt(inter_intra, id.vars = c("age_band", "chapter_short", "n_c"),
                    measure.vars = c("density_intra", "density_inter"),
                    variable.name = "tipo", value.name = "density")
plot_data3[, tipo := fifelse(tipo == "density_intra", "Intra-category", "Inter-category")]

p3 <- ggplot(plot_data3, aes(x = age_band, y = density, color = tipo, group = tipo)) +
  geom_line(linewidth = 0.6) +
  facet_wrap(~chapter_short, scales = "free_y", ncol = 4) +
  scale_color_manual(values = c("Intra-category" = "#B6453A", "Inter-category" = "#4A75A9")) +
  theme_minimal(base_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6), legend.position = "top") +
  labs(title = "Intra- vs. inter-category density by age (combined population)",
       x = "Age band", y = "Density", color = NULL)
p3
ggsave(file.path(manuscript_dir, "Figure_density_intra_vs_inter.pdf"), p3, width = 13, height = 14)

cat("\nSaved in", manuscript_dir, ":\n")
cat("  Figure_density_global.pdf\n")
cat("  Figure_density_intra_category.pdf\n")
cat("  Figure_density_intra_vs_inter.pdf\n")
