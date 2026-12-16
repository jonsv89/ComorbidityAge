#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Supplementary Tables S4 (bilateral null model) and S6 (chapter composition by method)
# and Supplementary Figure S4.
# Usage: Rscript 03_cooccurrence_cmh/12_supplementary_null_composition.R

suppressPackageStartupMessages({library(data.table); library(ggplot2)})
out_dir <- "./dervic_cmh_results/"
manuscript_dir <- "./age_manuscript_figures_tables/"

poblaciones <- c("mujeres", "hombres", "total")
POP_LABEL_EN <- c(mujeres = "Women", hombres = "Men", total = "Combined")
METHOD_LABEL_EN <- c(ours = "directional", dervic = "non_directional")

leer_chapters <- function(metodo, pop, subset) {
  f <- sprintf("%sonly_%s_chapters_%s_%s.csv", out_dir, metodo, pop, subset)
  if (!file.exists(f)) return(NULL)
  dt <- fread(f)
  dt[, `:=`(method = METHOD_LABEL_EN[metodo], population = POP_LABEL_EN[pop], subset = subset)]
  dt
}

s6_list <- list()
for (pop in poblaciones) {
  s6_list[[length(s6_list)+1]] <- leer_chapters("ours", pop, "allages")
  s6_list[[length(s6_list)+1]] <- leer_chapters("ours", pop, "highrecovery")
  s6_list[[length(s6_list)+1]] <- leer_chapters("ours", pop, "lowrecovery")
  s6_list[[length(s6_list)+1]] <- leer_chapters("dervic", pop, "allages")
}
s6 <- rbindlist(s6_list, fill = TRUE)
setcolorder(s6, c("method", "population", "subset", setdiff(colnames(s6), c("method","population","subset"))))
fwrite(s6, file.path(manuscript_dir, "SupplementaryTable_S6_chapter_composition_by_method.csv"))
cat(sprintf("S6: %d rows -> SupplementaryTable_S6_chapter_composition_by_method.csv\n", nrow(s6)))
if (any(sapply(s6_list, is.null))) cat("WARNING: some input files were not found.\n")

null_ours <- fread(file.path(out_dir, "degree_preserving_null_all_ages.csv"))
null_ours[, randomized_network := "directional"]
null_cmh <- fread(file.path(out_dir, "degree_preserving_null_cmh_randomized_all_ages.csv"))
null_cmh[, randomized_network := "non_directional"]

s5 <- rbindlist(list(null_ours, null_cmh), fill = TRUE)
setnames(s5,
  old = c("n_ours", "n_cmh", "overlap_observado", "overlap_nulo_medio", "p_empirico", "enriquecimiento"),
  new = c("n_directional", "n_nondirectional", "observed_overlap", "null_mean_overlap", "empirical_p", "fold_enrichment"),
  skip_absent = TRUE)
s5[, population := POP_LABEL_EN[population]]
setcolorder(s5, c("age_band", "population", "randomized_network", setdiff(colnames(s5), c("age_band","population","randomized_network"))))
fwrite(s5, file.path(manuscript_dir, "SupplementaryTable_S5_bilateral_null_all_ages.csv"))
cat(sprintf("S5: %d rows -> SupplementaryTable_S5_bilateral_null_all_ages.csv\n", nrow(s5)))

AGE_LEVELS <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")

s5[, age_band := factor(age_band, levels = AGE_LEVELS)]
s5[, population := factor(population, levels = c("Women","Men","Combined"))]
s5[, randomized_label := fifelse(randomized_network == "directional",
                                   "Randomising directional network", "Randomising non-directional network")]

p_s3 <- ggplot(s5, aes(x = age_band, y = fold_enrichment, color = randomized_label, group = randomized_label)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
  geom_line(linewidth = 0.7) + geom_point(size = 2) +
  facet_wrap(~population) +
  scale_color_manual(values = c("Randomising directional network" = "#4A75A9",
                                  "Randomising non-directional network" = "#B6453A")) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top") +
  labs(title = "Bilateral degree-preserving null enrichment, all age strata and populations",
       x = "Age band", y = "Fold-enrichment over degree-preserving null", color = NULL)
p_s3
ggsave(file.path(manuscript_dir, "Figure_S3_bilateral_null.pdf"), p_s3, width = 10, height = 5)
cat("Saved: Figure_S3_bilateral_null.pdf\n")
