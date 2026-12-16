#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Supplementary Figure S5. ICD-10 chapter enrichment among validated reversals.
# Usage: Rscript 09_figures/figS5_chapter_enrichment.R

source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "fig_style.R"))
D <- "age_manuscript_figures_tables"; O <- file.path(D, "final_figures"); dir.create(O, showWarnings = FALSE, recursive = TRUE)
a <- commandArgs(trailingOnly = TRUE)
IN <- if (length(a) >= 1) a[1] else file.path(D, "SupplementaryTable_S9_chapter_enrichment_validated.csv")
x <- fread(IN)
x[, panel := paste0(">= ", sub("\\)", "", sub(" \\(n=", " exposed cases, n = ", sub("cases_event>=", "", threshold))))]
x[, panel := factor(panel, levels = unique(panel))]
x[, chapter := chapter_name(chapter_short)]
ord <- x[, .(m = mean(enrichment)), by = chapter][order(-m), chapter]
x[, chapter := factor(chapter, levels = rev(ord))]
x[, lab := fifelse(fdr < 0.05, "*", "")]
p <- ggplot(x, aes(enrichment, chapter)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey40") +
  geom_col(fill = "grey60", width = 0.7) + geom_text(aes(label = lab), hjust = -0.3, size = 3) +
  facet_wrap(~ panel) + scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Enrichment among diagnoses in validated pairs (fold over baseline)", y = NULL) +
  theme_minimal(base_size = 8) + theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())
ggsave(file.path(O, "supp_fig_S5_chapter_enrichment.pdf"), p, width = 7.2, height = 3.8, device = "pdf")
ggsave(file.path(O, "supp_fig_S5_chapter_enrichment.png"), p, width = 7.2, height = 3.8, dpi = 300, bg = "white")
cat(sprintf("Min FDR: %s\n", paste(x[, .(f = round(min(fdr), 3)), by = panel][, paste(panel, f)], collapse = " | ")))
