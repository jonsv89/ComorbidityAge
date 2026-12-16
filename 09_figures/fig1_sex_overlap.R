#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Figure 1. Overlap between the comorbidity networks of women and men across age.
# Usage: Rscript 09_figures/fig1_sex_overlap.R

source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "fig_style.R"))
WINDOW <- "0_5"; MIN_CASES <- 10
sig <- readRDS("results_by_age_rr/significant_rr_by_age.rds")
sig <- as.data.table(sig)[window == WINDOW & cases_event >= MIN_CASES & population %in% c("mujeres", "hombres")]
sig[, pair := paste(disease_a, disease_b, sep = "->")]
icd <- fread("icd10_3char_labels.csv")

sim <- rbindlist(lapply(AGE, function(ab) {
  w <- sig[age_band == ab & population == "mujeres"]; m <- sig[age_band == ab & population == "hombres"]
  shared <- merge(w[, .(pair, RR_w = RR_shrunk)], m[, .(pair, RR_m = RR_shrunk)], by = "pair")
  n_union <- uniqueN(c(w$pair, m$pair))
  data.table(age_band = ab, n_union = n_union, jaccard = if (n_union) nrow(shared) / n_union else NA_real_,
             n_shared = nrow(shared),
             rho = if (nrow(shared) >= 5) suppressWarnings(cor(shared$RR_w, shared$RR_m, method = "spearman")) else NA_real_)
}))
sim[, age := age_factor(age_band)]
fwrite(sim, file.path(FIG_OUT, "fig1_sex_overlap_values.csv"))
FOCUS <- which(AGE_LAB %in% c("20-29", "60-69"))
pa <- ggplot(sim, aes(age, jaccard, group = 1)) +
  scale_x_discrete(drop = FALSE) +
  geom_vline(xintercept = FOCUS, linetype = "dotted", colour = "grey60") +
  geom_line(colour = POP_COL[["Combined"]], linewidth = 0.8) +
  geom_point(aes(size = n_union), colour = POP_COL[["Combined"]]) +
  scale_size_area(max_size = 4, name = "Pairs in either network", labels = scales::comma) +
  labs(x = NULL, y = "Jaccard index", title = "Overlap of significant pairs") +
  theme(axis.text.x = element_blank(), legend.position = "right")
pb <- ggplot(sim, aes(age, rho, group = 1)) +
  scale_x_discrete(drop = FALSE) +
  geom_vline(xintercept = FOCUS, linetype = "dotted", colour = "grey60") +
  geom_line(colour = "grey35", linewidth = 0.8) +
  geom_point(aes(size = n_shared), colour = "grey35") +
  scale_size_area(max_size = 4, name = "Pairs in both networks", labels = scales::comma) +
  labs(x = "Age at first recorded index diagnosis (years)", y = "Spearman correlation",
       title = "Agreement of relative risks in pairs found in both sexes") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")

excl <- c(sprintf("C5%d", 1:8), sprintf("N7%d", 0:9), sprintf("N8%d", 0:9), sprintf("N9%d", 0:8), sprintf("O%02d", 0:99),
          sprintf("C6%d", 0:3), sprintf("N4%d", 0:9), sprintf("N5%d", 0:3))
s2 <- sig[!(disease_a %in% excl) & !(disease_b %in% excl)]
comp <- rbindlist(lapply(c("20-30", "60-70"), function(ab) {
  w <- unique(s2[age_band == ab & population == "mujeres", pair]); m <- unique(s2[age_band == ab & population == "hombres", pair])
  rbindlist(lapply(list(Women = setdiff(w, m), Men = setdiff(m, w)), function(pp) {
    if (!length(pp)) return(NULL)
    codes <- unlist(tstrsplit(pp, "->", fixed = TRUE))
    ch <- chapter_name(icd$chapter_short[match(codes, icd$code)])
    data.table(chapter = ch)[, .N, by = chapter][, pct := 100 * N / length(pp)]
  }), idcol = "sex")[, age := age_lab(ab)]
}))
top <- comp[, .(m = mean(pct)), by = chapter][order(-m)][1:8, chapter]
comp <- comp[chapter %in% top]
comp[, chapter := factor(chapter, levels = top)]
comp[, sex := factor(sex, levels = c("Women", "Men"))]
fwrite(comp, file.path(FIG_OUT, "fig1_chapter_composition_values.csv"))
pcomp <- function(a) ggplot(comp[age == a], aes(chapter, pct, fill = sex)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  scale_fill_manual(values = POP_COL[c("Women", "Men")], name = NULL, drop = FALSE) +
  scale_x_discrete(drop = FALSE) +
  labs(x = NULL, y = "Pairs significant in\nonly one sex (%)", title = paste0(a, " years")) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1))
pc <- pcomp("20-29") + theme(axis.text.x = element_blank())
pd <- pcomp("60-69")

fig <- ((pa / pb) | (pc / pd + plot_layout(guides = "collect"))) + plot_layout(widths = c(1.25, 1)) +
  plot_annotation(tag_levels = "a")
save_fig(fig, file.path(FIG_OUT, "Figure1_sex_overlap.pdf"), 10, 6.2)
