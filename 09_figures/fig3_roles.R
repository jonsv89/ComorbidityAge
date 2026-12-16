#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Figure 3. Initiators and sinks of multimorbidity across age.
# Usage: Rscript 09_figures/fig3_roles.R

source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "fig_style.R"))
D <- "age_manuscript_figures_tables/"
res <- fread(file.path(D, "initiator_sink_by_age_sex.csv"))
res[, population := POP_EN[as.character(population)]]
COH <- file.path(D, "cohort_size_by_age.csv")
coh <- if (file.exists(COH)) fread(COH)[, population := POP_EN[as.character(population)]] else NULL

tov <- rbindlist(lapply(c("Women", "Men", "Combined"), function(pop) rbindlist(lapply(seq_len(length(AGE) - 1), function(i) {
  i1 <- res[population == pop & age_band == AGE[i] & role == "Initiator", disease]
  i2 <- res[population == pop & age_band == AGE[i + 1] & role == "Initiator", disease]
  if (!length(i1) || !length(i2)) return(NULL)
  u <- length(union(i1, i2))
  data.table(population = pop, i = i, transition = transition_lab(AGE[i], AGE[i + 1]),
             jaccard = length(intersect(i1, i2)) / u,
             size = if (is.null(coh)) u else coh[population == pop & age_band == AGE[i + 1], n_individuals][1])
}))))
tov[, transition := factor(transition, levels = transition_lab(AGE[-length(AGE)], AGE[-1]))]
tov[, population := factor(population, levels = c("Women", "Men", "Combined"))]
fwrite(tov, file.path(FIG_OUT, "fig3_initiator_turnover_values.csv"))
pa <- ggplot(tov, aes(transition, jaccard, colour = population, group = population)) +
  geom_line(linewidth = 0.7) + geom_point(aes(size = size), alpha = 0.85) +
  scale_colour_manual(values = POP_COL, name = NULL) +
  scale_size_area(max_size = 4.5, labels = scales::comma,
                  name = if (is.null(coh)) "Initiators in\neither age group" else "Individuals in the\nolder age group") +
  scale_x_discrete(drop = FALSE) +
  labs(x = NULL, y = "Overlap of initiators between\nconsecutive age groups (Jaccard)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")

m81 <- res[disease == "M81"][, age := age_factor(age_band)][, population := factor(population, levels = c("Women", "Men", "Combined"))]
pb <- ggplot(m81, aes(age, z_mean, colour = population, group = population)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -2, ymax = 2, fill = "grey93") +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_line(linewidth = 0.7) + geom_point(size = 2.2) +
  annotate("text", x = 0.6, y = c(2.4, -2.4), label = c("Initiator", "Sink"), hjust = 0, size = 2.6, colour = "grey40") +
  scale_x_discrete(drop = FALSE) +
  scale_colour_manual(values = POP_COL, name = NULL) +
  labs(x = "Age group (years)", y = "Osteoporosis (M81):\ninitiator-sink score (z)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")

cc <- res[population == "Combined", .N, by = .(role, chapter = chapter_name(chapter_short), age_band)]
cc[, N_signed := fifelse(role == "Sink", -N, N)]
ord <- cc[, .(t = sum(N)), by = chapter][order(t), chapter]
cc[, chapter := factor(chapter, levels = ord)][, age := age_factor(age_band)]
lim <- max(abs(cc[, .(s = sum(N_signed)), by = .(chapter, role)]$s))
pc <- ggplot(cc, aes(N_signed, chapter, fill = age)) +
  geom_col(width = 0.75) + geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.4) +
  scale_fill_viridis_d(option = "plasma", direction = -1, name = "Age group\n(years)", drop = FALSE) +
  scale_x_continuous(limits = c(-lim, lim) * 1.05, labels = abs) +
  annotate("text", x = c(-lim, lim) * 0.95, y = 0.4, label = c("Sinks", "Initiators"),
           hjust = c(0, 1), vjust = 0, size = 2.8, fontface = "bold", colour = "grey30") +
  coord_cartesian(clip = "off") +
  labs(x = "Diagnoses (summed over age groups)", y = NULL) +
  theme(legend.position = "right")

fig <- (pa | pb) / pc + plot_layout(heights = c(1, 1.35)) + plot_annotation(tag_levels = "a")
save_fig(fig, file.path(FIG_OUT, "Figure3_roles.pdf"), 11, 9)
