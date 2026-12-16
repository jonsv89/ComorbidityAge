#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Figure 5. Intermediate diagnoses recorded between two conditions across adulthood.
# Usage: Rscript 09_figures/fig5_intermediate.R [--panel_a design.png]

source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "fig_style.R"))
args <- commandArgs(trailingOnly = TRUE)
PANEL_A <- if ("--panel_a" %in% args) args[which(args == "--panel_a") + 1] else NA
D <- "age_manuscript_figures_tables/mediation_full_byage_ge1.5"
Y <- age_lab("30-40"); O <- age_lab("70-80")

pv <- fread(file.path(D, "pooled_vs_age_specific_summary.csv"))
b <- melt(pv, id.vars = "age_band", measure.vars = c("n_replicates_pooled", "n_new_age_specific"), variable.name = "group", value.name = "n")
b[, group := factor(group, levels = c("n_new_age_specific", "n_replicates_pooled"),
                    labels = c("Only in the age-stratified analysis", "Also in the pooled analysis"))]
b[, pct := 100 * n / sum(n), by = age_band][, age := age_factor(age_band)]
tot <- pv[, .(age = age_factor(age_band), n_significant)]
pb <- ggplot(b, aes(age, n, fill = group)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%s\n(%.0f%%)", scales::comma(n), pct)), position = position_stack(vjust = 0.5), size = 2.3, colour = "white") +
  geom_text(data = tot, aes(age, n_significant, label = scales::comma(n_significant)), inherit.aes = FALSE, vjust = -0.4, size = 2.6) +
  scale_fill_manual(values = c("Only in the age-stratified analysis" = "#E08214", "Also in the pooled analysis" = "grey55"), name = NULL) +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.08))) +
  scale_x_discrete(drop = TRUE) +
  labs(x = "Age group (years)", y = "Intermediate diagnoses (A, D, B)") +
  theme(legend.direction = "vertical")

cmp <- fread(file.path(D, "mediator_change_extremes_30-40_vs_70-80.csv"))
c8 <- copy(cmp[change_type != "neither_significant"])
c8[change_type == "lost_significance_in_old", sub := fifelse(status_old == "candidate_not_sig", "Tested in the other age group, below criterion", "Not a candidate in the other age group")]
c8[change_type == "gained_significance_in_old", sub := fifelse(status_young == "candidate_not_sig", "Tested in the other age group, below criterion", "Not a candidate in the other age group")]
c8[change_type == "both_significant", sub := fifelse(!is.na(fdr_change) & fdr_change < 0.05, "Both ages, proportion changed (FDR < 0.05)", "Both ages, no significant change")]
c8[, bar := factor(change_type, levels = c("lost_significance_in_old", "gained_significance_in_old", "both_significant"),
                   labels = c(paste("Only at", Y), paste("Only at", O), "At both ages"))]
c8 <- c8[, .N, by = .(bar, sub)]
c8[, sub := factor(sub, levels = c("Not a candidate in the other age group", "Tested in the other age group, below criterion",
                                   "Both ages, no significant change", "Both ages, proportion changed (FDR < 0.05)"))]
tc <- c8[, .(N = sum(N)), by = bar]
pc <- ggplot(c8, aes(bar, N, fill = sub)) +
  geom_col(width = 0.65) +
  geom_text(data = tc, aes(bar, N, label = scales::comma(N)), inherit.aes = FALSE, vjust = -0.4, size = 2.6) +
  scale_fill_manual(values = c("grey80", "grey55", "#7B3294", "#C2A5CF"), name = NULL, drop = FALSE) +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Intermediate diagnoses (A, D, B)") +
  theme(legend.direction = "vertical")

ex <- data.table(A = c("F17", "F32", "I10", "M25", "M65"), D = c("J42", "F30", "N17", "R74", "M66"), B = c("J44", "F31", "N18", "K76", "M75"),
                 label = c("Tobacco use → chronic bronchitis → COPD", "Depression → manic episode → bipolar disorder",
                           "Hypertension → acute kidney failure → CKD", "Joint disorders → abnormal serum enzymes → liver disease",
                           "Synovitis → tendon rupture → shoulder lesions"))
d <- merge(ex, cmp, by = c("A", "D", "B"), all.x = TRUE, sort = FALSE)
d[, label := factor(label, levels = rev(ex$label))]
long <- rbind(d[, .(label, age = Y, enrich = enrich_young, status = status_young)], d[, .(label, age = O, enrich = enrich_old, status = status_old)])
long[, met := status == "significant"]
pts <- long[!is.na(enrich)]; miss <- long[is.na(enrich)]
seg <- d[!is.na(enrich_young) & !is.na(enrich_old)]
AGECOL <- setNames(c("#2C7BB6", "#D7191C"), c(Y, O))
pd <- ggplot() +
  geom_vline(xintercept = 1.5, linetype = "dashed", colour = "grey60") +
  geom_segment(data = seg, aes(x = enrich_young, xend = enrich_old, y = label, yend = label), colour = "grey70", linewidth = 0.8) +
  geom_point(data = pts, aes(enrich, label, colour = age, shape = met), size = 2.8, stroke = 1) +
  geom_text(data = miss, aes(0.37, label, colour = age, label = paste0("not a candidate at ", age)), hjust = 0, size = 2.3, fontface = "italic", show.legend = FALSE) +
  scale_x_log10(limits = c(0.35, 60), breaks = c(1, 1.5, 3, 10, 30), labels = c("1", "1.5", "3", "10", "30")) +
  scale_colour_manual(values = AGECOL, name = "Age group (years)") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "Criterion met", `FALSE` = "Criterion not met"), name = NULL) +
  labs(x = "Specific enrichment (log scale)", y = NULL)

schematic_5a <- function() {
  OR <- "#E08214"; PU <- "#7B3294"; INK <- "grey25"; ar <- arrow(length = unit(5, "pt"), type = "closed")
  tri <- function(x0, y0, d, col) data.table(x = c(x0, x0 + 5, x0 + 2.5), y = c(y0, y0, y0 + 2.6), lab = c("A", "B", d), col = c("g", "g", col))
  nodes <- rbind(tri(1.5, 2.2, "D", "o"), tri(29.5, 5.6, "D1", "o"), tri(29.5, 1.0, "D2", "p"))
  edg <- function(x0, y0) data.table(x = c(x0 + 0.75, x0 + 0.45, x0 + 2.95), y = c(y0, y0 + 0.55, y0 + 2.05),
                                     xend = c(x0 + 4.25, x0 + 2.05, x0 + 4.55), yend = c(y0, y0 + 2.05, y0 + 0.55))
  edges <- rbind(edg(1.5, 2.2), edg(29.5, 5.6), edg(29.5, 1.0))
  tl <- data.table(y = c(6.6, 3.4), grp = c("Group 1: B recorded within 5 years", "Group 2: no B within 5 years"))
  X0 <- 12; X1 <- 22
  ggplot() +
    annotate("text", x = c(0.3, 11.2, 25.6), y = 9.9, hjust = 0, fontface = "bold", size = 3,
             label = c("1  Candidate D", "2  Two groups of patients with A", "3  Same test in each age group")) +
    geom_segment(data = edges, aes(x, y, xend = xend, yend = yend), arrow = ar, colour = INK, linewidth = 0.5) +
    geom_point(data = nodes, aes(x, y, fill = col), shape = 21, size = 7, colour = "white") +
    geom_text(data = nodes, aes(x, y, label = lab), colour = "white", fontface = "bold", size = 2.8) +
    annotate("text", x = 4, y = 0.9, size = 2.4, colour = INK, label = "D associated with\nboth A and B", lineheight = 0.95) +
    annotate("rect", xmin = X0, xmax = X1, ymin = c(6.25, 3.05), ymax = c(6.95, 3.75), fill = c("#FCE5CD", "grey92")) +
    geom_segment(data = tl, aes(x = X0, xend = X1, y = y, yend = y), colour = INK, linewidth = 0.6) +
    geom_text(data = tl, aes(x = X0, y = y + 0.85, label = grp), hjust = 0, size = 2.4, colour = INK) +
    annotate("point", x = c(X0, X0, X1), y = c(6.6, 3.4, 6.6), shape = 21, size = 4.5, fill = "grey40", colour = "white") +
    annotate("text", x = c(X0, X0, X1), y = c(6.6, 3.4, 6.6), label = c("A", "A", "B"), colour = "white", size = 2.3, fontface = "bold") +
    annotate("segment", x = X1, xend = X1, y = 3.05, yend = 3.75, colour = INK, linewidth = 0.8) +
    annotate("text", x = X1, y = 2.65, label = "5 years", size = 2.2, colour = INK) +
    annotate("point", x = c(17.5, 15.8), y = c(6.6, 3.4), shape = 23, size = 3.2, fill = OR, colour = "white") +
    annotate("text", x = (X0 + X1) / 2, y = 0.9, size = 2.3, colour = INK, lineheight = 0.95,
             label = "Specific enrichment = share with D in group 1 / share with D in group 2\nIntermediate diagnosis if FDR < 0.05 and enrichment \u2265 1.5") +
    annotate("text", x = 25.6, y = c(8.0, 3.4), hjust = 0, size = 2.5, fontface = "bold", colour = c("#2C7BB6", "#D7191C"),
             label = paste0(c(age_lab("30-40"), age_lab("70-80")), "\nyears"), lineheight = 0.9) +
    scale_fill_manual(values = c(g = "grey40", o = OR, p = PU), guide = "none") +
    coord_cartesian(xlim = c(0, 36), ylim = c(0, 10.4), expand = FALSE, clip = "off") + theme_void() +
    theme(plot.tag = element_text(face = "bold", size = 11))
}
pa <- if (!is.na(PANEL_A) && file.exists(PANEL_A) && requireNamespace("png", quietly = TRUE)) {
  wrap_elements(full = grid::rasterGrob(png::readPNG(PANEL_A), interpolate = TRUE)) + labs(tag = "a")
} else wrap_elements(full = schematic_5a() + labs(tag = "a"))
fig <- pa / wrap_elements(full = (pb + labs(tag = "b")) | (pc + labs(tag = "c"))) / (pd + labs(tag = "d")) +
  plot_layout(heights = c(0.85, 1.3, 1))
save_fig(fig, file.path(FIG_OUT, "Figure5_intermediate.pdf"), 9, 12)
