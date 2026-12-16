#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Supplementary Figure S6 and Table S11 (washout); counts < 5 are masked.
# Usage: Rscript 04_order_reversals/14_washout_figure_table.R washout_reversal_tests.csv supp/

suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork); library(ggrepel)})
a <- commandArgs(trailingOnly = TRUE)
IN <- if (length(a) >= 1) a[1] else "washout_reversal_tests.csv"
OUT <- if (length(a) >= 2) a[2] else "supp"; dir.create(OUT, showWarnings = FALSE)
x <- fread(IN)
x <- x[grepl("10", thresholds)]
x[, Set := factor(fifelse(core_pop, "Core (validated at all three thresholds)", "Validated at >= 10 cases"),
                  levels = c("Core (validated at all three thresholds)", "Validated at >= 10 cases"))]
x[, Retained := factor(fifelse(retained_p05 & fdr_washout < 0.05, "Retained", "Not retained"), levels = c("Retained", "Not retained"))]
x[, pair := paste0(disease_x, "-", disease_y)]
x[, label := fifelse(pair == "M81-N95" & population == "Combined", "M81-N95 (combined, women)", fifelse(Retained == "Not retained", paste0(pair, " (", tolower(population), ")"), ""))]
COL <- c("Core (validated at all three thresholds)" = "#B03A2E", "Validated at >= 10 cases" = "grey50")
SH <- c(Retained = 16, `Not retained` = 1)
th <- theme_minimal(base_size = 8) + theme(panel.grid.minor = element_blank(), legend.position = "bottom", legend.box = "vertical",
                                           plot.tag = element_text(face = "bold"))
pl <- rbind(x[, .(panel = "Stratum where A recorded first is preferred", before = score_fwd_no_washout, after = score_fwd_washout, Set, Retained, label)],
            x[, .(panel = "Stratum where B recorded first is preferred", before = score_bwd_no_washout, after = score_bwd_washout, Set, Retained, label)])
lim <- range(c(pl$before, pl$after))
ga <- ggplot(pl, aes(before, after, colour = Set, shape = Retained)) +
  geom_hline(yintercept = 0, colour = "grey75") + geom_vline(xintercept = 0, colour = "grey75") + geom_abline(linetype = 2, colour = "grey40") +
  geom_point(size = 1.4) + geom_text_repel(aes(label = label), size = 2.2, colour = "black", min.segment.length = 0, max.overlaps = 50) +
  facet_wrap(~ panel) + coord_equal(xlim = lim, ylim = lim) + scale_colour_manual(values = COL, name = NULL) + scale_shape_manual(values = SH, name = NULL) +
  labs(x = "Directional preference without washout\n(log RR A->B minus log RR B->A)", y = "With two-year washout", tag = "a") + th
gb <- ggplot(x, aes(z_no_washout, z_washout, colour = Set, shape = Retained)) +
  geom_hline(yintercept = qnorm(0.025), linetype = 3, colour = "grey40") + geom_abline(linetype = 2, colour = "grey40") +
  geom_point(size = 1.4) + geom_text_repel(aes(label = label), size = 2.2, colour = "black", min.segment.length = 0, max.overlaps = 50) +
  scale_colour_manual(values = COL, name = NULL) + scale_shape_manual(values = SH, name = NULL) +
  labs(x = "z for the change in preference between strata,\nwithout washout (unshrunk relative risks)", y = "z with two-year washout", tag = "b") + th
p <- (ga + gb + plot_layout(widths = c(2, 1.1), guides = "collect")) & theme(legend.position = "bottom")
ggsave(file.path(OUT, "supp_fig_washout_reversals.pdf"), p, width = 8.4, height = 3.6, device = "pdf")
ggsave(file.path(OUT, "supp_fig_washout_reversals.png"), p, width = 8.4, height = 3.6, dpi = 300, bg = "white")

tab <- x[order(-core_pop, z_no_washout), .(
  Population = population, Pair = pair, `A first` = ab_fwd, `B first` = ab_bwd,
  `Core` = fifelse(core_pop, "yes", ""),
  `z (paper)` = sprintf("%.2f", z_shrunk), `z, no washout` = sprintf("%.2f", z_no_washout), `z, washout` = sprintf("%.2f", z_washout),
  `Preference A-first stratum` = sprintf("%.2f → %.2f", score_fwd_no_washout, score_fwd_washout),
  `Preference B-first stratum` = sprintf("%.2f → %.2f", score_bwd_no_washout, score_bwd_washout),
  `Min. events (washout)` = fifelse(is.na(min_events_washout), "", fifelse(min_events_washout < 5, "<5", as.character(min_events_washout))),
  `FDR (washout)` = formatC(fdr_washout, format = "e", digits = 1),
  Retained = fifelse(retained_p05 & fdr_washout < 0.05, "yes", "no"))]
fwrite(tab, file.path(OUT, "supp_table_washout_reversals.csv"))
cat(sprintf("%d pairs; retained %d; core %d, core retained %d\n", nrow(x), sum(tab$Retained == "yes"),
            sum(x$core_pop), sum(tab$Retained == "yes" & tab$Core == "yes")))
