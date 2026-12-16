#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Overlap between the directional networks and the co-occurrence networks (unordered pairs),
# by age stratum, population and window; ICD-10 chapters of the pairs exclusive to each method.
# Usage: Rscript 03_cooccurrence_cmh/04_overlap_directional_vs_cmh.R

library(data.table)
library(ggplot2)

out_dir <- "./dervic_cmh_results/"
age_levels <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")
windows_ours <- c("0_1","0_2","0_3","0_4","0_5")
icd_labels <- fread("icd10_3char_labels.csv")

ours_all <- readRDS("results_by_age_rr/significant_rr_by_age.rds")
ours_all <- ours_all[population %in% c("mujeres", "hombres", "total") & window %in% windows_ours]

dervic_mf <- fread(file.path(out_dir, "dervic_style_significant_all_windows.csv"))
dervic_mf[, age_band := age_levels[age_group]]
dervic_mf[, population := fifelse(sex == "F", "mujeres", "hombres")]

dervic_total <- fread(file.path(out_dir, "dervic_style_significant_all_windows_total.csv"))
dervic_total[, age_band := age_levels[age_group]]
dervic_total[, population := "total"]

dervic <- rbind(dervic_mf[, .(disease_a, disease_b, age_band, population, RR)],
                 dervic_total[, .(disease_a, disease_b, age_band, population, RR)])
dervic[, age_band := factor(age_band, levels = age_levels)]

compare_group_v4 <- function(ab, pop, win) {
  ours_sub   <- ours_all[age_band == ab & population == pop & window == win]
  dervic_sub <- dervic[age_band == ab & population == pop]

  ours_ordered <- paste(ours_sub$disease_a, ours_sub$disease_b, sep = "->")
  n_ours <- length(unique(ours_ordered))

  ours_key_per_edge <- paste(pmin(ours_sub$disease_a, ours_sub$disease_b),
                              pmax(ours_sub$disease_a, ours_sub$disease_b), sep = "_")
  ours_keys_unique <- unique(ours_key_per_edge)

  dervic_keys <- unique(paste(pmin(dervic_sub$disease_a, dervic_sub$disease_b),
                                pmax(dervic_sub$disease_a, dervic_sub$disease_b), sep = "_"))
  n_dervic <- length(dervic_keys)

  ours_unique_edges_dt <- unique(data.table(edge = ours_ordered, pkey = ours_key_per_edge))
  n_ours_recovered <- ours_unique_edges_dt[, sum(pkey %in% dervic_keys)]

  n_dervic_recovered <- sum(dervic_keys %in% ours_keys_unique)

  n_union_keys <- length(union(ours_keys_unique, dervic_keys))
  n_int_keys   <- length(intersect(ours_keys_unique, dervic_keys))

  data.table(
    age_band = ab, population = pop, window = win,
    n_ours = n_ours, n_dervic = n_dervic,
    jaccard = if (n_union_keys > 0) n_int_keys / n_union_keys else NA_real_,
    pct_ours_recuperado_por_dervic = if (n_ours > 0) 100 * n_ours_recovered / n_ours else NA_real_,
    pct_dervic_recuperado_por_ours = if (n_dervic > 0) 100 * n_dervic_recovered / n_dervic else NA_real_
  )
}

comparison_final <- rbindlist(lapply(windows_ours, function(win)
  rbindlist(lapply(age_levels, function(ab)
    rbindlist(lapply(c("mujeres", "hombres", "total"), function(pop)
      compare_group_v4(ab, pop, win)))))))
comparison_final[, age_band := factor(age_band, levels = age_levels)]
fwrite(comparison_final, file.path(out_dir, "ours_vs_dervic_comparison_FINAL.csv"))

cat("=== Window 0_5 ===\n")
print(comparison_final[window == "0_5", .(age_band, population, n_ours, n_dervic, jaccard,
                                            pct_ours_recuperado_por_dervic,
                                            pct_dervic_recuperado_por_ours)])

cat("\n=== Overall (mean over strata), window 0_5 ===\n")
print(comparison_final[window == "0_5", .(
  mean_pct_ours_rec   = round(mean(pct_ours_recuperado_por_dervic, na.rm = TRUE), 1),
  mean_pct_dervic_rec = round(mean(pct_dervic_recuperado_por_ours, na.rm = TRUE), 1),
  mean_jaccard        = round(mean(jaccard, na.rm = TRUE), 3)
), by = population])

cat("\n=== Window sensitivity (0-1 vs 0-5) ===\n")
print(comparison_final[window %in% c("0_1", "0_5"),
  .(mean_recovery = round(mean(pct_ours_recuperado_por_dervic, na.rm = TRUE), 1)),
  by = .(window, population)][order(population, window)])

cat("\n=== CMH/directional size ratio at 90+ ===\n")
print(comparison_final[window == "0_5" & age_band == "90+",
                        .(population, n_ours, n_dervic, ratio = round(n_dervic / n_ours, 1))])

plot1_dt <- melt(comparison_final[window == "0_5"], id.vars = c("age_band", "population"),
                  measure.vars = c("pct_ours_recuperado_por_dervic", "pct_dervic_recuperado_por_ours"),
                  variable.name = "direccion", value.name = "pct")
plot1_dt[, direccion := fifelse(direccion == "pct_ours_recuperado_por_dervic",
                                 "% nuestro -> tambien en Dervic-style",
                                 "% Dervic-style -> tambien en lo nuestro")]

p1 <- ggplot(plot1_dt, aes(x = age_band, y = pct, color = population, group = population)) +
  geom_line(linewidth = 1) + geom_point(size = 1.8) +
  facet_wrap(~direccion, ncol = 1) +
  scale_color_manual(values = c(mujeres = "#B6453A", hombres = "#4A75A9", total = "#39767E")) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ylim(0, 100) +
  labs(title = "Recovery (unordered pair), window 0-5 years",
       x = "Age group", y = "% recuperado", color = "Population")
p1
ggsave(file.path(out_dir, "recovery_both_directions_0_5_FINAL.pdf"), p1, width = 9, height = 9)

comparison_final[, window_label := factor(window, levels = windows_ours,
                                           labels = c("0-1a", "0-2a", "0-3a", "0-4a", "0-5a"))]

p2 <- ggplot(comparison_final, aes(x = age_band, y = pct_ours_recuperado_por_dervic,
                                    color = window_label, group = window_label)) +
  geom_line(linewidth = 0.8) + geom_point(size = 1.5) +
  facet_wrap(~population) +
  scale_color_viridis_d(option = "plasma", end = 0.9) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ylim(0, 100) +
  labs(title = "Effect of window length on recovery",
       x = "Age group", y = "% recuperado", color = "Window")
p2
ggsave(file.path(out_dir, "recovery_by_window_size_FINAL.pdf"), p2, width = 11, height = 6)

p2b <- ggplot(comparison_final, aes(x = age_band, y = pct_dervic_recuperado_por_ours,
                                     color = window_label, group = window_label)) +
  geom_line(linewidth = 0.8) + geom_point(size = 1.5) +
  facet_wrap(~population) +
  scale_color_viridis_d(option = "plasma", end = 0.9) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ylim(0, 100) +
  labs(title = "Effect of window length on reverse recovery",
       x = "Age group", y = "% recuperado", color = "Window")
p2b
ggsave(file.path(out_dir, "recovery_by_window_size_reverse_FINAL.pdf"), p2b, width = 11, height = 6)

chapter_importance <- function(pop) {
  ours_sub   <- ours_all[population == pop & window == "0_5"]
  dervic_sub <- dervic[population == pop]

  ours_keys_u   <- unique(paste(pmin(ours_sub$disease_a, ours_sub$disease_b),
                                  pmax(ours_sub$disease_a, ours_sub$disease_b), sep = "_"))
  dervic_keys_u <- unique(paste(pmin(dervic_sub$disease_a, dervic_sub$disease_b),
                                  pmax(dervic_sub$disease_a, dervic_sub$disease_b), sep = "_"))

  only_ours   <- setdiff(ours_keys_u, dervic_keys_u)
  only_dervic <- setdiff(dervic_keys_u, ours_keys_u)

  chap_pct <- function(pairs_vec, label) {
    if (length(pairs_vec) == 0) return(data.table())
    dt <- data.table(pair = pairs_vec)
    dt[, c("x", "y") := tstrsplit(pair, "_", fixed = TRUE)]
    long <- rbind(dt[, .(code = x)], dt[, .(code = y)])
    long <- merge(long, icd_labels[, .(code, chapter_short)], by = "code", all.x = TRUE)
    tab <- long[, .N, by = chapter_short]
    tab[, pct := 100 * N / length(pairs_vec)]
    tab[, method := label]
    tab
  }

  rbind(chap_pct(only_ours, "Nuestro (direccional)"),
        chap_pct(only_dervic, "Dervic-style (no direccional)"))
}

chapter_plot_data <- rbindlist(lapply(c("total", "mujeres", "hombres"), function(pop) {
  d <- chapter_importance(pop)
  d[, population := pop]
  d
}))

top_chapters <- chapter_plot_data[population == "total", .(mean_pct = mean(pct)), by = chapter_short][
  order(-mean_pct)][1:10, chapter_short]
chapter_plot_top <- chapter_plot_data[chapter_short %in% top_chapters]
chap_order <- chapter_plot_top[population == "total", .(m = mean(pct)), by = chapter_short][order(-m), chapter_short]
chapter_plot_top[, chapter_short := factor(chapter_short, levels = chap_order)]
chapter_plot_top[, population := factor(population, levels = c("total", "mujeres", "hombres"),
                                          labels = c("Total", "Mujeres", "Hombres"))]

p3 <- ggplot(chapter_plot_top, aes(x = chapter_short, y = pct, fill = method)) +
  geom_col(position = "dodge") +
  facet_wrap(~population, ncol = 1) +
  scale_fill_manual(values = c("Nuestro (direccional)" = "#39767E",
                                "Dervic-style (no direccional)" = "grey55")) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "ICD-10 chapters of the pairs exclusive to each method",
       subtitle = "Window 0-5 years, unordered pair, all age groups",
       x = "ICD-10 chapter", y = "% of pairs exclusive to the method", fill = NULL)
p3
ggsave(file.path(out_dir, "chapter_importance_by_method.pdf"), p3, width = 9, height = 10)

cat("\nSaved: recovery_both_directions_0_5_FINAL.pdf, recovery_by_window_size_FINAL.pdf, \n")
cat("          recovery_by_window_size_reverse_FINAL.pdf, chapter_importance_by_method.pdf\n")
