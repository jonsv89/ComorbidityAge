#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Overlap with ordered and unordered matching, RR concordance in shared pairs and chapter composition
# of method-exclusive pairs (Supplementary Text S2; Supplementary Table S6).
# Usage: Rscript 03_cooccurrence_cmh/05_overlap_ordered_unordered.R

library(data.table)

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

edge_set_ordered   <- function(dt) unique(paste(dt$disease_a, dt$disease_b, sep = "->"))
edge_set_unordered <- function(dt) unique(paste(pmin(dt$disease_a, dt$disease_b),
                                                  pmax(dt$disease_a, dt$disease_b), sep = "_"))

compare_group <- function(ab, pop, win, matching) {
  edge_fun <- if (matching == "ordered") edge_set_ordered else edge_set_unordered
  ours_edges   <- edge_fun(ours_all[age_band == ab & population == pop & window == win])
  dervic_edges <- edge_fun(dervic[age_band == ab & population == pop])
  n_int   <- length(intersect(ours_edges, dervic_edges))
  n_union <- length(union(ours_edges, dervic_edges))
  data.table(
    age_band = ab, population = pop, window = win, matching = matching,
    n_ours = length(ours_edges), n_dervic = length(dervic_edges), n_interseccion = n_int,
    jaccard = if (n_union > 0) n_int / n_union else NA_real_,
    pct_ours_recuperado_por_dervic = if (length(ours_edges) > 0) 100 * n_int / length(ours_edges) else NA_real_,
    pct_dervic_recuperado_por_ours = if (length(dervic_edges) > 0) 100 * n_int / length(dervic_edges) else NA_real_
  )
}

comparison3 <- rbindlist(lapply(c("ordered", "unordered"), function(m)
  rbindlist(lapply(windows_ours, function(win)
    rbindlist(lapply(age_levels, function(ab)
      rbindlist(lapply(c("mujeres", "hombres", "total"), function(pop)
        compare_group(ab, pop, win, m)))))))))
comparison3[, age_band := factor(age_band, levels = age_levels)]
fwrite(comparison3, file.path(out_dir, "ours_vs_dervic_comparison_v3.csv"))

cat("=== [1] Ordered vs unordered matching, window 0_5, by stratum ===\n")
print(comparison3[window == "0_5", .(age_band, population, matching, n_ours, n_dervic,
                                       jaccard, pct_ours_recuperado_por_dervic,
                                       pct_dervic_recuperado_por_ours)])

cat("\n=== [2] Overall (mean over strata), window 0_5 ===\n")
summary3 <- comparison3[window == "0_5", .(
  mean_pct_ours_rec   = round(mean(pct_ours_recuperado_por_dervic, na.rm = TRUE), 1),
  mean_pct_dervic_rec = round(mean(pct_dervic_recuperado_por_ours, na.rm = TRUE), 1),
  mean_jaccard        = round(mean(jaccard, na.rm = TRUE), 3)
), by = .(population, matching)]
print(summary3[order(matching, population)])

cat("\n=== [3] Window sensitivity (0-1 vs 0-5), both matchings ===\n")
window_sens <- comparison3[window %in% c("0_1", "0_5"),
  .(mean_recovery = round(mean(pct_ours_recuperado_por_dervic, na.rm = TRUE), 1)),
  by = .(window, population, matching)]
print(window_sens[order(matching, population, window)])

cat("\n=== [4] CMH/directional size ratio at 90+, window 0_5 ===\n")
print(comparison3[window == "0_5" & age_band == "90+" & matching == "ordered",
                   .(population, n_ours, n_dervic, ratio = round(n_dervic / n_ours, 1))])

ours_rr <- readRDS("results_by_age_rr/significant_rr_by_age.rds")
ours_rr <- ours_rr[window == "0_5" & population %in% c("mujeres", "hombres", "total"),
                    .(disease_a, disease_b, age_band, population, RR_ours = RR_shrunk)]

dervic_rr <- copy(dervic)
setnames(dervic_rr, "RR", "RR_dervic")

shared_rr_ordered <- merge(ours_rr, dervic_rr, by = c("disease_a", "disease_b", "age_band", "population"))
shared_rr_ordered[, matching := "ordered"]

ours_rr[, pair_key := paste(pmin(disease_a, disease_b), pmax(disease_a, disease_b), sep = "_")]
dervic_rr[, pair_key := paste(pmin(disease_a, disease_b), pmax(disease_a, disease_b), sep = "_")]
dervic_rr_agg <- dervic_rr[, .(RR_dervic = mean(RR_dervic)), by = .(pair_key, age_band, population)]

shared_rr_unordered <- merge(unique(ours_rr[, .(disease_a, disease_b, pair_key, age_band, population, RR_ours)]),
                              dervic_rr_agg, by = c("pair_key", "age_band", "population"))
shared_rr_unordered[, matching := "unordered"]

concord_all <- function(dt) {
  dt[, {
    test <- suppressWarnings(cor.test(RR_ours, RR_dervic, method = "spearman"))
    list(n_shared = .N, rho = unname(test$estimate), p_value = test$p.value)
  }, by = population]
}

cat("\n=== [5] Pooled RR concordance (all ages), ordered matching ===\n")
print(concord_all(shared_rr_ordered))
cat("\n=== [5b] Pooled RR concordance (all ages), unordered matching ===\n")
print(concord_all(shared_rr_unordered))

rho_ordered_total <- suppressWarnings(cor.test(shared_rr_ordered$RR_ours, shared_rr_ordered$RR_dervic, method = "spearman"))
cat(sprintf("\nConcordancia ORDENADA, todo junto: rho=%.3f, n=%d, p=%.3g\n",
            unname(rho_ordered_total$estimate), nrow(shared_rr_ordered), rho_ordered_total$p.value))
rho_unordered_total <- suppressWarnings(cor.test(shared_rr_unordered$RR_ours, shared_rr_unordered$RR_dervic, method = "spearman"))
cat(sprintf("Concordancia NO ORDENADA, todo junto: rho=%.3f, n=%d, p=%.3g\n",
            unname(rho_unordered_total$estimate), nrow(shared_rr_unordered), rho_unordered_total$p.value))

fwrite(concord_all(shared_rr_ordered),   file.path(out_dir, "rr_concordance_pooled_ordered.csv"))
fwrite(concord_all(shared_rr_unordered), file.path(out_dir, "rr_concordance_pooled_unordered.csv"))

decompose_unique <- function(ab_set, pop, win = "0_5") {
  ours_sub   <- ours_all[age_band %in% ab_set & population == pop & window == win]
  dervic_sub <- dervic[age_band %in% ab_set & population == pop]

  ours_edges_u   <- unique(paste(pmin(ours_sub$disease_a, ours_sub$disease_b),
                                   pmax(ours_sub$disease_a, ours_sub$disease_b), sep = "_"))
  dervic_edges_u <- unique(paste(pmin(dervic_sub$disease_a, dervic_sub$disease_b),
                                   pmax(dervic_sub$disease_a, dervic_sub$disease_b), sep = "_"))

  only_ours   <- setdiff(ours_edges_u, dervic_edges_u)
  only_dervic <- setdiff(dervic_edges_u, ours_edges_u)

  chapter_breakdown <- function(pairs_vec) {
    if (length(pairs_vec) == 0) return(data.table(chapter_short = character(), N = integer(), pct = numeric()))
    dt <- data.table(pair = pairs_vec)
    dt[, c("disease_x", "disease_y") := tstrsplit(pair, "_", fixed = TRUE)]
    long <- rbind(dt[, .(code = disease_x)], dt[, .(code = disease_y)])
    long <- merge(long, icd_labels[, .(code, chapter_short)], by = "code", all.x = TRUE)
    tab <- long[, .N, by = chapter_short][order(-N)]
    tab[, pct := round(100 * N / length(pairs_vec), 1)]
    tab
  }

  list(n_only_ours = length(only_ours), n_only_dervic = length(only_dervic),
       chapters_only_ours = chapter_breakdown(only_ours),
       chapters_only_dervic = chapter_breakdown(only_dervic))
}

for (pop in c("total", "mujeres", "hombres")) {
  cat(sprintf("\n\n########## [6] Population: %s ##########\n", pop))

  cat("\n--- All ages ---\n")
  d_all <- decompose_unique(age_levels, pop)
  cat(sprintf("Directional only: %d | CMH only: %d\n", d_all$n_only_ours, d_all$n_only_dervic))
  cat("Top chapters, directional only (10):\n"); print(head(d_all$chapters_only_ours, 10))
  cat("Top chapters, CMH only (10):\n"); print(head(d_all$chapters_only_dervic, 10))

  cat("\n--- Ages with the lowest recovery (60-70, 70-80) ---\n")
  d_low <- decompose_unique(c("60-70", "70-80"), pop)
  cat(sprintf("Directional only: %d | CMH only: %d\n", d_low$n_only_ours, d_low$n_only_dervic))
  cat("Top chapters, directional only (10):\n"); print(head(d_low$chapters_only_ours, 10))

  cat("\n--- Ages with the highest recovery (20-30, 90+) ---\n")
  d_high <- decompose_unique(c("20-30", "90+"), pop)
  cat(sprintf("Directional only: %d | CMH only: %d\n", d_high$n_only_ours, d_high$n_only_dervic))
  cat("Top chapters, directional only (10):\n"); print(head(d_high$chapters_only_ours, 10))

  fwrite(d_all$chapters_only_ours,   file.path(out_dir, sprintf("only_ours_chapters_%s_allages.csv", pop)))
  fwrite(d_all$chapters_only_dervic, file.path(out_dir, sprintf("only_dervic_chapters_%s_allages.csv", pop)))
  fwrite(d_low$chapters_only_ours,   file.path(out_dir, sprintf("only_ours_chapters_%s_lowrecovery.csv", pop)))
  fwrite(d_high$chapters_only_ours,  file.path(out_dir, sprintf("only_ours_chapters_%s_highrecovery.csv", pop)))
}
