#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Jaccard index of women and men with and without anatomically sex-exclusive ICD-10 codes
# (Supplementary Table S1).
# Usage: Rscript 02_sex_comparison/03_sex_exclusive_diagnoses.R

library(data.table)
library(ggplot2)

out_dir <- "./age_range_comorbidities/"

if (!exists("icd_labels")) {
  icd_labels <- fread("icd10_3char_labels.csv")
}
if (!exists("sig")) {
  sig <- readRDS("results_by_age_rr/significant_rr_by_age.rds")
  age_levels <- c("0-10","10-20","20-30","30-40","40-50",
                   "50-60","60-70","70-80","80-90","90+")
  sig[, age_band := factor(age_band, levels = age_levels)]
}
if (!exists("window_sel")) window_sel <- "0_5"
if (!exists("min_cases"))  min_cases  <- 10
if (!exists("get_edge_set")) {
  get_edge_set <- function(dt, ab, pop, window_sel, min_cases) {
    sub <- dt[age_band == ab & population == pop & window == window_sel &
                cases_event >= min_cases]
    unique(paste(sub$disease_a, sub$disease_b, sep = "->"))
  }
}
if (!exists("age_levels")) {
  age_levels <- c("0-10","10-20","20-30","30-40","40-50",
                   "50-60","60-70","70-80","80-90","90+")
}
if (!exists("sex_similarity")) {
  sex_similarity <- rbindlist(lapply(age_levels, function(ab) {
    edges_w <- get_edge_set(sig, ab, "mujeres", window_sel, min_cases)
    edges_m <- get_edge_set(sig, ab, "hombres", window_sel, min_cases)
    n_int   <- length(intersect(edges_w, edges_m))
    n_union <- length(union(edges_w, edges_m))
    data.table(age_band = ab, n_union = n_union,
               jaccard = if (n_union > 0) n_int / n_union else NA_real_)
  }))
  sex_similarity[, age_band := factor(age_band, levels = age_levels)]
}

female_only_blocks <- c(sprintf("C5%d", 1:8),
                         sprintf("N7%d", 0:9), sprintf("N8%d", 0:9),
                         sprintf("N9%d", 0:8),
                         sprintf("O%02d", 0:99))

male_only_blocks <- c(sprintf("C6%d", 0:3),
                       sprintf("N4%d", 0:9), sprintf("N5%d", 0:3))

sex_exclusive_codes <- unique(c(female_only_blocks, male_only_blocks))

n_present <- sum(sex_exclusive_codes %in% unique(c(sig$disease_a, sig$disease_b)))
cat(sprintf("Sex-specific codes defined: %d; present in the data: %d\n",
            length(sex_exclusive_codes), n_present))

sig_no_sexspecific <- sig[!(disease_a %in% sex_exclusive_codes) &
                             !(disease_b %in% sex_exclusive_codes)]

cat(sprintf("\nRows in sig: %d\n", nrow(sig)))
cat(sprintf("Rows after excluding sex-specific codes: %d (%.1f%% removed)\n",
            nrow(sig_no_sexspecific),
            100 * (1 - nrow(sig_no_sexspecific) / nrow(sig))))

sex_similarity_noex <- rbindlist(lapply(age_levels, function(ab) {
  edges_w <- get_edge_set(sig_no_sexspecific, ab, "mujeres", window_sel, min_cases)
  edges_m <- get_edge_set(sig_no_sexspecific, ab, "hombres", window_sel, min_cases)
  n_int   <- length(intersect(edges_w, edges_m))
  n_union <- length(union(edges_w, edges_m))
  jaccard <- if (n_union > 0) n_int / n_union else NA_real_
  data.table(age_band = ab, jaccard_sin_sexoespecificos = jaccard, n_union_sin = n_union)
}))
sex_similarity_noex[, age_band := factor(age_band, levels = age_levels)]

comparison_robustness <- merge(
  sex_similarity[, .(age_band, jaccard_original = jaccard, n_union_original = n_union)],
  sex_similarity_noex, by = "age_band")
setorder(comparison_robustness, age_band)
print(comparison_robustness)
fwrite(comparison_robustness, file.path(out_dir, "sex_jaccard_robustness.csv"))

p_robust <- ggplot(comparison_robustness, aes(x = age_band, group = 1)) +
  geom_line(aes(y = jaccard_original, color = "With sex-specific codes")) +
  geom_point(aes(y = jaccard_original, color = "With sex-specific codes")) +
  geom_line(aes(y = jaccard_sin_sexoespecificos, color = "Without sex-specific codes")) +
  geom_point(aes(y = jaccard_sin_sexoespecificos, color = "Without sex-specific codes")) +
  scale_color_manual(values = c("With sex-specific codes" = "grey60",
                                 "Without sex-specific codes" = "#39767E")) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Women-men Jaccard index with and without anatomically sex-specific codes",
       x = "Age group", y = "Jaccard index", color = NULL)
p_robust
ggsave(file.path(out_dir, "sex_jaccard_robustness.pdf"), p_robust, width = 9, height = 6)

decompose_divergence <- function(dt, ab, window_sel, min_cases, icd_labels) {
  edges_w <- get_edge_set(dt, ab, "mujeres", window_sel, min_cases)
  edges_m <- get_edge_set(dt, ab, "hombres", window_sel, min_cases)

  only_w <- setdiff(edges_w, edges_m)
  only_m <- setdiff(edges_m, edges_w)

  chapter_breakdown <- function(pairs_vec) {
    if (length(pairs_vec) == 0) return(data.table(chapter_short = character(), N = integer(), pct = numeric()))
    dt_pairs <- data.table(pair = pairs_vec)
    dt_pairs[, c("disease_a", "disease_b") := tstrsplit(pair, "->", fixed = TRUE)]
    long <- rbind(dt_pairs[, .(code = disease_a)], dt_pairs[, .(code = disease_b)])
    long <- merge(long, icd_labels[, .(code, chapter_short)], by = "code", all.x = TRUE)
    tab <- long[, .N, by = chapter_short][order(-N)]
    tab[, pct := round(100 * N / length(pairs_vec), 1)]
    tab
  }

  list(n_solo_mujeres = length(only_w), n_solo_hombres = length(only_m),
       solo_mujeres = chapter_breakdown(only_w),
       solo_hombres = chapter_breakdown(only_m))
}

for (ab_focus in c("20-30", "60-70")) {
  decomp <- decompose_divergence(sig_no_sexspecific, ab_focus, window_sel, min_cases, icd_labels)
  cat(sprintf("\n========== Stratum %s ==========\n", ab_focus))
  cat(sprintf("Women-only pairs: %d | Men-only pairs: %d\n",
              decomp$n_solo_mujeres, decomp$n_solo_hombres))
  cat("\nMost frequent chapters in women-only pairs:\n")
  print(head(decomp$solo_mujeres, 12))
  cat("\nMost frequent chapters in men-only pairs:\n")
  print(head(decomp$solo_hombres, 12))

  fwrite(decomp$solo_mujeres, file.path(out_dir, sprintf("decomp_solo_mujeres_%s.csv", ab_focus)))
  fwrite(decomp$solo_hombres, file.path(out_dir, sprintf("decomp_solo_hombres_%s.csv", ab_focus)))
}
