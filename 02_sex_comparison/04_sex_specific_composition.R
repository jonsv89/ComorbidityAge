#### This code has been developed by Jon Sanchez-Valle at BSC ####
# ICD-10 chapter and diagnosis composition of the pairs significant in only one sex,
# by temporal role (preceding / subsequent), at 20-29 and 60-69 years (Figure 1c-d).
# Usage: Rscript 02_sex_comparison/04_sex_specific_composition.R

library(data.table)

out_dir <- "./age_range_comorbidities/"

if (!exists("icd_labels")) icd_labels <- fread("icd10_3char_labels.csv")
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
if (!exists("sig_no_sexspecific")) {
  female_only_blocks <- c(sprintf("C5%d", 1:8), sprintf("N7%d", 0:9),
                           sprintf("N8%d", 0:9), sprintf("N9%d", 0:8),
                           sprintf("O%02d", 0:99))
  male_only_blocks <- c(sprintf("C6%d", 0:3), sprintf("N4%d", 0:9), sprintf("N5%d", 0:3))
  sex_exclusive_codes <- unique(c(female_only_blocks, male_only_blocks))
  sig_no_sexspecific <- sig[!(disease_a %in% sex_exclusive_codes) &
                               !(disease_b %in% sex_exclusive_codes)]
}

to_pairs_dt <- function(pairs_vec) {
  if (length(pairs_vec) == 0) return(data.table(disease_a = character(), disease_b = character()))
  dt_pairs <- data.table(pair = pairs_vec)
  dt_pairs[, c("disease_a", "disease_b") := tstrsplit(pair, "->", fixed = TRUE)]
  dt_pairs
}

summarize_role <- function(pairs_dt, role_col, icd_labels, top_n) {
  if (nrow(pairs_dt) == 0) {
    empty <- data.table(code = character(), description = character(), N = integer(), pct = numeric())
    return(list(top_diseases = empty, top_chapters = data.table(chapter_short = character(), N = integer(), pct = numeric())))
  }
  codes_tab <- pairs_dt[, .N, by = c(role_col)]
  setnames(codes_tab, role_col, "code")
  codes_tab <- merge(codes_tab, icd_labels[, .(code, description, chapter_short)], by = "code", all.x = TRUE)
  codes_tab[, pct := round(100 * N / nrow(pairs_dt), 1)]
  setorder(codes_tab, -N)

  chap_tab <- codes_tab[, .(N = sum(N)), by = chapter_short]
  chap_tab[, pct := round(100 * N / nrow(pairs_dt), 1)]
  setorder(chap_tab, -N)

  list(top_diseases = head(codes_tab[, .(code, description, N, pct)], top_n),
       top_chapters = head(chap_tab, top_n))
}

decompose_divergence_detailed <- function(dt, ab, window_sel, min_cases, icd_labels, top_n = 15) {
  edges_w <- get_edge_set(dt, ab, "mujeres", window_sel, min_cases)
  edges_m <- get_edge_set(dt, ab, "hombres", window_sel, min_cases)

  pairs_w <- to_pairs_dt(setdiff(edges_w, edges_m))
  pairs_m <- to_pairs_dt(setdiff(edges_m, edges_w))

  list(
    mujeres_generadoras  = summarize_role(pairs_w, "disease_a", icd_labels, top_n),
    mujeres_consecuencia = summarize_role(pairs_w, "disease_b", icd_labels, top_n),
    hombres_generadoras  = summarize_role(pairs_m, "disease_a", icd_labels, top_n),
    hombres_consecuencia = summarize_role(pairs_m, "disease_b", icd_labels, top_n)
  )
}

for (ab_focus in c("20-30", "60-70")) {
  cat(sprintf("\n\n################ Stratum %s ################\n", ab_focus))
  detail <- decompose_divergence_detailed(sig_no_sexspecific, ab_focus, window_sel, min_cases,
                                           icd_labels, top_n = 15)

  cat("\n--- WOMEN: preceding diagnoses (disease_a) ---\n")
  cat("Chapters:\n"); print(detail$mujeres_generadoras$top_chapters)
  cat("Diagnoses:\n"); print(detail$mujeres_generadoras$top_diseases)

  cat("\n--- WOMEN: subsequent diagnoses (disease_b) ---\n")
  cat("Chapters:\n"); print(detail$mujeres_consecuencia$top_chapters)
  cat("Diagnoses:\n"); print(detail$mujeres_consecuencia$top_diseases)

  cat("\n--- MEN: preceding diagnoses (disease_a) ---\n")
  cat("Chapters:\n"); print(detail$hombres_generadoras$top_chapters)
  cat("Diagnoses:\n"); print(detail$hombres_generadoras$top_diseases)

  cat("\n--- MEN: subsequent diagnoses (disease_b) ---\n")
  cat("Chapters:\n"); print(detail$hombres_consecuencia$top_chapters)
  cat("Diagnoses:\n"); print(detail$hombres_consecuencia$top_diseases)

  for (nm in names(detail)) {
    fwrite(detail[[nm]]$top_diseases, file.path(out_dir, sprintf("detail_%s_%s_diseases.csv", ab_focus, nm)))
    fwrite(detail[[nm]]$top_chapters, file.path(out_dir, sprintf("detail_%s_%s_chapters.csv", ab_focus, nm)))
  }
}
