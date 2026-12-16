#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Age-specific intermediate diagnoses compared with the pooled analysis and between 30-39 and 70-79 years
# (Supplementary Tables S25-S26; Data 8; Figure 5).
# Usage: Rscript 08_intermediate_diagnoses/07_compare_ages_and_pooled.R

library(data.table)

IN_DIR  <- "age_manuscript_figures_tables/mediation_full_byage"
OUT_DIR <- "age_manuscript_figures_tables/mediation_full_byage_ge1.5"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
FDR_THRESHOLD <- 0.05
MIN_ENRICH    <- 1.5
EXTREME_BANDS <- c("30-40", "70-80")
MIN_TRIADS_FOR_DOMINANCE <- 3

code <- c(paste0("A0",0:9), paste0("A",10:99),
          paste0("B0",0:9), paste0("B",10:99),
          paste0("C0",0:9), paste0("C",10:99),
          paste0("D0",0:9), paste0("D",10:48), paste0("D",50:89),
          paste0("E0",0:9), paste0("E",10:99),
          paste0("F0",0:9), paste0("F",10:99),
          paste0("G0",0:9), paste0("G",10:99),
          paste0("H0",0:9), paste0("H",10:59), paste0("H",60:95),
          paste0("I0",0:9), paste0("I",10:99),
          paste0("J0",0:9), paste0("J",10:99),
          paste0("K0",0:9), paste0("K",10:93),
          paste0("L0",0:9), paste0("L",10:99),
          paste0("M0",0:9), paste0("M",10:99),
          paste0("N0",0:9), paste0("N",10:99),
          paste0("O0",0:9), paste0("O",10:99),
          paste0("P0",0:9), paste0("P",10:96),
          paste0("Q0",0:9), paste0("Q",10:99),
          paste0("R0",0:9), paste0("R",10:99),
          paste0("S0",0:9), paste0("S",10:99),
          paste0("T0",0:9), paste0("T",10:98))
cate <- c(rep("I",200), rep("II",149), rep("III",40),
          rep("IV",100), rep("V",100), rep("VI",100),
          rep("VII",60), rep("VIII",36), rep("IX",100),
          rep("X",100), rep("XI",94), rep("XII",100),
          rep("XIII",100), rep("XIV",100), rep("XV",100),
          rep("XVI",97), rep("XVII",100), rep("XVIII",100),
          rep("XIX",199))
catname <- c("Infectious","Neoplasms","Blood/Immune",
             "Endocrine/Metabolic","Mental","Nervous",
             "Eye","Ear","Circulatory","Respiratory",
             "Digestive","Skin","Musculoskeletal",
             "Genitourinary","Pregnancy","Perinatal",
             "Congenital","Symptoms","Injury")
names(catname) <- unique(cate)
names(cate)    <- code

get_category <- function(icd3) unname(catname[cate[icd3]])

cat("\n========== Option A ==========\n")
sig <- readRDS(file.path(IN_DIR, "significant_mediators_byage.rds"))
sig <- sig[fdr < FDR_THRESHOLD & specific_enrichment >= MIN_ENRICH]
cat("Triplets with fdr<0.05 and enrichment >=", MIN_ENRICH, ":", nrow(sig), "\n")
print(sig[, .(n_mediators = .N, n_A = uniqueN(A), n_B = uniqueN(B), n_D = uniqueN(D),
              n_AB_with_mediator = uniqueN(paste(A, B))), by = age_band][order(age_band)])
fwrite(sig[, .(n_mediators = .N, n_AB_with_mediator = uniqueN(paste(A, B)),
               n_D = uniqueN(D)), by = age_band][order(age_band)],
       file.path(OUT_DIR, "summary_by_age_band_ge1.5.csv"))
setorder(sig, A, B, age_band, fdr, -specific_enrichment)
sig[, rank_in_group := seq_len(.N), by = .(A, B, age_band)]
top3_mediators <- sig[rank_in_group <= 3]
cat("Rows in top3_mediators:", nrow(top3_mediators), "\n")
cat("(A, B, age_band) combinations with at least one intermediate diagnosis:",
    uniqueN(sig, by = c("A","B","age_band")), "\n")

fwrite(top3_mediators, file.path(OUT_DIR, "top3_mediators_by_AB_ageband.csv"))

top1_mediators <- sig[rank_in_group == 1]
fwrite(top1_mediators, file.path(OUT_DIR, "top1_mediator_by_AB_ageband.csv"))
cat("Saved: top3_mediators_by_AB_ageband.csv / top1_mediator_by_AB_ageband.csv\n")

cat("\n========== Option B ==========\n")
POOLED_SIG_FILE <- "age_manuscript_figures_tables/mediation_all/mediation_significant_triplets.csv"

if (file.exists(POOLED_SIG_FILE)) {
  pooled <- fread(POOLED_SIG_FILE)
  cat("Pooled file read:", nrow(pooled), "rows. Columns:",
      paste(names(pooled), collapse = ", "), "\n")

  if (all(c("A","D","B") %in% names(pooled))) {
    pooled_keys <- unique(pooled[, .(A, D, B)])
    pooled_keys[, in_pooled := TRUE]

    sig_vs_pooled <- merge(sig, pooled_keys, by = c("A","D","B"), all.x = TRUE)
    sig_vs_pooled[is.na(in_pooled), in_pooled := FALSE]

    summary_pooled <- sig_vs_pooled[, .(
      n_significant = .N,
      n_replicates_pooled = sum(in_pooled),
      n_new_age_specific  = sum(!in_pooled)
    ), by = age_band][order(age_band)]

    cat("\n=== Also in pooled vs new, by age stratum ===\n")
    print(summary_pooled)
    fwrite(summary_pooled, file.path(OUT_DIR, "pooled_vs_age_specific_summary.csv"))
    fwrite(sig_vs_pooled[in_pooled == FALSE],
           file.path(OUT_DIR, "new_age_specific_mediators.csv"))
    cat("Saved: pooled_vs_age_specific_summary.csv / new_age_specific_mediators.csv\n")
  } else {
    cat("WARNING: the pooled file has no A, D, B columns",
        "before running this block.\n")
  }
} else {
  cat("Pooled file not found in POOLED_SIG_FILE (", POOLED_SIG_FILE, ").",
      "Skipping option B: set the path above.\n")
}

cat("\n========== Option C ==========\n")
all_results <- readRDS(file.path(IN_DIR, "all_mediation_results_byage.rds"))
all_results <- all_results[age_band %in% EXTREME_BANDS]
cat("Rows after keeping the extreme strata:", nrow(all_results), "\n")

all_results[, status := ifelse(fdr < FDR_THRESHOLD & specific_enrichment >= MIN_ENRICH, "significant", "candidate_not_sig")]

young <- all_results[age_band == EXTREME_BANDS[1],
                      .(A, D, B, status_young = status, pct_young = pct_g1,
                        n_young = n_g1, fdr_young = fdr, enrich_young = specific_enrichment)]
old   <- all_results[age_band == EXTREME_BANDS[2],
                      .(A, D, B, status_old = status, pct_old = pct_g1,
                        n_old = n_g1, fdr_old = fdr, enrich_old = specific_enrichment)]
rm(all_results); gc()

cmp <- merge(young, old, by = c("A","D","B"), all = TRUE)
cmp[is.na(status_young), status_young := "not_candidate"]
cmp[is.na(status_old), status_old := "not_candidate"]
cat("(A,D,B) triplets compared:", nrow(cmp), "\n")

cmp[, change_type := fifelse(
  status_young == "significant" & status_old != "significant", "lost_significance_in_old",
  fifelse(status_old == "significant" & status_young != "significant", "gained_significance_in_old",
  fifelse(status_young == "significant" & status_old == "significant", "both_significant",
          "neither_significant")))]

cat("\n=== change_type ===\n")
print(cmp[, .N, by = change_type][order(-N)])

cat("\nResumen change_type (criterio fdr<0.05 & enriq>=1.5):\n"); print(cmp[, .N, by = change_type])
both <- cmp[change_type == "both_significant"]
both[, `:=`(x_young = round(pct_young * n_young), x_old = round(pct_old * n_old))]
both[, prop_test_p := mapply(function(xy, ny, xo, no) {
  tryCatch(prop.test(c(xy, xo), c(ny, no))$p.value, error = function(e) NA_real_)
}, x_young, n_young, x_old, n_old)]
both[, rel_change := (pct_old - pct_young) / pct_young]
both[, fdr_change := p.adjust(prop_test_p, method = "BH")]

cmp <- merge(cmp, both[, .(A, D, B, prop_test_p, fdr_change, rel_change)],
             by = c("A","D","B"), all.x = TRUE)

setorder(cmp, change_type, fdr_change, na.last = TRUE)
fwrite(cmp, file.path(OUT_DIR, "mediator_change_extremes_30-40_vs_70-80.csv"))
cat("Saved: mediator_change_extremes_30-40_vs_70-80.csv\n")

lost <- cmp[change_type == "lost_significance_in_old"][order(-enrich_young)]
gained <- cmp[change_type == "gained_significance_in_old"][order(-enrich_old)]
shifted <- both[fdr_change < FDR_THRESHOLD][order(fdr_change)]

fwrite(lost, file.path(OUT_DIR, "mediators_lost_by_old_age.csv"))
fwrite(gained, file.path(OUT_DIR, "mediators_gained_by_old_age.csv"))
fwrite(shifted, file.path(OUT_DIR, "mediators_shifted_magnitude.csv"))
cat("Saved: mediators_lost_by_old_age.csv / mediators_gained_by_old_age.csv / ",
    "mediators_shifted_magnitude.csv\n")
cat("  - lost_significance_in_old: significant at", EXTREME_BANDS[1],
    "and not at", EXTREME_BANDS[2], "\n")
cat("  - gained_significance_in_old: lo contrario\n")
cat("  - shifted_magnitude: significant in both strata but the enrichment",
    "changes significantly (fdr_change <", FDR_THRESHOLD, ")\n")

rm(young, old, both); gc()

cat("\n========== Option D ==========\n")
sig[, catA := get_category(A)]
sig[, catB := get_category(B)]
sig[, catD := get_category(D)]

dom <- sig[, .(
  n_sig_triads = .N,
  mean_enrich  = mean(specific_enrichment),
  mean_pct     = mean(pct_g1)
), by = .(catA, catB, catD, age_band)]

dom_filtered <- dom[n_sig_triads >= MIN_TRIADS_FOR_DOMINANCE]

setorder(dom_filtered, catA, catB, age_band, -n_sig_triads)
dom_dominant <- dom_filtered[, .SD[1], by = .(catA, catB, age_band)]
setnames(dom_dominant, "catD", "dominant_mediator_category")

fwrite(dom, file.path(OUT_DIR, "mediator_category_counts_all_bands.csv"))
fwrite(dom_dominant, file.path(OUT_DIR, "dominant_mediator_category_by_AB_ageband.csv"))
cat("Saved: mediator_category_counts_all_bands.csv / dominant_mediator_category_by_AB_ageband.csv\n")

setorder(dom_filtered, catA, catB, age_band, -mean_enrich)
dom_dominant_effect <- dom_filtered[, .SD[1], by = .(catA, catB, age_band)]
setnames(dom_dominant_effect, "catD", "dominant_cat_by_effect")

dom_compare <- merge(
  dom_dominant[, .(catA, catB, age_band,
                    dominant_cat_by_volume = dominant_mediator_category, n_sig_triads)],
  dom_dominant_effect[, .(catA, catB, age_band, dominant_cat_by_effect, mean_enrich)],
  by = c("catA", "catB", "age_band")
)
dom_compare[, rankings_agree := dominant_cat_by_volume == dominant_cat_by_effect]

cat("\n=== Volume vs effect: same dominant category? (all strata) ===\n")
print(dom_compare[, .N, by = rankings_agree])

fwrite(dom_compare, file.path(OUT_DIR, "dominant_category_volume_vs_effect.csv"))
cat("Saved: dominant_category_volume_vs_effect.csv\n")

dom_extremes <- dom_dominant[age_band %in% EXTREME_BANDS]
dom_wide <- dcast(dom_extremes, catA + catB ~ age_band,
                   value.var = "dominant_mediator_category")
setnames(dom_wide,
         old = EXTREME_BANDS,
         new = c("dominant_cat_young", "dominant_cat_old"))
dom_wide <- dom_wide[!is.na(dominant_cat_young) & !is.na(dominant_cat_old)]
dom_wide[, category_shifted := dominant_cat_young != dominant_cat_old]

cat("\n=== Pairs (category A -> category B) with a change in dominant category",
    "between", EXTREME_BANDS[1], "and", EXTREME_BANDS[2], "===\n")
print(dom_wide[category_shifted == TRUE])

fwrite(dom_wide, file.path(OUT_DIR, "dominant_category_shift_extremes.csv"))
cat("Saved: dominant_category_shift_extremes.csv\n")

dom_extremes_effect <- dom_dominant_effect[age_band %in% EXTREME_BANDS]
dom_wide_effect <- dcast(dom_extremes_effect, catA + catB ~ age_band,
                          value.var = "dominant_cat_by_effect")
setnames(dom_wide_effect,
         old = EXTREME_BANDS,
         new = c("dominant_cat_by_effect_young", "dominant_cat_by_effect_old"))
dom_wide_effect <- dom_wide_effect[!is.na(dominant_cat_by_effect_young) &
                                    !is.na(dominant_cat_by_effect_old)]
dom_wide_effect[, category_shifted_by_effect :=
                   dominant_cat_by_effect_young != dominant_cat_by_effect_old]

cat("\n=== (by effect) pairs that change dominant category between",
    EXTREME_BANDS[1], "and", EXTREME_BANDS[2], "? ===\n")
print(table(dom_wide_effect$category_shifted_by_effect))

cat("\n=== (by effect) distribution of the dominant category at",
    EXTREME_BANDS[2], "===\n")
print(dom_wide_effect[, .N, by = dominant_cat_by_effect_old][order(-N)])

cat("\n=== (by volume) distribution of the dominant category at",
    EXTREME_BANDS[2], "===\n")
print(dom_wide[, .N, by = dominant_cat_old][order(-N)])

fwrite(dom_wide_effect, file.path(OUT_DIR, "dominant_category_shift_extremes_by_effect.csv"))
cat("Saved: dominant_category_shift_extremes_by_effect.csv\n")

sig_in_dominant <- merge(
  sig, dom_dominant,
  by.x = c("catA","catB","catD","age_band"),
  by.y = c("catA","catB","dominant_mediator_category","age_band")
)
setorder(sig_in_dominant, catA, catB, age_band, -specific_enrichment)
best_example <- sig_in_dominant[, .SD[1], by = .(catA, catB, age_band)]

fwrite(best_example, file.path(OUT_DIR, "best_example_per_dominant_category.csv"))
cat("Saved: best_example_per_dominant_category.csv",
    "(example diagnosis for each dominant category, by volume)\n")

fwrite(dom_dominant_effect,
       file.path(OUT_DIR, "dominant_mediator_category_by_AB_ageband_by_effect.csv"))

sig_in_dominant_effect <- merge(
  sig, dom_dominant_effect,
  by.x = c("catA","catB","catD","age_band"),
  by.y = c("catA","catB","dominant_cat_by_effect","age_band")
)
setorder(sig_in_dominant_effect, catA, catB, age_band, -specific_enrichment)
best_example_effect <- sig_in_dominant_effect[, .SD[1], by = .(catA, catB, age_band)]

fwrite(best_example_effect,
       file.path(OUT_DIR, "best_example_per_dominant_category_by_effect.csv"))
cat("Saved: dominant_mediator_category_by_AB_ageband_by_effect.csv /",
    "best_example_per_dominant_category_by_effect.csv\n")

cat("\n========== TERMINADO ==========\n")
cat("Saved in:", OUT_DIR, "\n")
