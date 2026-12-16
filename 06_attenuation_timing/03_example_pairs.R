#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Example pairs for each attenuation-persistence pattern by age stratum (Supplementary Table S16; Data 2).
# Usage: Rscript 06_attenuation_timing/03_example_pairs.R

library(data.table)

SIG_FILTER <- quote(lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10)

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
catname <- c("Infectious","Neoplasms","Blood/Immune","Endocrine/Metabolic","Mental","Nervous",
             "Eye","Ear","Circulatory","Respiratory","Digestive","Skin","Musculoskeletal",
             "Genitourinary","Pregnancy","Perinatal","Congenital","Symptoms","Injury")
names(catname) <- unique(cate)
names(cate) <- code

windows_cumul <- c("0_1","0_2","0_3","0_4","0_5")
windows_cont  <- c("1_2","2_3","3_4","4_5")
window_num_cumul <- setNames(1:5, windows_cumul)

ref <- fread("age_range_comorbidities/biological_clock_REFERENCE.csv")
x_mid_ref <- median(ref$med_slope)
y_mid_ref <- median(ref$pct_persist)

quadrant_cats <- list(
  "Purely episodic"     = ref[med_slope <= x_mid_ref & pct_persist < y_mid_ref, catA],
  "Chronic stable"      = ref[med_slope >  x_mid_ref & pct_persist < y_mid_ref, catA],
  "Chronic progressive" = ref[med_slope >  x_mid_ref & pct_persist >= y_mid_ref, catA],
  "Biphasic"            = ref[med_slope <= x_mid_ref & pct_persist >= y_mid_ref, catA]
)
cat("Categories by position relative to the reference:\n")
print(quadrant_cats)

cat("\nReading all_rr_shrunk_by_age.rds...\n")
all_rr <- readRDS("results_by_age_rr/all_rr_shrunk_by_age.rds")
cat(sprintf("  OK (%d rows)\n", nrow(all_rr)))

age_levels <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")
pop_sel <- "total"

all_examples <- list()

for (ab in age_levels) {
  cat(sprintf("\n=== Stratum %s ===\n", ab))

  sub_cumul <- all_rr[age_band == ab & population == pop_sel & window %in% windows_cumul &
                         eval(SIG_FILTER),
                       .(disease_a, disease_b, window, RR_shrunk, SE_RR_shrunk)]
  if (nrow(sub_cumul) == 0) { cat("  No data.\n"); next }
  sub_cumul[, window_num := window_num_cumul[window]]
  sub_cumul[, pair := paste(disease_a, disease_b, sep = "_")]
  sub_cumul[, catA := catname[cate[disease_a]]]

  pairs_per_window <- sub_cumul[, .N, by = pair]
  persistent_pairs <- pairs_per_window[N == 5, pair]
  rr_traj <- sub_cumul[pair %in% persistent_pairs]

  slopes <- rr_traj[, {
    x <- window_num; y <- RR_shrunk; se <- SE_RR_shrunk
    if (any(is.na(se)) || any(se <= 0) || length(x) < 3) {
      list(slope = NA_real_, slope_p = NA_real_)
    } else {
      fit <- lm(y ~ x, weights = 1 / se^2)
      co <- summary(fit)$coefficients
      list(slope = unname(co["x", "Estimate"]), slope_p = unname(co["x", "Pr(>|t|)"]))
    }
  }, by = .(pair, catA)]
  slopes <- slopes[!is.na(slope)]
  slopes[, slope_fdr := p.adjust(slope_p, method = "BH")]

  rr_01 <- sub_cumul[window == "0_1", .(pair, RR_01 = RR_shrunk)]

  sub_cont <- all_rr[age_band == ab & population == pop_sel & window %in% windows_cont &
                        !is.na(RR_shrunk) & is.finite(log(RR_shrunk)),
                      .(disease_a, disease_b, window, RR_shrunk, lfsr, CI_low_RR_shrunk, cases_event)]
  if (nrow(sub_cont) == 0) { cat("  No conditional data.\n"); next }
  sub_cont[, sig := lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10]
  sub_cont[, pair := paste(disease_a, disease_b, sep = "_")]
  sub_cont[, catA := catname[cate[disease_a]]]

  p4 <- sub_cont[, .(n_w = uniqueN(window)), by = pair][n_w == 4, pair]
  cw <- dcast(sub_cont[pair %in% p4, .(pair, catA, window, sig, RR_shrunk)],
              pair + catA ~ window, value.var = c("sig", "RR_shrunk"))
  cw[, pattern := fcase(
    (sig_1_2 == TRUE | sig_2_3 == TRUE) & (sig_3_4 == FALSE & sig_4_5 == FALSE), "Early only",
    (sig_1_2 == TRUE | sig_2_3 == TRUE) & (sig_3_4 == TRUE | sig_4_5 == TRUE), "Persistent conditional risk",
    (sig_1_2 == FALSE & sig_2_3 == FALSE) & (sig_3_4 == TRUE | sig_4_5 == TRUE), "Late emerging risk",
    rep(TRUE, .N), "Not significant"
  )]

  episodic_best <- slopes[catA %in% quadrant_cats[["Purely episodic"]] & slope < 0 & slope_fdr < 0.05,
                           .(pair, catA, slope)
                          ][rr_01, on = "pair", nomatch = 0
                          ][cw[pattern == "Not significant", .(pair)], on = "pair", nomatch = 0
                          ][order(-RR_01)][1:min(5, .N)]

  stable_best <- cw[catA %in% quadrant_cats[["Chronic stable"]] & pattern == "Persistent conditional risk" &
                       sig_1_2 == TRUE & sig_2_3 == TRUE & sig_3_4 == TRUE & sig_4_5 == TRUE,
                     .(pair, catA, RR_1_2 = RR_shrunk_1_2, RR_4_5 = RR_shrunk_4_5,
                       ratio = RR_shrunk_4_5 / RR_shrunk_1_2)
                    ][slopes[slope_fdr >= 0.05, .(pair, slope)], on = "pair", nomatch = 0
                    ][order(-ratio)][1:min(5, .N)]

  progressive_best <- cw[catA %in% quadrant_cats[["Chronic progressive"]] &
                            sig_1_2 == TRUE & sig_2_3 == TRUE & sig_3_4 == TRUE & sig_4_5 == TRUE,
                          .(pair, catA, RR_1_2 = RR_shrunk_1_2, RR_4_5 = RR_shrunk_4_5,
                            ratio = RR_shrunk_4_5 / RR_shrunk_1_2)
                         ][slopes[slope_fdr < 0.05 & slope < 0, .(pair, slope)], on = "pair", nomatch = 0
                         ][order(-ratio)][1:min(5, .N)]

  biphasic_best <- cw[catA %in% quadrant_cats[["Biphasic"]] & sig_1_2 == FALSE & sig_2_3 == FALSE &
                         sig_4_5 == TRUE & !is.na(RR_shrunk_1_2) & RR_shrunk_1_2 > 0,
                       .(pair, catA, RR_1_2 = RR_shrunk_1_2, RR_4_5 = RR_shrunk_4_5,
                         ratio = RR_shrunk_4_5 / RR_shrunk_1_2)
                      ][order(-ratio)][1:min(5, .N)]

  cat(sprintf("  Episodic: %d | Stable: %d | Progressive: %d | Biphasic: %d\n",
              nrow(episodic_best), nrow(stable_best), nrow(progressive_best), nrow(biphasic_best)))

  episodic_best[, `:=`(quadrant = "Purely episodic", age_band = ab)]
  stable_best[, `:=`(quadrant = "Chronic stable", age_band = ab)]
  progressive_best[, `:=`(quadrant = "Chronic progressive", age_band = ab)]
  biphasic_best[, `:=`(quadrant = "Biphasic", age_band = ab)]

  all_examples[[ab]] <- rbindlist(list(episodic_best, stable_best, progressive_best, biphasic_best), fill = TRUE)
}

examples_dt <- rbindlist(all_examples, fill = TRUE)
examples_dt[, c("disease_a", "disease_b") := tstrsplit(pair, "_", fixed = TRUE)]

icd_labels <- fread("icd10_3char_labels.csv")
examples_dt <- merge(examples_dt, icd_labels[, .(code, description)], by.x = "disease_a", by.y = "code", all.x = TRUE)
setnames(examples_dt, "description", "desc_a")
examples_dt <- merge(examples_dt, icd_labels[, .(code, description)], by.x = "disease_b", by.y = "code", all.x = TRUE)
setnames(examples_dt, "description", "desc_b")

cat("\n=== Examples, all strata ===\n")
print(examples_dt[order(age_band, quadrant), .(age_band, quadrant, disease_a, desc_a, disease_b, desc_b, catA)])

fwrite(examples_dt, "age_range_comorbidities/biological_clock_examples_by_age.csv")
cat("\nSaved: age_range_comorbidities/biological_clock_examples_by_age.csv\n")
