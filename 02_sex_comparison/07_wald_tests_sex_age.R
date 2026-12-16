#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Detection versus difference: Jaccard index in the common universe (>= 10 events in both groups) and
# Wald test of the difference in log RR between sexes and between age strata (Supplementary Text S1).
# Usage: Rscript 02_sex_comparison/07_wald_tests_sex_age.R

suppressPackageStartupMessages(library(data.table))

OUT <- "age_manuscript_figures_tables/revision_checks"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
AGE_LEVELS <- c("0-10","10-20","20-30","30-40","40-50","50-60","60-70","70-80","80-90","90+")
MIN_EV <- 10

cat("Loading all_rr_shrunk_by_age.rds ...\n")
all <- readRDS("results_by_age_rr/all_rr_shrunk_by_age.rds")
all <- all[window == "0_5", .(disease_a, disease_b, age_band, population,
                              log_RR, SE_RR, lfsr, CI_low_RR_shrunk, cases_event)]
gc()
all[, sig := !is.na(lfsr) & lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= MIN_EV]
all[, ok  := is.finite(log_RR) & is.finite(SE_RR) & SE_RR > 0]
cat(sprintf("Rows (0-5 window): %d\n", nrow(all)))

compare_groups <- function(d1, d2, label1, label2) {
  k <- c("disease_a", "disease_b")
  m <- merge(d1[, c(k, "log_RR", "SE_RR", "sig", "ok", "cases_event"), with = FALSE],
             d2[, c(k, "log_RR", "SE_RR", "sig", "ok", "cases_event"), with = FALSE],
             by = k, all = TRUE, suffixes = c("_1", "_2"))
  for (v in c("sig_1", "sig_2", "ok_1", "ok_2")) m[is.na(get(v)), (v) := FALSE]
  m <- m[sig_1 | sig_2]
  m[, class := fcase(sig_1 & sig_2, "both", sig_1, "only_1", default = "only_2")]
  m[, evaluable := ok_1 & ok_2]
  m[evaluable == TRUE, `:=`(z = (log_RR_1 - log_RR_2) / sqrt(SE_RR_1^2 + SE_RR_2^2))]
  m[evaluable == TRUE, p := 2 * pnorm(-abs(z))]
  m[evaluable == TRUE, fdr := p.adjust(p, "BH")]
  m[, differs := evaluable & !is.na(fdr) & fdr < 0.05 &
       ((class == "only_1" & z > 0) | (class == "only_2" & z < 0) | class == "both")]
  m[, common := !is.na(cases_event_1) & !is.na(cases_event_2) &
       cases_event_1 >= MIN_EV & cases_event_2 >= MIN_EV]

  excl <- m[class != "both"]
  data.table(
    group_1 = label1, group_2 = label2,
    n_both = m[class == "both", .N], n_only_1 = m[class == "only_1", .N], n_only_2 = m[class == "only_2", .N],
    jaccard_original = m[class == "both", .N] / nrow(m),
    jaccard_common_universe = m[common == TRUE & class == "both", .N] / max(1, m[common == TRUE, .N]),
    n_common_universe = m[common == TRUE, .N],
    pct_exclusive_evaluable = round(100 * mean(excl$evaluable), 1),
    pct_exclusive_differ = round(100 * excl[evaluable == TRUE, mean(differs)], 1),
    pct_exclusive_differ_common = round(100 * excl[evaluable == TRUE & common == TRUE, mean(differs)], 1),
    pct_shared_differ = round(100 * m[class == "both" & evaluable == TRUE, mean(differs)], 1)
  )[, `:=`(m = list(m))]
}

cat("\n=== SEX: women vs men within each age band ===\n")
sex_res <- rbindlist(lapply(AGE_LEVELS, function(ab) {
  r <- compare_groups(all[age_band == ab & population == "mujeres"],
                      all[age_band == ab & population == "hombres"], "Women", "Men")
  fwrite(r$m[[1]][class != "both"],
         file.path(OUT, sprintf("sex_exclusive_pairs_interaction_%s.csv.gz", gsub("[+]", "plus", ab))),
         compress = "gzip")
  r[, m := NULL][, age_band := ab]
}))
setcolorder(sex_res, "age_band")
print(sex_res)
fwrite(sex_res, file.path(OUT, "sex_interaction_by_age.csv"))

cat("\n=== AGE: combined population, between age bands ===\n")
band_pairs <- c(lapply(1:9, function(i) AGE_LEVELS[c(i, i + 1)]), list(c("30-40", "70-80")))
age_res <- rbindlist(lapply(band_pairs, function(bp) {
  r <- compare_groups(all[age_band == bp[1] & population == "total"],
                      all[age_band == bp[2] & population == "total"], bp[1], bp[2])
  if (identical(bp, c("30-40", "70-80")))
    fwrite(r$m[[1]], file.path(OUT, "age_interaction_pairs_30-40_vs_70-80.csv.gz"), compress = "gzip")
  r[, m := NULL]
}))
print(age_res)
fwrite(age_res, file.path(OUT, "age_interaction_by_band_pair.csv"))

cat("\nReading guide:\n",
    "- pct_exclusive_differ: % of pairs significant in only one group whose log RR is\n",
    "  significantly larger (FDR < 0.05) in that group. High = presence/absence reflects a\n",
    "  real difference; low = mostly detectability.\n",
    "- jaccard_common_universe close to jaccard_original = network-size/power differences\n",
    "  do not drive the similarity trajectory.\n")
