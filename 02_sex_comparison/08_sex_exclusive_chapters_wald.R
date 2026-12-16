#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Chapter composition of sex-exclusive pairs whose RR is significantly larger in that sex
# (Wald test, FDR < 0.05; Supplementary Text S1).
# Usage: Rscript 02_sex_comparison/08_sex_exclusive_chapters_wald.R

suppressPackageStartupMessages(library(data.table))

DIR <- "age_manuscript_figures_tables/revision_checks"
BANDS <- c("20-30", "60-70")
labels <- fread("icd10_3char_labels.csv")[, .(code, chapter_short)]

in_range <- function(code, from, to) {
  l <- substr(code, 1, 1); n <- suppressWarnings(as.integer(substr(code, 2, 3)))
  l == substr(from, 1, 1) & !is.na(n) & n >= as.integer(substr(from, 2, 3)) & n <= as.integer(substr(to, 2, 3))
}
sex_specific <- function(code) {
  in_range(code, "N40", "N53") | in_range(code, "C60", "C63") |
    in_range(code, "N70", "N98") | in_range(code, "C51", "C58") | in_range(code, "O00", "O99")
}

res <- rbindlist(lapply(BANDS, function(ab) {
  f <- file.path(DIR, sprintf("sex_exclusive_pairs_interaction_%s.csv.gz", ab))
  d <- fread(f)
  d <- d[!sex_specific(disease_a) & !sex_specific(disease_b)]
  d[, sex := fifelse(class == "only_1", "Women", "Men")]
  d[, differs := as.logical(differs)]
  long <- rbind(d[, .(sex, differs, role = "preceding", code = disease_a)],
                d[, .(sex, differs, role = "subsequent", code = disease_b)])
  long <- merge(long, labels, by = "code", all.x = TRUE)
  tab_all <- long[, .(n_all = .N), by = .(sex, role, chapter_short)]
  tab_all[, pct_all := round(100 * n_all / sum(n_all), 1), by = .(sex, role)]
  tab_dif <- long[differs == TRUE, .(n_differ = .N), by = .(sex, role, chapter_short)]
  tab_dif[, pct_differ := round(100 * n_differ / sum(n_differ), 1), by = .(sex, role)]
  out <- merge(tab_all, tab_dif, by = c("sex", "role", "chapter_short"), all = TRUE)
  out[is.na(n_differ), `:=`(n_differ = 0L, pct_differ = 0)]
  out[, age_band := ab]
  cat(sprintf("\n%s: exclusive pairs (no sex-specific codes): Women %d (%d differ), Men %d (%d differ)\n", ab,
              d[sex == "Women", .N], d[sex == "Women" & differs == TRUE, .N],
              d[sex == "Men", .N],   d[sex == "Men" & differs == TRUE, .N]))
  out
}))
setcolorder(res, c("age_band", "sex", "role", "chapter_short"))
setorder(res, age_band, sex, role, -pct_all)
fwrite(res, file.path(DIR, "sex_exclusive_chapters_all_vs_differ.csv"))

cat("\n=== Top 6 chapters per group: all exclusive pairs vs pairs that differ significantly ===\n")
for (ab in BANDS) for (s in c("Men", "Women")) for (r in c("preceding", "subsequent")) {
  x <- res[age_band == ab & sex == s & role == r]
  cat(sprintf("\n-- %s | %s | %s --\n", ab, s, r))
  print(head(x[order(-pct_all), .(chapter_short, pct_all, pct_differ, n_differ)], 6))
  cat("  top by pct_differ:\n")
  print(head(x[order(-pct_differ), .(chapter_short, pct_differ, n_differ, pct_all)], 4))
}
