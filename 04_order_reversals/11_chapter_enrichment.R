#### This code has been developed by Jon Sanchez-Valle at BSC ####
# ICD-10 chapter enrichment among validated reversals (one-sided binomial test, BH correction)
# and dominance of single diagnoses.
# Usage: Rscript 04_order_reversals/11_chapter_enrichment.R

suppressPackageStartupMessages(library(data.table))

SIG_FILTER <- quote(lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10)
icd_labels <- fread("icd10_3char_labels.csv")
sig <- readRDS("results_by_age_rr/significant_rr_by_age.rds")

val10 <- fread("age_manuscript_figures_tables/power_check_directional_reversal_v2.csv")
val10[, cambio_dir := dir_en_bwd - dir_en_fwd]
val10_sig <- val10[fdr < 0.05]

val20 <- fread("age_manuscript_figures_tables/power_check_reversal_mincases20.csv")
val20_sig <- val20[fdr < 0.05]

cat(sprintf("Validated >=10: %d | Validated >=20: %d\n", nrow(val10_sig), nrow(val20_sig)))

ejemplos <- list(c("H93","S02"), c("C73","E89"), c("F33","G44"))
cat("\n=== Examples cited in the text ===\n")
for (par in ejemplos) {
  en_10 <- val10[(disease_x==par[1] & disease_y==par[2]) | (disease_x==par[2] & disease_y==par[1])]
  en_20 <- val20[(disease_x==par[1] & disease_y==par[2]) | (disease_x==par[2] & disease_y==par[1])]
  cat(sprintf("\n%s <-> %s:\n", par[1], par[2]))
  if (nrow(en_10) > 0) {
    cat(sprintf("  >=10: z=%.2f, fdr=%.4f -- %s\n", en_10$z[1], en_10$fdr[1], if(en_10$fdr[1]<0.05) "SOBREVIVE" else "no sobrevive"))
  } else cat("  >=10: not in the tested set\n")
  if (nrow(en_20) > 0) {
    cat(sprintf("  >=20: z=%.2f, fdr=%.4f -- %s\n", en_20$z[1], en_20$fdr[1], if(en_20$fdr[1]<0.05) "SOBREVIVE" else "no sobrevive"))
  } else cat("  >=20: not in the tested set\n")
}

calcular_enriquecimiento <- function(pares_validados, etiqueta) {
  diagnosticos <- unique(c(pares_validados$disease_x, pares_validados$disease_y))
  cat(sprintf("\n--- Enrichment (%s): %d unique diagnoses in %d validated pairs ---\n",
              etiqueta, length(diagnosticos), nrow(pares_validados)))

  baseline_codes <- unique(c(sig[window=="0_5" & eval(SIG_FILTER), disease_a],
                              sig[window=="0_5" & eval(SIG_FILTER), disease_b]))
  baseline_chap <- icd_labels[code %in% baseline_codes, .N, by = chapter_short]
  baseline_chap[, pct_baseline := 100 * N / length(baseline_codes)]

  obs_chap <- icd_labels[code %in% diagnosticos, .N, by = chapter_short]
  setnames(obs_chap, "N", "N_obs")

  comp <- merge(baseline_chap[, .(chapter_short, N_baseline = N, pct_baseline)], obs_chap, by = "chapter_short", all.x = TRUE)
  comp[is.na(N_obs), N_obs := 0]
  comp[, pct_obs := 100 * N_obs / length(diagnosticos)]
  comp[, p_value := mapply(function(o, pb) {
    if (is.na(pb) || pb <= 0) return(NA_real_)
    binom.test(o, length(diagnosticos), p = pb/100, alternative = "greater")$p.value
  }, N_obs, pct_baseline)]
  comp[, fdr := p.adjust(p_value, method = "BH")]
  comp[, enrichment := round(pct_obs / pct_baseline, 2)]
  comp <- comp[N_baseline >= 3][order(fdr, -enrichment)]
  print(comp[, .(chapter_short, N_baseline, N_obs, pct_baseline=round(pct_baseline,1), pct_obs=round(pct_obs,1), enrichment, fdr=round(fdr,4))])
  comp
}

enr_10 <- calcular_enriquecimiento(val10_sig, ">=10 (n=84)")
enr_20 <- calcular_enriquecimiento(val20_sig, ">=20 (n=43)")

cat("\n=== (2) Dominance of single diagnoses, validated set >=10 ===\n")
todos_diag <- c(val10_sig$disease_x, val10_sig$disease_y)
tabla_diag <- sort(table(todos_diag), decreasing = TRUE)
print(head(tabla_diag, 10))
cat(sprintf("Maximum occurrences: %d (of %d diagnosis slots)\n", max(tabla_diag), length(todos_diag)))

fwrite(enr_10, "age_manuscript_figures_tables/AA_enrichment_validated_mincases10.csv")
fwrite(enr_20, "age_manuscript_figures_tables/AA_enrichment_validated_mincases20.csv")
cat("\nSaved: AA_enrichment_validated_mincases10.csv, AA_enrichment_validated_mincases20.csv\n")
