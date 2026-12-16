#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Persistence and sex within each age stratum: logistic models with and without sex, adjusted for exposed
# sample size and background incidence, and residual persistence by sex (Supplementary Figure S7c).
# Usage: Rscript 06_attenuation_timing/07_persistence_sex_adjusted.R

suppressPackageStartupMessages({library(data.table)})

SIG_FILTER <- quote(lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10)
AGE_LEVELS <- c("0-10","10-20","20-30","30-40","40-50",
                "50-60","60-70","70-80","80-90","90+")
windows_cont <- c("1_2","2_3","3_4","4_5")

cat("Reading all_rr_shrunk_by_age.rds...\n")
all_rr <- readRDS("results_by_age_rr/all_rr_shrunk_by_age.rds")
cat(sprintf("  OK (%d rows)\n", nrow(all_rr)))

resultados <- list()

for (ab in AGE_LEVELS) {
  cat(sprintf("\n########## Stratum %s ##########\n", ab))

  pair_sex_list <- list()
  for (pop in c("mujeres", "hombres")) {
    sub_cont <- all_rr[age_band == ab & population == pop & window %in% windows_cont &
                          !is.na(RR_shrunk) & is.finite(log(RR_shrunk)),
                        .(disease_a, disease_b, window, lfsr, CI_low_RR_shrunk, cases_event)]
    if (nrow(sub_cont) == 0) next
    sub_cont[, sig := lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10]
    sub_cont[, pair := paste(disease_a, disease_b, sep = "_")]

    p4 <- sub_cont[, .(n_w = uniqueN(window)), by = pair][n_w == 4, pair]
    cw <- dcast(sub_cont[pair %in% p4, .(pair, window, sig)], pair ~ window, value.var = "sig")
    setnames(cw, windows_cont, paste0("sig_", windows_cont))
    cw[, is_persistent := as.integer(
      (sig_1_2 == TRUE | sig_2_3 == TRUE) & (sig_3_4 == TRUE | sig_4_5 == TRUE)
    )]

    sub_05 <- all_rr[age_band == ab & population == pop & window == "0_5" & eval(SIG_FILTER),
                      .(disease_a, disease_b, cases_event, ctrl_events)]
    sub_05[, pair := paste(disease_a, disease_b, sep = "_")]

    cw <- merge(cw, sub_05[, .(pair, cases_event, ctrl_events)], by = "pair")
    cw[, sex := pop]
    pair_sex_list[[pop]] <- cw
  }

  if (length(pair_sex_list) < 2) { cat("  Not enough data for both sexes, skipped.\n"); next }
  pair_level <- rbindlist(pair_sex_list)
  pair_level <- pair_level[cases_event > 0 & ctrl_events > 0]
  pair_level[, log_exposed_n := log(cases_event)]
  pair_level[, log_incidence_proxy := log(ctrl_events)]
  pair_level[, sex := factor(sex, levels = c("hombres", "mujeres"))]

  cat(sprintf("  Rows at pair x sex level: %d\n", nrow(pair_level)))

  g_reduced <- tryCatch(glm(is_persistent ~ log_exposed_n + log_incidence_proxy, data = pair_level, family = binomial),
                         error = function(e) NULL)
  g_full <- tryCatch(glm(is_persistent ~ sex + log_exposed_n + log_incidence_proxy, data = pair_level, family = binomial),
                      error = function(e) NULL)
  if (is.null(g_reduced) || is.null(g_full)) { cat("  Model fit failed, skipped.\n"); next }

  lrt <- anova(g_reduced, g_full, test = "Chisq")
  pct_reduccion <- 100 * (deviance(g_reduced) - deviance(g_full)) / g_reduced$null.deviance

  cat(sprintf("  LRT sex: Chisq=%.2f, df=%d, p=%s\n", lrt$Deviance[2], lrt$Df[2], format.pval(lrt[["Pr(>Chi)"]][2], digits = 3)))
  cat(sprintf("  Deviance reduction by sex, %% of null deviance: %.3f%%\n", pct_reduccion))

  pair_level[, predicted_prob := predict(g_reduced, newdata = pair_level, type = "response")]
  sex_adjusted <- pair_level[, .(n_pairs = .N, observed_pct = mean(is_persistent) * 100,
                                   expected_pct = mean(predicted_prob) * 100), by = sex]
  sex_adjusted[, residual_pct := observed_pct - expected_pct]
  sex_adjusted[, se_pct := sqrt(expected_pct/100 * (1 - expected_pct/100) / n_pairs) * 100]
  sex_adjusted[, z := residual_pct / se_pct]
  sex_adjusted[, p := 2 * pnorm(-abs(z))]
  print(sex_adjusted)

  crudo <- pair_level[, .(pct_persist_crudo = mean(is_persistent) * 100, n = .N), by = sex]
  cat("  Unadjusted (reference):\n")
  print(crudo)

  resultados[[ab]] <- list(lrt_p = lrt[["Pr(>Chi)"]][2], pct_reduccion = pct_reduccion,
                            sex_adjusted = sex_adjusted, crudo = crudo)
}

resumen <- rbindlist(lapply(names(resultados), function(ab) {
  r <- resultados[[ab]]
  data.table(age_band = ab, lrt_p_sexo = r$lrt_p, pct_reduccion_devianza = r$pct_reduccion,
             pct_persist_mujeres_crudo = r$crudo[sex == "mujeres", pct_persist_crudo],
             pct_persist_hombres_crudo = r$crudo[sex == "hombres", pct_persist_crudo],
             residual_mujeres = r$sex_adjusted[sex == "mujeres", residual_pct],
             residual_hombres = r$sex_adjusted[sex == "hombres", residual_pct])
}))
setorder(resumen, age_band)
cat("\n\n=== Sex as a predictor of persistence after adjustment, by stratum ===\n")
print(resumen)

fwrite(resumen, "age_range_comorbidities/confounder_diagnostic_sex_by_age_summary.csv")
saveRDS(resultados, "age_range_comorbidities/confounder_diagnostic_sex_by_age_full.rds")
cat("\nSaved: confounder_diagnostic_sex_by_age_summary.csv, confounder_diagnostic_sex_by_age_full.rds\n")
