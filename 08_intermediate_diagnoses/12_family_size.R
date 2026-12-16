#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Effect of the size of the test family (BH within each pair) on the share of age-specific intermediate
# diagnoses not detected in the pooled analysis (Supplementary Text S7).
# Usage: Rscript 08_intermediate_diagnoses/12_family_size.R

suppressPackageStartupMessages(library(data.table))
POOLED_RDS <- Sys.getenv("POOLED_RDS", "age_manuscript_figures_tables/mediation_all/mediation_all_results.rds")
AGE_RDS    <- Sys.getenv("AGE_RDS",    "age_manuscript_figures_tables/mediation_full_byage/all_mediation_results_byage.rds")
OUT        <- Sys.getenv("OUT_DIR",    "age_manuscript_figures_tables/mediation_full_byage/family_size_check/")
FDR_T <- 0.05; ENR_T <- 1.5; P_FIXED <- 1e-3
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

cols <- c("A", "B", "D", "specific_enrichment", "p_value", "fdr")
P <- as.data.table(readRDS(POOLED_RDS))[, c(cols), with = FALSE]
G <- as.data.table(readRDS(AGE_RDS))[, c(cols, "age_band"), with = FALSE]
cat(sprintf("Pooled: %s tests | age-specific: %s tests\n", format(nrow(P), big.mark = ","), format(nrow(G), big.mark = ",")))

fam_P <- P[, .(m = .N), by = .(A, B)]
fam_G <- G[, .(m = .N), by = .(A, B, age_band)]
cat(sprintf("Family (candidate D per pair): pooled median %.0f (IQR %.0f-%.0f) | by stratum median %.0f (IQR %.0f-%.0f)\n",
            median(fam_P$m), quantile(fam_P$m, .25), quantile(fam_P$m, .75),
            median(fam_G$m), quantile(fam_G$m, .25), quantile(fam_G$m, .75)))
print(fam_G[, .(n_pairs = .N, mediana_familia = median(m), tests = sum(m)), by = age_band][order(age_band)])
fwrite(rbind(fam_P[, .(age_band = "pooled", n_pairs = .N, mediana_familia = median(m), tests = sum(m))],
             fam_G[, .(n_pairs = .N, mediana_familia = median(m), tests = sum(m)), by = age_band]),
       paste0(OUT, "family_sizes.csv"))

G[, int_age := fdr < FDR_T & specific_enrichment >= ENR_T]
Pk <- P[, .(A, B, D, p_P = p_value, enr_P = specific_enrichment, fdr_P = fdr)]
M <- merge(G[, .(A, B, D, age_band, p_G = p_value)], Pk[, .(A, B, D, p_P)], by = c("A", "B", "D"), all.x = TRUE)
M[is.na(p_P), p_P := 1]
M[, m_stratum := .N, by = .(A, B, age_band)]
M[, fdr_P_in_stratum_family := p.adjust(p_P, method = "BH"), by = .(A, B, age_band)]
M <- merge(M, fam_P[, .(A, B, m_pool = m)], by = c("A", "B"), all.x = TRUE)
M[, n_big := pmax(m_stratum, m_pool, na.rm = TRUE)]
M[, fdr_G_in_pooled_family := p.adjust(p_G, method = "BH", n = n_big[1]), by = .(A, B, age_band)]
M <- M[, .(A, B, D, age_band, fdr_P_in_stratum_family, fdr_G_in_pooled_family)]
S <- merge(G[int_age == TRUE], Pk, by = c("A", "B", "D"), all.x = TRUE)
S <- merge(S, M, by = c("A", "B", "D", "age_band"), all.x = TRUE)
S[, pair_tested_P := paste(A, B) %in% fam_P[, paste(A, B)]]
S[, in_pool := !is.na(enr_P) & fdr_P < FDR_T & enr_P >= ENR_T]
S[, cls := fifelse(in_pool, "detected_in_pooled",
           fifelse(!pair_tested_P, "pair_not_tested",
           fifelse(is.na(p_P), "not_candidate",
           fifelse(enr_P < ENR_T, "low_enrichment",
           fifelse(fdr_P_in_stratum_family < FDR_T, "family_size", "other")))))]

tab <- S[, .N, by = .(age_band, cls)]
tab <- dcast(tab, age_band ~ cls, value.var = "N", fill = 0L)
for (c in c("detected_in_pooled", "pair_not_tested", "not_candidate", "low_enrichment", "family_size", "other"))
  if (!c %in% names(tab)) tab[, (c) := 0L]
tab[, n_age_specific := detected_in_pooled + pair_not_tested + not_candidate + low_enrichment + family_size + other]
tab[, n_not_in_pooled := n_age_specific - detected_in_pooled]
tot <- tab[, lapply(.SD, sum), .SDcols = setdiff(names(tab), "age_band")][, age_band := "Total"]
tab <- rbind(tab[order(age_band)], tot, use.names = TRUE)
tab[, pct_not_in_pooled := round(100 * n_not_in_pooled / n_age_specific, 1)]
for (c in c("pair_not_tested", "not_candidate", "low_enrichment", "family_size", "other"))
  tab[, (paste0("pct_", c)) := round(100 * get(c) / n_not_in_pooled, 1)]
tab[, pct_not_in_pooled_if_family_size_removed := round(100 * (n_not_in_pooled - family_size) / n_age_specific, 1)]
cat("\nAge-specific intermediate diagnoses not detected in the pooled analysis:\n")
print(tab[, .(age_band, n_age_specific, n_not_in_pooled, pct_not_in_pooled, pct_pair_not_tested, pct_not_candidate, pct_low_enrichment, pct_family_size, pct_other, pct_if_family_size_removed = pct_not_in_pooled_if_family_size_removed)])
fwrite(tab, paste0(OUT, "decomposition_not_in_pooled.csv"))

rob <- S[, .(n = .N, still_significant_pct = round(100 * mean(fdr_G_in_pooled_family < FDR_T, na.rm = TRUE), 1)), by = age_band][order(age_band)]
rob <- rbind(rob, S[, .(age_band = "Total", n = .N, still_significant_pct = round(100 * mean(fdr_G_in_pooled_family < FDR_T, na.rm = TRUE), 1))])
cat("\nAge-specific intermediate diagnoses still significant with a family of the pooled size:\n"); print(rob)
S2 <- S[fdr_G_in_pooled_family < FDR_T]
cat(sprintf("Not detected in the pooled analysis among those still significant: %.1f%%\n", 100 * mean(!S2$in_pool)))
fwrite(rob, paste0(OUT, "robust_to_pooled_family_size.csv"))

G2 <- G[p_value < P_FIXED & specific_enrichment >= ENR_T, .(A, B, D, age_band)]
P2 <- P[p_value < P_FIXED & specific_enrichment >= ENR_T, .(A, B, D)][, in_pool := TRUE]
Z <- merge(G2, unique(P2), by = c("A", "B", "D"), all.x = TRUE); Z[is.na(in_pool), in_pool := FALSE]
fixed <- rbind(Z[, .(n = .N, pct_not_in_pooled = round(100 * mean(!in_pool), 1)), by = age_band][order(age_band)],
               Z[, .(age_band = "Total", n = .N, pct_not_in_pooled = round(100 * mean(!in_pool), 1))])
cat(sprintf("\nFixed criterion (p < %g and enrichment >= %.1f in both):\n", P_FIXED, ENR_T)); print(fixed)
fwrite(fixed, paste0(OUT, "fixed_criterion_not_in_pooled.csv"))
cat("\nOutputs in", OUT, "\n")
