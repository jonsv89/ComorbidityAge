#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Aggregates the pooled screen; intermediate diagnoses: FDR < 0.05 and specific enrichment >= 1.5 (Data 6).
# Usage: Rscript 08_intermediate_diagnoses/04_pooled_aggregate.R

suppressPackageStartupMessages(library(data.table))
IN_DIR <- "mediation_by_A/"
OUT <- "age_manuscript_figures_tables/mediation_all/"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

redondear_tabla <- function(dt) {
  dt <- copy(dt)
  for (c in names(dt)) if (is.double(dt[[c]]))
    set(dt, j = c, value = ifelse(!is.na(dt[[c]]) & dt[[c]] != 0 & abs(dt[[c]]) < 1e-3,
                                  formatC(dt[[c]], format = "e", digits = 2),
                                  as.character(round(dt[[c]], 3))))
  dt
}

man <- fread(paste0(IN_DIR, "manifest_A.csv"))
man[, `:=`(coste = as.numeric(coste), n_rows = as.numeric(n_rows))]
files <- list.files(paste0(IN_DIR, "results"), pattern = "^result_.*\\.csv$", full.names = TRUE)
hechas <- sub("^result_(.*)\\.csv$", "\\1", basename(files))
faltan <- setdiff(man$A, hechas)
cat(sprintf("Index diagnoses in manifest: %d | with results: %d | missing: %d\n", nrow(man), length(hechas), length(faltan)))
if (length(faltan)) { cat("Missing:", paste(faltan, collapse = ", "), "\n") }

prog <- fread(paste0(IN_DIR, "progress_log.csv"))
cat(sprintf("progress_log: %d rows | status: %s\n", nrow(prog),
            paste(names(table(prog$estado)), table(prog$estado), sep = "=", collapse = ", ")))
cat(sprintf("Slowest index diagnosis: %s (%.1f min)\n", prog[which.max(segundos), A], max(prog$segundos) / 60))

rds_out <- paste0(OUT, "mediation_all_results.rds")
if (file.exists(rds_out)) {
  cat("Reusing", rds_out, "(already generated)\n")
  res <- readRDS(rds_out)
} else {
  res <- rbindlist(lapply(files, fread, colClasses = list(character = c("A", "B", "D"))), fill = TRUE)
  res[, fdr_global := p.adjust(p_value, method = "BH")]
  res[, mediator := fdr < 0.05 & specific_enrichment >= 1.5]
  res[, mediator_global := fdr_global < 0.05 & specific_enrichment >= 1.5]
  saveRDS(res, rds_out)
}

pares <- fread("age_manuscript_figures_tables/persistent_pairs_both_sexes.csv")
n_pairs_tested <- uniqueN(res[, .(A, B)])
cat(sprintf("\nPersistent pairs: %d | with >=1 evaluated candidate: %d\n", nrow(pares), n_pairs_tested))
cat(sprintf("Tests (A,B,D): %s | intermediate diagnoses (FDR within pair): %s | (global FDR): %s\n",
            format(nrow(res), big.mark = ","), format(sum(res$mediator), big.mark = ","),
            format(sum(res$mediator_global), big.mark = ",")))

por_par <- res[, .(n_candidates = .N, n_mediators = sum(mediator), n_g1 = n_g1[1], n_g2 = n_g2[1],
                   top_mediator = if (any(mediator)) D[mediator][which.max(specific_enrichment[mediator])] else NA_character_,
                   top_enrichment = if (any(mediator)) max(specific_enrichment[mediator]) else NA_real_),
               by = .(A, B)]
por_par[, frac_mediated := n_mediators / n_candidates]
cat(sprintf("\nPairs without intermediate diagnoses: %d (%.1f%%)\n",
            por_par[n_mediators == 0, .N], 100 * por_par[, mean(n_mediators == 0)]))
cat("Distribution of intermediate diagnoses per pair:\n")
print(summary(por_par$n_mediators))
cat("Fraction of candidates that are intermediate diagnoses (median):",
    round(median(por_par$frac_mediated), 3), "\n")
por_par[, g1_bin := cut(n_g1, c(0, 50, 100, 500, 1000, Inf), right = FALSE,
                        labels = c("20-49", "50-99", "100-499", "500-999", ">=1000"))]
cat("\nIntermediate diagnoses per pair by size of group 1:\n")
print(por_par[, .(n_pairs = .N, pct_zero = round(100 * mean(n_mediators == 0), 1),
                  median_mediators = as.double(median(n_mediators))), by = g1_bin][order(g1_bin)])

lab <- tryCatch({ l <- fread("icd10_3char_labels.csv"); setnames(l, 1:2, c("code", "label")); l[, .(code, label)] },
                error = function(e) data.table(code = character(), label = character()))
hubs <- res[, .(n_pairs_candidate = .N, n_pairs_mediator = sum(mediator),
                median_enrichment_when_mediator = if (any(mediator)) median(specific_enrichment[mediator]) else NA_real_),
            by = D]
hubs[, pct_mediator_when_candidate := 100 * n_pairs_mediator / n_pairs_candidate]
hubs <- merge(hubs, lab, by.x = "D", by.y = "code", all.x = TRUE)
setorder(hubs, -n_pairs_mediator)
cat("\nTop 20 intermediate diagnoses (number of pairs):\n")
print(head(hubs, 20)[, .(D, label, n_pairs_mediator, n_pairs_candidate,
                   pct = round(pct_mediator_when_candidate, 1), med_enr = round(median_enrichment_when_mediator, 2))])

res[, `:=`(chapA = substr(A, 1, 1), chapD = substr(D, 1, 1))]
cap <- res[, .(n_tests = .N, n_mediators = sum(mediator)), by = chapD][, pct := round(100 * n_mediators / n_tests, 1)]
setorder(cap, -pct)
cat("\nIntermediate diagnoses by ICD-10 letter of D:\n"); print(cap[])

setnames(por_par, "g1_bin", "group1_size_bin")
fwrite(redondear_tabla(por_par), paste0(OUT, "mediation_per_pair_summary.csv"))
fwrite(redondear_tabla(hubs), paste0(OUT, "mediation_top_mediators.csv"))
fwrite(redondear_tabla(cap), paste0(OUT, "mediation_by_mediator_chapter.csv"))
fwrite(redondear_tabla(res[mediator == TRUE, .(A, B, D, n_g1, pct_g1, n_g2, pct_g2,
                                               specific_enrichment, p_value, fdr, fdr_global)]),
       paste0(OUT, "mediation_significant_triplets.csv"))
cat("\nSaved in", OUT, "\n")
