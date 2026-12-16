#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Saves the diagnoses of the individuals with each index diagnosis A and splits the work into chunks.
# Usage: Rscript 08_intermediate_diagnoses/02_split_by_index.R

suppressPackageStartupMessages(library(data.table))

N_CHUNKS <- 10
OUT_DIR <- "mediation_by_A/"
dir.create(paste0(OUT_DIR, "cohort_A"), recursive = TRUE, showWarnings = FALSE)

pares <- fread("age_manuscript_figures_tables/persistent_pairs_both_sexes.csv")
pares[, c("A", "B") := tstrsplit(pair_key, "_")]
lista_A <- pares[, .(n_pairs = .N), by = A]
cat(sprintf("Pairs: %d | distinct index diagnoses (A): %d\n", nrow(pares), nrow(lista_A)))

cat("Reading cohort.rds...\n")
cohort <- readRDS("CaseControlStudy/cohort.rds")
setDT(cohort)
cohort <- cohort[, .(idp, cod, dat)]
setkey(cohort, cod)
gc()

tamanos <- rbindlist(lapply(seq_len(nrow(lista_A)), function(i) {
  A <- lista_A$A[i]
  pacientes_A <- unique(cohort[.(A), idp])
  sub <- cohort[idp %in% pacientes_A]
  saveRDS(sub, sprintf("%scohort_A/cohort_A_%s.rds", OUT_DIR, A), compress = FALSE)
  if (i %% 50 == 0) cat(sprintf("  %d/%d\n", i, nrow(lista_A)))
  data.table(A = A, n_patients = length(pacientes_A), n_rows = nrow(sub))
}))

manifiesto <- merge(lista_A, tamanos, by = "A")
manifiesto[, coste := as.numeric(n_rows) * n_pairs]
setorder(manifiesto, -coste)

carga <- numeric(N_CHUNKS)
manifiesto[, chunk := NA_integer_]
for (i in seq_len(nrow(manifiesto))) {
  j <- which.min(carga)
  manifiesto$chunk[i] <- j - 1L
  carga[j] <- carga[j] + manifiesto$coste[i]
}

fwrite(manifiesto, paste0(OUT_DIR, "manifest_A.csv"))
cat("\n=== Manifest ===\n")
print(summary(manifiesto[, .(n_patients, n_rows, n_pairs)]))
cat("\nTen most expensive index diagnoses:\n"); print(head(manifiesto, 10))
cat("\nLoad by chunk (relative to the maximum):\n"); print(round(carga / max(carga), 3))
cat(sprintf("\nSaved: %smanifest_A.csv and %d files in %scohort_A/\n", OUT_DIR, nrow(manifiesto), OUT_DIR))
