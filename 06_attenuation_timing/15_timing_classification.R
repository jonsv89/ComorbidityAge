#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Classification of the pairs with earlier diagnosis (complication or diagnostic cascade) and hub diagnoses.
# Usage: Rscript 06_attenuation_timing/15_timing_classification.R

library(data.table)

out_dir <- "./age_acceleration_results/"
sig_final <- fread(file.path(out_dir, "age_acceleration_global_final_th0.5.csv"))
icd_labels <- fread("icd10_3char_labels.csv")

sig_final <- merge(sig_final, icd_labels[, .(code, chapter_short)],
                    by.x = "disease_a", by.y = "code", all.x = TRUE)
setnames(sig_final, "chapter_short", "chapter_a")
sig_final <- merge(sig_final, icd_labels[, .(code, chapter_short)],
                    by.x = "disease_b", by.y = "code", all.x = TRUE)
setnames(sig_final, "chapter_short", "chapter_b")

sig_final[, tipo := fifelse(chapter_a == "XVIII-SYM", "cascada_diagnostica (sintoma->diagnostico)",
                             "posible_complicacion_o_progresion")]

cat("=== Heuristic classification ===\n")
print(sig_final[, .N, by = tipo])

fwrite(sig_final, file.path(out_dir, "age_acceleration_classified.csv"))

hub_degree <- sig_final[, .(n_enfermedades_aceleradas = uniqueN(disease_b),
                             enfermedades_b = paste(disease_b, collapse = ", ")),
                         by = .(disease_a, chapter_a)]
hub_degree <- merge(hub_degree, icd_labels[, .(code, description)],
                     by.x = "disease_a", by.y = "code", all.x = TRUE)
setorder(hub_degree, -n_enfermedades_aceleradas)

cat("\n=== Top 20 hub diagnoses (most distinct earlier diagnoses) ===\n")
print(head(hub_degree[, .(disease_a, description, chapter_a, n_enfermedades_aceleradas)], 20))

fwrite(hub_degree, file.path(out_dir, "age_acceleration_hub_diseases.csv"))

diabetes_codes  <- c("E10", "E11")
alzheimer_codes <- c("G30")
autoimmune_codes <- c("D59","E05","E06","E10","G04","G35","G61","G70",
                       "K50","K51","K75","L10","L12","L40","L63","L80","L93",
                       "M06","M30","M32","M33","M34","M45")

show_disease_group <- function(codes, label) {
  cat(sprintf("\n=== %s ===\n", label))
  found <- sig_final[disease_a %in% codes]
  if (nrow(found) == 0) {
    cat("No pair in the final set (0.5-year threshold) has this diagnosis as disease_a.\n")
  } else {
    found <- merge(found, icd_labels[, .(code, description)], by.x = "disease_a", by.y = "code", all.x = TRUE)
    print(found[, .(disease_a, description, disease_b, desc_b,
                     adelanto_anos = round(-diff_anos_shrunk, 2), n_casos, tipo)])
  }
}

show_disease_group(diabetes_codes, "Diabetes (E10, E11) como generadora")
show_disease_group(alzheimer_codes, "Alzheimer (G30) como generadora")
show_disease_group(autoimmune_codes, "Enfermedades autoinmunes (lista completa) como generadora")
