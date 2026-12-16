#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Pairs with earlier diagnosis within and between ICD-10 chapters.
# Usage: Rscript 06_attenuation_timing/16_timing_cross_chapter.R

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

sig_final[, mismo_capitulo := chapter_a == chapter_b]

cat(sprintf("Total pairs (0.5-year threshold): %d\n", nrow(sig_final)))
cat(sprintf("Same chapter:       %d (%.1f%%)\n",
            sig_final[mismo_capitulo == TRUE, .N],
            100 * sig_final[mismo_capitulo == TRUE, .N] / nrow(sig_final)))
cat(sprintf("Different chapters: %d (%.1f%%)\n",
            sig_final[mismo_capitulo == FALSE, .N],
            100 * sig_final[mismo_capitulo == FALSE, .N] / nrow(sig_final)))

cat("\n=== Most frequent chapter combinations (different chapters) ===\n")
print(sig_final[mismo_capitulo == FALSE, .N, by = .(chapter_a, chapter_b)][order(-N)][1:20])

setorder(sig_final, diff_anos_shrunk)

cat("\n=== Top 20 pairs between different chapters (largest difference) ===\n")
print(sig_final[mismo_capitulo == FALSE][1:20,
      .(disease_a, desc_a, chapter_a, disease_b, desc_b, chapter_b,
        adelanto_anos = round(-diff_anos_shrunk, 2), n_casos, n_controles)])

fwrite(sig_final[mismo_capitulo == FALSE], file.path(out_dir, "age_acceleration_cross_chapter.csv"))
cat(sprintf("\nSaved: age_acceleration_cross_chapter.csv (%d pairs)\n",
            sig_final[mismo_capitulo == FALSE, .N]))
