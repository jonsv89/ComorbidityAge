#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Supplementary Table S23 (module co-member stability by ICD-10 chapter).
# Usage: Rscript 07_multilayer_modules/05_chapter_stability_table.R

suppressPackageStartupMessages(library(data.table))
D <- "multilayer_modules/ml_out/chapter_stability"
POP <- c(total = "Combined", mujeres = "Women", hombres = "Men")
RATES <- c("0.0", "0.15")
MIN_N <- 5

dis <- rbindlist(lapply(names(POP), function(p) rbindlist(lapply(RATES, function(r) {
  f <- file.path(D, sprintf("disease_stability_%s_r%s.csv", p, r))
  if (!file.exists(f)) return(NULL)
  x <- fread(f); x[, `:=`(population = POP[p], r = as.numeric(r))]; x
}))))
dis[, chapter := sub("^[IVXL]+ ", "", chapter)]

tab <- dis[, .(n = .N, median = round(median(stability), 2), adjusted = round(mean(adj_stability), 2)),
           by = .(chapter, population, r)][n >= MIN_N]
tab[, col := sprintf("%s r=%s", population, r)]
wide <- dcast(tab, chapter ~ col, value.var = c("n", "median", "adjusted"))
ord <- tab[population == "Combined" & r == 0.15][order(-adjusted), chapter]
wide <- wide[order(match(chapter, ord))]
fwrite(wide, file.path(D, "supp_table_S22_chapter_stability.csv"))

kw <- dis[, { ok <- .SD[chapter %in% .SD[, .N, by = chapter][N >= MIN_N, chapter]]
              .(n_diagnoses = nrow(ok), n_chapters = uniqueN(ok$chapter),
                p = signif(kruskal.test(adj_stability ~ factor(chapter), data = ok)$p.value, 3)) },
          by = .(population, r)]
fwrite(kw, file.path(D, "supp_table_S22_kruskal.csv"))

wm <- rbindlist(lapply(as.numeric(RATES), function(rr) {
  w <- dis[population == "Women" & r == rr]; m <- dis[population == "Men" & r == rr]
  ch <- intersect(w[, .N, by = chapter][N >= MIN_N, chapter], m[, .N, by = chapter][N >= MIN_N, chapter])
  out <- rbindlist(lapply(ch, function(cc) {
    x <- w[chapter == cc, adj_stability]; y <- m[chapter == cc, adj_stability]
    data.table(r = rr, chapter = cc, n_women = length(x), n_men = length(y),
               women = round(mean(x), 3), men = round(mean(y), 3),
               p = wilcox.test(x, y, exact = FALSE)$p.value)
  }))
  out[, fdr := p.adjust(p, "BH")][order(p)]
}))
wm[, `:=`(p = signif(p, 3), fdr = signif(fdr, 3))]
fwrite(wm, file.path(D, "supp_table_S22_women_vs_men.csv"))
print(wide); print(kw); print(wm)
