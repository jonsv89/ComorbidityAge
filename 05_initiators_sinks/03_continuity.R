#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Continuity of initiator-sink scores between consecutive strata (diagnoses close to |z| = 2).
# Usage: Rscript 05_initiators_sinks/03_continuity.R

suppressPackageStartupMessages({library(data.table); library(igraph)})

OUT <- "age_manuscript_figures_tables/revision_checks"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
AGE_LEVELS <- c("0-10","10-20","20-30","30-40","40-50","50-60","60-70","70-80","80-90","90+")
EXCLUDE <- c("M54", "J00", "T14")
POP_MAP <- c(mujeres = "Women", hombres = "Men", total = "Combined")

sig <- readRDS("results_by_age_rr/significant_rr_by_age.rds")
sig <- sig[window == "0_5" & lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10]

z_all_nodes <- function(pop, ab) {
  e <- sig[age_band == ab & population == pop, .(disease_a, disease_b, RR_shrunk, cases_event)]
  e <- e[!(disease_a %in% EXCLUDE) & !(disease_b %in% EXCLUDE)]
  if (nrow(e) < 100) return(NULL)
  e[, `:=`(w1 = RR_shrunk, w2 = cases_event, w3 = RR_shrunk * cases_event)]
  zfun <- function(wc) {
    g <- graph_from_data_frame(e[, .(disease_a, disease_b, weight = get(wc))], directed = TRUE)
    g <- delete_vertices(g, V(g)[degree(g, mode = "all") == 0])
    od <- strength(g, mode = "out", weights = E(g)$weight)
    pr <- page_rank(g, weights = E(g)$weight, damping = 0.85)$vector
    z <- as.numeric(scale(rank(-pr[names(od)]) - rank(-od))); names(z) <- names(od); z
  }
  z1 <- zfun("w1"); z2 <- zfun("w2"); z3 <- zfun("w3")
  nodes <- unique(c(names(z1), names(z2), names(z3)))
  d <- data.table(disease = nodes, z1 = z1[nodes], z2 = z2[nodes], z3 = z3[nodes])
  zz <- as.matrix(d[, .(z1, z2, z3)])
  d[, init_score := apply(zz, 1, function(x) sort(x, decreasing = TRUE, na.last = TRUE)[2])]
  d[, sink_score := apply(zz, 1, function(x) sort(x, na.last = TRUE)[2])]
  d[, z_mean := rowMeans(zz, na.rm = TRUE)]
  d[, role := fcase(init_score > 2, "Initiator", sink_score < -2, "Sink", default = "None")]
  d[, `:=`(population = POP_MAP[pop], age_band = ab)]
  d
}

cat("Computing z-scores for all diagnoses (30 combinations)...\n")
Z <- rbindlist(lapply(names(POP_MAP), function(p) rbindlist(lapply(AGE_LEVELS, function(ab) z_all_nodes(p, ab)))))
fwrite(Z, file.path(OUT, "initiator_sink_zscores_all_nodes.csv"))

cat("\nCheck vs manuscript (number of initiators/sinks):\n")
print(dcast(Z[role != "None", .N, by = .(population, age_band, role)], population + age_band ~ role, value.var = "N", fill = 0))

jac <- function(a, b) if (length(union(a, b)) == 0) NA_real_ else length(intersect(a, b)) / length(union(a, b))

res <- rbindlist(lapply(unique(Z$population), function(p) rbindlist(lapply(1:9, function(i) {
  a <- Z[population == p & age_band == AGE_LEVELS[i]]
  b <- Z[population == p & age_band == AGE_LEVELS[i + 1]]
  if (nrow(a) == 0 || nrow(b) == 0) return(NULL)
  m <- merge(a, b, by = "disease", suffixes = c("_1", "_2"))
  lost_init   <- m[role_1 == "Initiator" & role_2 != "Initiator"]
  gained_init <- m[role_1 != "Initiator" & role_2 == "Initiator"]
  lost_sink   <- m[role_1 == "Sink" & role_2 != "Sink"]
  gained_sink <- m[role_1 != "Sink" & role_2 == "Sink"]
  border_init <- c(lost_init[, init_score_2 > 1.5], gained_init[, init_score_1 > 1.5])
  border_sink <- c(lost_sink[, sink_score_2 < -1.5], gained_sink[, sink_score_1 < -1.5])
  data.table(population = p, band_1 = AGE_LEVELS[i], band_2 = AGE_LEVELS[i + 1],
             n_common = nrow(m),
             spearman_z_mean = cor(m$z_mean_1, m$z_mean_2, method = "spearman", use = "complete.obs"),
             spearman_init_score = cor(m$init_score_1, m$init_score_2, method = "spearman", use = "complete.obs"),
             spearman_sink_score = cor(m$sink_score_1, m$sink_score_2, method = "spearman", use = "complete.obs"),
             jaccard_initiators = jac(a[role == "Initiator", disease], b[role == "Initiator", disease]),
             jaccard_sinks = jac(a[role == "Sink", disease], b[role == "Sink", disease]),
             n_initiator_changes = length(border_init),
             pct_initiator_changes_borderline = round(100 * mean(border_init), 1),
             n_sink_changes = length(border_sink),
             pct_sink_changes_borderline = round(100 * mean(border_sink), 1))
}))))
print(res)
fwrite(res, file.path(OUT, "initiator_sink_continuity.csv"))

cat("\nSummary across the 27 consecutive comparisons:\n")
print(res[, .(median_spearman_z = median(spearman_z_mean), range_spearman_z = paste(round(range(spearman_z_mean), 2), collapse = "-"),
              mean_jaccard_initiators = round(mean(jaccard_initiators, na.rm = TRUE), 2),
              pct_changes_borderline = round(100 * sum(pct_initiator_changes_borderline * n_initiator_changes / 100, na.rm = TRUE) /
                                               sum(n_initiator_changes), 1))])

cat("\nM81 trajectory (continuous scores):\n")
print(Z[disease == "M81", .(population, age_band, z1, z2, z3, init_score, sink_score, role)][order(population, age_band)])
