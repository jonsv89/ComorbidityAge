#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Candidate reversals without a minimum number of exposed cases (>= 1).
# Usage: Rscript 04_order_reversals/02_candidates_min1.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1)

AGE_LEVELS <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")
CENTRAL_BANDS <- c("30-40","40-50","50-60","60-70","70-80")
POP_MAP <- c(mujeres = "Women", hombres = "Men", total = "Combined")

cat("Reading all_rr_shrunk_by_age.rds...\n")
all_rr <- readRDS("results_by_age_rr/all_rr_shrunk_by_age.rds")
cat(sprintf("  OK (%d rows)\n", nrow(all_rr)))

identificar_candidatos <- function(min_cases, window_lbl, poblacion) {
  sig <- all_rr[population == poblacion & window == window_lbl &
                  lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= min_cases,
                .(disease_a, disease_b, age_band)]
  cat(sprintf("    [%s/%s/cases_event>=%d] significant rows: %d\n", poblacion, window_lbl, min_cases, nrow(sig)))
  if (nrow(sig) == 0) return(data.table(pair_key = character(0), fwd_bands = list(), bwd_bands = list()))

  sig[, pair_key := paste(pmin(disease_a, disease_b), pmax(disease_a, disease_b), sep = "_")]
  sig[, direccion := fifelse(disease_a < disease_b, "fwd", "bwd")]

  resumen <- sig[, .(direccion = list(unique(direccion))), by = .(pair_key, age_band)]
  resumen[, es_fwd_only := sapply(direccion, function(d) identical(sort(d), "fwd"))]
  resumen[, es_bwd_only := sapply(direccion, function(d) identical(sort(d), "bwd"))]
  cat(sprintf("    summary rows: %d | forward-only: %d | backward-only: %d\n",
              nrow(resumen), sum(resumen$es_fwd_only), sum(resumen$es_bwd_only)))

  resumen[, age_band := as.character(age_band)]
  central <- resumen[age_band %in% CENTRAL_BANDS]
  cat(sprintf("    rows in central strata: %d\n", nrow(central)))
  if (nrow(central) == 0) return(data.table(pair_key = character(0), fwd_bands = list(), bwd_bands = list()))

  candidatos <- central[, .(
    fwd_bands = list(sort(age_band[es_fwd_only])),
    bwd_bands = list(sort(age_band[es_bwd_only]))
  ), by = pair_key]
  candidatos <- candidatos[lengths(fwd_bands) > 0 & lengths(bwd_bands) > 0]
  cat(sprintf("    final candidates (forward-only and backward-only in a central stratum): %d\n", nrow(candidatos)))
  candidatos
}

es_monotono <- function(fwd_bands, bwd_bands) {
  idx_fwd <- match(fwd_bands, CENTRAL_BANDS)
  idx_bwd <- match(bwd_bands, CENTRAL_BANDS)
  (max(idx_fwd) < min(idx_bwd)) || (max(idx_bwd) < min(idx_fwd))
}

correr_para_umbral <- function(min_cases) {
  cat(sprintf("\n########## cases_event >= %d ##########\n", min_cases))
  resultado_pop <- list()
  for (pop in c("mujeres", "hombres", "total")) {
    cand_05 <- identificar_candidatos(min_cases, "0_5", pop)
    cand_01 <- identificar_candidatos(min_cases, "0_1", pop)
    cat(sprintf("  %s -- candidates with the 0-5 window only: %d | with the 0-1 window only: %d\n",
                POP_MAP[pop], nrow(cand_05), nrow(cand_01)))

    robusto <- cand_05[pair_key %in% cand_01$pair_key]
    cat(sprintf("  %s -- intersection (robust): %d\n", POP_MAP[pop], nrow(robusto)))

    if (nrow(robusto) == 0) {
      robusto[, monotono := logical(0)]
    } else {
      robusto[, monotono := unlist(mapply(es_monotono, fwd_bands, bwd_bands, SIMPLIFY = FALSE))]
    }

    n_robusto <- nrow(robusto); n_monotono <- sum(robusto$monotono)
    cat(sprintf("%s: robustos=%d, monotonicos=%d (%s%%)\n",
                POP_MAP[pop], n_robusto, n_monotono,
                if (n_robusto > 0) sprintf("%.1f", 100*n_monotono/n_robusto) else "NaN"))

    robusto[, `:=`(population = POP_MAP[pop], min_cases = min_cases)]
    resultado_pop[[pop]] <- robusto
  }
  rbindlist(resultado_pop, fill = TRUE)
}

cat("=== cases_event >= 1 (no minimum-case threshold) ===\n")
resultado_1 <- correr_para_umbral(1)

fwrite(resultado_1, "age_manuscript_figures_tables/reversal_reconstructed_mincases1.csv")
cat("\nSaved: reversal_reconstructed_mincases1.csv\n")

cat("\n=== Summary ===\n")
cat("cases_event>=10: 651/490/797 robustos, 86.3%/86.5%/84.2% monotonicos\n")
cat("cases_event>=20: 159/136/230 robustos, 93.1%/89.0%/86.5% monotonicos\n")
resumen_1 <- resultado_1[, .(n_robusto = .N, n_monotono = sum(monotono)), by = population]
cat("cases_event>=1:\n"); print(resumen_1)
