#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Power of the timing analysis and sensitivity to the minimum number of individuals per group.
# Usage: Rscript 06_attenuation_timing/19_timing_power.R

suppressPackageStartupMessages({library(data.table)})

set.seed(42)
N_REPLICATES <- 500
MAGNITUDE_THRESHOLD <- 0.5

genuine_pairs <- fread("age_acceleration_results/age_acceleration_classified.csv")
full_data <- readRDS("age_acceleration_results/age_acceleration_global_shrunk.rds")

pairs_to_test <- merge(genuine_pairs[, .(disease_a, disease_b)],
                        full_data[, .(disease_a, disease_b, mean_edad_casos, sd_edad_casos,
                                       mean_edad_controles, sd_edad_controles, n_casos, n_controles)],
                        by = c("disease_a", "disease_b"))

sd_tipica <- median(c(pairs_to_test$sd_edad_casos, pairs_to_test$sd_edad_controles), na.rm = TRUE)
cat(sprintf("Typical SD (median over the 321 pairs, cases and controls): %.2f years\n", sd_tipica))

power_for_n <- function(n, effect, sd, n_rep = 1000) {
  mean(replicate(n_rep, {
    a <- rnorm(n, 0, sd); b <- rnorm(n, effect, sd)
    t.test(a, b)$p.value < 0.05
  }))
}

cat("\n=== Power curve: n needed to detect each effect size (80% power, typical SD) ===\n")
effect_sizes <- c(0.1, 0.3, 0.5, 1.0, 1.5)
n_grid <- c(10, 30, 50, 100, 200, 500, 1000, 2000, 5000)
curva <- CJ(effect = effect_sizes, n = n_grid)
curva[, potencia := mapply(power_for_n, n, effect, MoreArgs = list(sd = sd_tipica, n_rep = 300))]
print(dcast(curva, n ~ effect, value.var = "potencia"))

n_min_justificado <- curva[effect == MAGNITUDE_THRESHOLD & potencia >= 0.8][order(n)][1, n]
if (is.na(n_min_justificado)) {
  cat(sprintf("\nNo n in the grid reaches 80%% power for effect=%.1f with SD=%.1f.\n",
              MAGNITUDE_THRESHOLD, sd_tipica))
  n_min_justificado <- max(n_grid)
} else {
  cat(sprintf("\nMinimum n with >=80%% power to detect %.1f years (SD=%.1f): n=%d per group\n",
              MAGNITUDE_THRESHOLD, sd_tipica, n_min_justificado))
}

FRACCIONES <- c(0.5, 0.2, 0.1, 0.05)
cat(sprintf("\n=== (B) Power reanalysis, reducing each pair to a fraction of its sample ===\n"))

test_power_fraccion <- function(mean_cases, sd_cases, mean_controls, sd_controls, n_casos_real, n_controles_real,
                                  fraccion, n_rep, threshold) {
  n_use_cases <- max(2, round(n_casos_real * fraccion))
  n_use_controles <- max(2, round(n_controles_real * fraccion))
  detections <- replicate(n_rep, {
    sim_cases <- rnorm(n_use_cases, mean_cases, sd_cases)
    sim_controls <- rnorm(n_use_controles, mean_controls, sd_controls)
    t_test <- t.test(sim_cases, sim_controls)
    diff <- mean(sim_cases) - mean(sim_controls)
    abs(diff) >= threshold && t_test$p.value < 0.05
  })
  mean(detections)
}

resultados_fraccion <- list()
for (frac in FRACCIONES) {
  pairs_to_test[, tmp_rate := mapply(test_power_fraccion, mean_edad_casos, sd_edad_casos,
                                       mean_edad_controles, sd_edad_controles, n_casos, n_controles,
                                       MoreArgs = list(fraccion = frac, n_rep = N_REPLICATES,
                                                        threshold = MAGNITUDE_THRESHOLD))]
  cat(sprintf("Fraction %.0f%% of the real sample: median detection=%.1f%%, reliably detectable (>=80%%)=%d of %d (%.1f%%)\n",
              100 * frac, 100 * median(pairs_to_test$tmp_rate),
              sum(pairs_to_test$tmp_rate >= 0.8), nrow(pairs_to_test),
              100 * mean(pairs_to_test$tmp_rate >= 0.8)))
  resultados_fraccion[[as.character(frac)]] <- copy(pairs_to_test$tmp_rate)
}
pairs_to_test[, tmp_rate := NULL]
for (frac in FRACCIONES) pairs_to_test[[sprintf("detection_rate_frac_%.0f", 100*frac)]] <- resultados_fraccion[[as.character(frac)]]

fwrite(pairs_to_test, "age_acceleration_results/power_test_v2_321_pairs.csv")

cat("\n=== (C) Sensitivity of the classification to the minimum number of events ===\n")

criterios <- c(5, 10, 20, 30, 50, 100)
sensibilidad <- rbindlist(lapply(criterios, function(min_n) {
  sub <- full_data[n_casos >= min_n & n_controles >= min_n]
  genuinos <- sub[lfsr <= 0.05 & abs(diff_anos_shrunk) - 1.96 * se_shrunk >= MAGNITUDE_THRESHOLD]
  data.table(min_n_evento = min_n, n_pares_totales = nrow(sub),
             n_pares_genuinos = nrow(genuinos),
             pct_negativos = 100 * mean(sub$diff_anos_shrunk < 0, na.rm = TRUE))
}))
print(sensibilidad)

fwrite(sensibilidad, "age_acceleration_results/sensitivity_min_events.csv")
cat("\nSaved: power_test_v2_321_pairs.csv, sensitivity_min_events.csv\n")
