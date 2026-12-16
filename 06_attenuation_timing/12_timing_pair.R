#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Difference in age at diagnosis of B between exposed and unexposed individuals who develop B within
# five years, overall (adjusted for age stratum) and within each stratum. One pair per call.
# Usage: Rscript 06_attenuation_timing/12_timing_pair.R --disease_a E11 --disease_b I10 --matched_dir ./matched/ --pop_rds ./pop_birthdates.rds --out_dir ./age_acceleration_results/ --window_years 5

library(data.table)

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- which(args == flag); if (length(i) == 0) return(default); args[i + 1]
}
disease_a    <- get_arg("--disease_a")
disease_b    <- get_arg("--disease_b")
matched_dir  <- get_arg("--matched_dir")
pop_rds      <- get_arg("--pop_rds")
out_dir      <- get_arg("--out_dir")
window_years <- as.numeric(get_arg("--window_years", "5"))

out_file <- file.path(out_dir, sprintf("ageacc_%s_%s.rds", disease_a, disease_b))
if (file.exists(out_file)) { cat("SKIP: already exists\n"); quit(status = 0) }

infile <- file.path(matched_dir, sprintf("matched_complete_%s_%s.rds", disease_a, disease_b))
if (!file.exists(infile)) { cat("SKIP: no existe matched_complete\n"); quit(status = 0) }

age_levels <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")
rangos_to_decade <- function(rangos) {
  lower <- as.numeric(sub("-.*", "", rangos))
  decade_lo <- floor(lower / 10) * 10
  band <- sprintf("%d-%d", decade_lo, decade_lo + 10)
  band[decade_lo >= 90] <- "90+"
  band
}

pop <- readRDS(pop_rds)

mc <- readRDS(infile)$matched
mc <- mc[!is.na(case_idp) & !is.na(ctrl_idp) & !is.na(sexe) & !is.na(rangos)]
if (nrow(mc) == 0) { cat("SKIP: empty matched set\n"); quit(status = 0) }

mc[, age_band := rangos_to_decade(rangos)]
mc[pop, on = .(case_idp = idp), case_dnaix := i.dnaix]
mc[pop, on = .(ctrl_idp = idp), ctrl_dnaix := i.dnaix]

mc[, time_to_B_case := as.numeric(case_dat_B - case_index_date) / 365.25]
mc[, time_to_B_ctrl := as.numeric(ctrl_dat_B - ctrl_index_date) / 365.25]
mc[, age_at_B_case := as.numeric(case_dat_B - case_dnaix) / 365.25]
mc[, age_at_B_ctrl := as.numeric(ctrl_dat_B - ctrl_dnaix) / 365.25]

case_events <- mc[!is.na(case_dat_B) & time_to_B_case > 0 & time_to_B_case <= window_years &
                     !is.na(age_at_B_case),
                   .(case_idp, age_band, age_at_B = age_at_B_case)]
case_events <- unique(case_events, by = "case_idp")

ctrl_events <- mc[!is.na(ctrl_dat_B) & time_to_B_ctrl > 0 & time_to_B_ctrl <= window_years &
                     !is.na(age_at_B_ctrl),
                   .(ctrl_idp, age_band, age_at_B = age_at_B_ctrl)]
ctrl_events <- unique(ctrl_events, by = "ctrl_idp")

if (nrow(case_events) < 10 || nrow(ctrl_events) < 10) {
  cat("SKIP: muestra insuficiente\n"); quit(status = 0)
}

combined <- rbind(case_events[, .(age_band, age_at_B, group = "caso")],
                   ctrl_events[, .(age_band, age_at_B, group = "control")])
combined[, group := factor(group, levels = c("control", "caso"))]
combined[, age_band := factor(age_band, levels = age_levels)]
combined <- droplevels(combined)

mean_casos_global      <- mean(case_events$age_at_B)
sd_casos_global        <- sd(case_events$age_at_B)
mean_controles_global  <- mean(ctrl_events$age_at_B)
sd_controles_global    <- sd(ctrl_events$age_at_B)

global_res <- tryCatch({
  if (nlevels(combined$age_band) >= 2) {
    fit <- lm(age_at_B ~ group + age_band, data = combined)
    co <- summary(fit)$coefficients
    if ("groupcaso" %in% rownames(co)) {
      data.table(diff_anos = co["groupcaso", "Estimate"],
                 se = co["groupcaso", "Std. Error"],
                 p_value = co["groupcaso", "Pr(>|t|)"])
    } else NULL
  } else {
    cs <- combined[group == "caso", age_at_B]
    ct <- combined[group == "control", age_at_B]
    tt <- t.test(cs, ct)
    se_manual <- sqrt(var(cs) / length(cs) + var(ct) / length(ct))
    data.table(diff_anos = mean(cs) - mean(ct), se = se_manual, p_value = tt$p.value)
  }
}, error = function(e) NULL)

if (is.null(global_res)) { cat("SKIP: modelo global fallo\n"); quit(status = 0) }

global_res[, `:=`(disease_a = disease_a, disease_b = disease_b,
                   n_casos = nrow(case_events), n_controles = nrow(ctrl_events),
                   mean_edad_casos = mean_casos_global, sd_edad_casos = sd_casos_global,
                   mean_edad_controles = mean_controles_global, sd_edad_controles = sd_controles_global,
                   diff_anos_crudo_sin_ajustar = mean_casos_global - mean_controles_global)]

by_age <- combined[, {
  cs <- age_at_B[group == "caso"]; ct <- age_at_B[group == "control"]
  if (length(cs) >= 5 & length(ct) >= 5) {
    wt <- suppressWarnings(wilcox.test(cs, ct))
    se_manual <- sqrt(var(cs) / length(cs) + var(ct) / length(ct))
    list(n_casos = length(cs), n_controles = length(ct),
         mean_edad_casos = mean(cs), sd_edad_casos = sd(cs),
         mean_edad_controles = mean(ct), sd_edad_controles = sd(ct),
         diff_anos = mean(cs) - mean(ct), se = se_manual, p_value = wt$p.value)
  } else {
    list(n_casos = length(cs), n_controles = length(ct),
         mean_edad_casos = NA_real_, sd_edad_casos = NA_real_,
         mean_edad_controles = NA_real_, sd_edad_controles = NA_real_,
         diff_anos = NA_real_, se = NA_real_, p_value = NA_real_)
  }
}, by = age_band]
by_age[, `:=`(disease_a = disease_a, disease_b = disease_b)]

saveRDS(list(global = global_res, by_age = by_age), out_file)
cat(sprintf("Saved: %s\n", out_file))
