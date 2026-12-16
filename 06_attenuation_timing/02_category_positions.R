#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Attenuation (weighted slope of shrunk RR across cumulative windows) and persistent conditional risk
# by ICD-10 category, age stratum and population, relative to the fixed non-stratified reference.
# Usage: Rscript 06_attenuation_timing/02_category_positions.R

library(data.table)

SIG_FILTER <- quote(lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10)

code <- c(paste0("A0",0:9), paste0("A",10:99),
          paste0("B0",0:9), paste0("B",10:99),
          paste0("C0",0:9), paste0("C",10:99),
          paste0("D0",0:9), paste0("D",10:48), paste0("D",50:89),
          paste0("E0",0:9), paste0("E",10:99),
          paste0("F0",0:9), paste0("F",10:99),
          paste0("G0",0:9), paste0("G",10:99),
          paste0("H0",0:9), paste0("H",10:59), paste0("H",60:95),
          paste0("I0",0:9), paste0("I",10:99),
          paste0("J0",0:9), paste0("J",10:99),
          paste0("K0",0:9), paste0("K",10:93),
          paste0("L0",0:9), paste0("L",10:99),
          paste0("M0",0:9), paste0("M",10:99),
          paste0("N0",0:9), paste0("N",10:99),
          paste0("O0",0:9), paste0("O",10:99),
          paste0("P0",0:9), paste0("P",10:96),
          paste0("Q0",0:9), paste0("Q",10:99),
          paste0("R0",0:9), paste0("R",10:99),
          paste0("S0",0:9), paste0("S",10:99),
          paste0("T0",0:9), paste0("T",10:98))

cate <- c(rep("I",200), rep("II",149), rep("III",40),
          rep("IV",100), rep("V",100), rep("VI",100),
          rep("VII",60), rep("VIII",36), rep("IX",100),
          rep("X",100), rep("XI",94), rep("XII",100),
          rep("XIII",100), rep("XIV",100), rep("XV",100),
          rep("XVI",97), rep("XVII",100), rep("XVIII",100),
          rep("XIX",199))

catname <- c("Infectious","Neoplasms","Blood/Immune",
             "Endocrine/Metabolic","Mental","Nervous",
             "Eye","Ear","Circulatory","Respiratory",
             "Digestive","Skin","Musculoskeletal",
             "Genitourinary","Pregnancy","Perinatal",
             "Congenital","Symptoms","Injury")
names(catname) <- unique(cate)
names(cate)    <- code

windows_cumul <- c("0_1","0_2","0_3","0_4","0_5")
windows_cont  <- c("1_2","2_3","3_4","4_5")

compute_slopes <- function(dt_cumul) {
  pairs_per_window <- dt_cumul[, .(n_windows = uniqueN(window_num)), by = pair]
  persistent_pairs <- pairs_per_window[n_windows == 5, pair]

  rr_traj <- dt_cumul[pair %in% persistent_pairs]
  rr_traj[, catA := catname[cate[disease_a]]]

  slopes <- rr_traj[, {
    x <- window_num; y <- RR_shrunk; se <- SE_RR_shrunk
    if (any(is.na(se)) || any(se <= 0) || length(x) < 3) {
      list(slope = NA_real_)
    } else {
      w_fit <- 1 / se^2
      fit <- lm(y ~ x, weights = w_fit)
      list(slope = unname(coef(fit)["x"]))
    }
  }, by = .(pair, catA)]

  list(persistent_pairs = persistent_pairs, slopes = slopes)
}

compute_conditional_pattern <- function(dt_cont) {
  dt_cont[, catA := catname[cate[disease_a]]]
  p4 <- dt_cont[, .(n_w = uniqueN(window)), by = pair][n_w == 4, pair]

  cw <- dcast(dt_cont[pair %in% p4, .(pair, catA, window, sig, RR_shrunk)],
              pair + catA ~ window, value.var = c("sig", "RR_shrunk"))

  cw[, pattern := fcase(
    (sig_1_2 == TRUE | sig_2_3 == TRUE) & (sig_3_4 == FALSE & sig_4_5 == FALSE),
    "Early only",
    (sig_1_2 == TRUE | sig_2_3 == TRUE) & (sig_3_4 == TRUE | sig_4_5 == TRUE),
    "Persistent conditional risk",
    (sig_1_2 == FALSE & sig_2_3 == FALSE) & (sig_3_4 == TRUE | sig_4_5 == TRUE),
    "Late emerging risk",
    rep(TRUE, .N), "Not significant"
  )]
  cw
}

category_summary <- function(slopes, cw) {
  slope_cat <- slopes[!is.na(catA) & !is.na(slope), .(med_slope = median(slope), n_slope = .N), by = catA]
  pat_cat   <- cw[!is.na(catA) & !is.na(pattern), .(
    pct_persist = mean(pattern == "Persistent conditional risk") * 100,
    n_pattern   = .N
  ), by = catA]
  merge(slope_cat, pat_cat, by = "catA")
}

cat("=== Reference positions (combined population, not age-stratified) ===\n")

ref_cumul <- rbindlist(lapply(windows_cumul, function(w) {
  f <- sprintf("Results/shrinkage_rr_events/RR_contingency_both_%s_shrunk.txt", w)
  if (!file.exists(f)) { cat("  Missing:", f, "\n"); return(NULL) }
  dt <- fread(f)
  dt <- dt[eval(SIG_FILTER)]
  dt[, `:=`(window_num = as.integer(gsub("0_", "", w)),
            pair = paste(disease_a, disease_b, sep = "_"))]
  dt
}))

ref_cont <- rbindlist(lapply(windows_cont, function(w) {
  f <- sprintf("Results/shrinkage_rr_events/RR_contingency_both_%s_shrunk.txt", w)
  if (!file.exists(f)) return(NULL)
  dt <- fread(f)
  dt <- dt[!is.na(RR_shrunk) & is.finite(log_RR_shrunk)]
  dt[, `:=`(window = w,
            pair = paste(disease_a, disease_b, sep = "_"),
            sig = lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10)]
  dt
}))

ref_slopes_res <- compute_slopes(ref_cumul)
ref_cw <- compute_conditional_pattern(ref_cont)
clock_2d_ref <- category_summary(ref_slopes_res$slopes, ref_cw)

x_mid_ref <- median(clock_2d_ref$med_slope)
y_mid_ref <- median(clock_2d_ref$pct_persist)

cat(sprintf("  Persistent pairs (reference): %d\n", length(ref_slopes_res$persistent_pairs)))
cat(sprintf("  x_mid_ref (pendiente): %.4f\n", x_mid_ref))
cat(sprintf("  y_mid_ref (%% persistente): %.2f\n", y_mid_ref))
print(clock_2d_ref[order(med_slope)])

fwrite(clock_2d_ref, "./age_range_comorbidities/biological_clock_REFERENCE.csv")

cat("\n=== Reading all_rr_shrunk_by_age.rds ===\n")
all_rr <- readRDS("results_by_age_rr/all_rr_shrunk_by_age.rds")
cat(sprintf("  OK (%d rows)\n", nrow(all_rr)))

age_levels <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")
poblaciones <- c("mujeres", "hombres", "total")
window_num_cumul <- setNames(1:5, windows_cumul)

quadrant_from_ref <- function(med_slope, pct_persist) {
  fcase(
    med_slope <= x_mid_ref & pct_persist >= y_mid_ref, "Biphasic",
    med_slope >  x_mid_ref & pct_persist >= y_mid_ref, "Chronic progressive",
    med_slope <= x_mid_ref & pct_persist <  y_mid_ref, "Purely episodic",
    rep(TRUE, length(med_slope)), "Chronic stable"
  )
}

results_all <- list()
registry <- list()

for (pop in poblaciones) {
  for (ab in age_levels) {
    cat(sprintf("Computing %s / %s...\n", pop, ab))

    sub_cumul <- all_rr[age_band == ab & population == pop & window %in% windows_cumul &
                           eval(SIG_FILTER),
                         .(disease_a, disease_b, window, RR_shrunk, SE_RR_shrunk)]
    if (nrow(sub_cumul) == 0) next
    sub_cumul[, window_num := window_num_cumul[window]]
    sub_cumul[, pair := paste(disease_a, disease_b, sep = "_")]

    sub_cont <- all_rr[age_band == ab & population == pop & window %in% windows_cont &
                          !is.na(RR_shrunk) & is.finite(log(RR_shrunk)),
                        .(disease_a, disease_b, window, RR_shrunk, lfsr, CI_low_RR_shrunk, cases_event)]
    if (nrow(sub_cont) == 0) next
    sub_cont[, sig := lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10]
    sub_cont[, pair := paste(disease_a, disease_b, sep = "_")]

    slopes_res <- compute_slopes(sub_cumul)
    cw <- compute_conditional_pattern(sub_cont)
    cat_summary <- category_summary(slopes_res$slopes, cw)

    if (nrow(cat_summary) == 0) next

    cat_summary[, quadrant := quadrant_from_ref(med_slope, pct_persist)]
    cat_summary[, age_band := ab]
    cat_summary[, population := pop]
    results_all[[paste(pop, ab)]] <- cat_summary

    registry[[paste(pop, ab)]] <- data.table(
      population = pop, age_band = ab,
      x_mid_local = median(cat_summary$med_slope),
      y_mid_local = median(cat_summary$pct_persist),
      x_mid_ref = x_mid_ref, y_mid_ref = y_mid_ref,
      n_categorias = nrow(cat_summary),
      n_pares_persistentes = length(slopes_res$persistent_pairs)
    )
  }
}

clock_by_age <- rbindlist(results_all)
clock_by_age[, age_band := factor(age_band, levels = age_levels)]

registry_dt <- rbindlist(registry)
registry_dt[, age_band := factor(age_band, levels = age_levels)]
registry_dt[, dist_to_ref := sqrt((x_mid_local - x_mid_ref)^2 + ((y_mid_local - y_mid_ref)/100)^2)]

cat("\n=== Stratum median vs reference, by stratum x population ===\n")
setorder(registry_dt, population, age_band)
print(registry_dt)

cat("\n=== Stratum closest to the reference, by population ===\n")
print(registry_dt[, .SD[which.min(dist_to_ref)], by = population])

saveRDS(clock_by_age, "./age_range_comorbidities/biological_clock_by_age_v2.rds")
fwrite(clock_by_age, "./age_range_comorbidities/biological_clock_by_age_v2.csv")
fwrite(registry_dt, "./age_range_comorbidities/biological_clock_reference_registry.csv")
cat("\nSaved: biological_clock_by_age_v2.{rds,csv}, biological_clock_reference_registry.csv, biological_clock_REFERENCE.csv\n")
