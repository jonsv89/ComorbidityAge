#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Robustness of category positions within each age stratum: pair-level bootstrap, leave-one-index-disease-out,
# cluster validity and alternative slope definitions (Supplementary Tables S14-S15; Data 1).
# Usage: Rscript 06_attenuation_timing/05_robustness.R

suppressPackageStartupMessages({
  library(data.table)
  library(cluster)
})

cat("=== Biological clock robustness checks, by age band ===\n\n")

IN_FILE    <- "results_by_age_rr/significant_rr_by_age.csv.gz"
IN_COND    <- "results_by_age_rr/clock_cond_sig_total.csv.gz"
OUT_DIR    <- "age_manuscript_figures_tables/clock_robustness_by_age"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

AGE_LEVELS <- c("0-10","10-20","20-30","30-40","40-50",
                 "50-60","60-70","70-80","80-90","90+")
N_BOOT     <- 1000
MIN_PAIRS_FOR_AXIS <- 5

SIG_FILTER <- quote(lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10)

X_MID_REF <- -0.047
Y_MID_REF <- 25.2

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

assign_quadrant <- function(med_slope, pct_persist, x_mid, y_mid) {
  fcase(
    med_slope <= x_mid & pct_persist >= y_mid, "Late-emerging",
    med_slope >  x_mid & pct_persist >= y_mid, "Chronic progressive",
    med_slope <= x_mid & pct_persist <  y_mid, "Episodic",
    rep(TRUE, length(med_slope)),               "Chronic stable"
  )
}

adj_rand_index <- function(x, y) {
  tab <- table(x, y)
  a    <- sum(choose(tab, 2))
  bsum <- sum(choose(rowSums(tab), 2))
  csum <- sum(choose(colSums(tab), 2))
  n    <- sum(tab)
  expected <- bsum * csum / choose(n, 2)
  maxindex <- (bsum + csum) / 2
  if (maxindex == expected) return(1)
  (a - expected) / (maxindex - expected)
}

cat("=== Loading", IN_FILE, "(X axis) ===\n")
cols_x <- c("disease_a","disease_b","age_band","window","population",
            "RR_shrunk","SE_RR_shrunk","log_RR_shrunk",
            "lfsr","CI_low_RR_shrunk","cases_event")
CUM_W  <- paste0("0_", 1:5)
dat_all <- fread(IN_FILE, select = cols_x)
dat_all <- dat_all[population == "total" & age_band %in% AGE_LEVELS & window %in% CUM_W]
dat_all[, window_type := "cumulative"]
dat_all[, sig := eval(SIG_FILTER)]
dat_all[is.na(sig), sig := FALSE]
cat("  Cumulative rows (combined):", nrow(dat_all), "| sig:", round(100*mean(dat_all$sig),1), "%\n")

cat("=== Loading", IN_COND, "(Y axis) ===\n")
cond_all <- fread(IN_COND)
cond_all <- cond_all[age_band %in% AGE_LEVELS]
cond_all[, sig := as.logical(sig)]
cond_all[, pair := paste(disease_a, disease_b, sep = "_")]
cat("  Conditional rows:", nrow(cond_all), "| sig:", round(100*mean(cond_all$sig),1), "%\n")
cat("  Strata included:", paste(AGE_LEVELS, collapse = ", "), "\n\n")

all_clock       <- list()
all_boot        <- list()
all_loo         <- list()
all_corr        <- list()
all_silhouette  <- list()
all_gap         <- list()
all_ari         <- list()
all_logrr_comp  <- list()
all_logrr_quad  <- list()

for (band in AGE_LEVELS) {
  cat("\n\n#####################################################\n")
  cat("### AGE BAND:", band, "\n")
  cat("#####################################################\n")

  dat_band <- dat_all[age_band == band]

  cumul <- dat_band[window_type == "cumulative"]
  cumul[, window_num := as.integer(gsub("0_","",window))]
  cumul[, pair := paste(disease_a, disease_b, sep = "_")]
  cumul_sig <- cumul[sig == TRUE]

  persistent_pairs <- cumul_sig[, .(n_w = uniqueN(window_num)), by = pair][n_w == 5, pair]
  cat(sprintf("  Persistent pairs (5/5 cumulative windows, sig): %d\n", length(persistent_pairs)))

  rr_traj <- cumul_sig[pair %in% persistent_pairs,
                        .(pair, window_num, RR_shrunk, SE_RR_shrunk, log_RR_shrunk, disease_a)]
  rr_traj[, catA := catname[cate[disease_a]]]

  slopes <- rr_traj[, {
    x <- window_num; y <- RR_shrunk; se <- SE_RR_shrunk
    if (any(is.na(se)) || any(se <= 0) || length(x) < 3) {
      .(slope = NA_real_)
    } else {
      fit <- lm(y ~ x, weights = 1/se^2)
      .(slope = coef(fit)["x"])
    }
  }, by = .(pair, catA, disease_a)]

  traj_by_cat <- slopes[!is.na(catA) & !is.na(slope),
                         .(n_total_slope = .N, med_slope = median(slope)), by = catA]

  cont <- cond_all[age_band == band]
  cat(sprintf("  [diag] sig rate in conditional rows (band %s): %.1f%% TRUE (n=%d)\n",
              band, 100*mean(cont$sig), nrow(cont)))

  pairs_cont4 <- cont[, .(n_w = uniqueN(window)), by = pair][n_w == 4, pair]
  cat(sprintf("  Pairs present in all 4 conditional windows: %d\n", length(pairs_cont4)))
  if (length(pairs_cont4) == 0) {
    cont_wide <- data.table(pair = character(), `1_2` = logical(), `2_3` = logical(),
                             `3_4` = logical(), `4_5` = logical(),
                             disease_a = character(), catA = character())
  } else {
    cont_wide <- dcast(cont[pair %in% pairs_cont4, .(pair, window, sig)],
                        pair ~ window, value.var = "sig")
    cont_wide[, disease_a := gsub("_.+","",pair)]
    cont_wide[, catA := catname[cate[disease_a]]]
  }

  cont_wide[, pattern := fcase(
    (`1_2` == TRUE | `2_3` == TRUE) & (`3_4` == FALSE & `4_5` == FALSE),
    "Early only (risk fades)",
    (`1_2` == TRUE | `2_3` == TRUE) & (`3_4` == TRUE  | `4_5` == TRUE),
    "Persistent conditional risk",
    (`1_2` == FALSE & `2_3` == FALSE) & (`3_4` == TRUE | `4_5` == TRUE),
    "Late emerging risk",
    rep(TRUE, .N),
    "Not significant"
  )]

  pat_by_cat <- cont_wide[!is.na(catA) & !is.na(pattern),
                           .(n_total_pat = .N,
                             pct_persist = mean(pattern == "Persistent conditional risk") * 100),
                           by = catA]

  clock_2d <- merge(traj_by_cat, pat_by_cat, by = "catA")
  if (nrow(clock_2d) < 4) {
    cat("  SKIP band", band, "-- fewer than 4 categories with data on both axes, no clock possible.\n")
    next
  }
  x_mid <- X_MID_REF
  y_mid <- Y_MID_REF
  clock_2d[, quadrant := assign_quadrant(med_slope, pct_persist, x_mid, y_mid)]
  clock_2d[, low_n_flag := n_total_slope < MIN_PAIRS_FOR_AXIS | n_total_pat < MIN_PAIRS_FOR_AXIS]
  clock_2d[, age_band := band]
  clock_2d[, dist_to_ref := sqrt((med_slope - X_MID_REF)^2 + (pct_persist - Y_MID_REF)^2)]

  cat(sprintf("  n categories with a clock position: %d | fixed ref x_mid=%.3f y_mid=%.1f\n",
              nrow(clock_2d), x_mid, y_mid))
  print(clock_2d[order(quadrant, -med_slope),
                  .(catA, n_total_slope, n_total_pat, med_slope = round(med_slope,4),
                    pct_persist = round(pct_persist,1), quadrant, low_n_flag)])

  all_clock[[band]] <- clock_2d

  cats <- sort(unique(clock_2d$catA))
  n_cats <- length(cats)

  cat("\n  --- Check 1: bootstrap (", N_BOOT, "replicates) ---\n")
  set.seed(42)
  slopes_src  <- slopes[!is.na(slope) & !is.na(catA), .(catA, slope)]
  persist_cnt <- cont_wide[!is.na(catA),
                            .(n = .N, k = sum(pattern == "Persistent conditional risk")),
                            by = catA]
  slopes_list <- split(slopes_src$slope, slopes_src$catA)

  boot_one <- function() {
    rbindlist(lapply(cats, function(cat_i) {
      s <- slopes_list[[cat_i]]
      pc <- persist_cnt[catA == cat_i]
      data.table(
        catA = cat_i,
        med_slope = if (length(s) >= 1) median(sample(s, length(s), replace = TRUE)) else NA_real_,
        pct_persist = if (nrow(pc) == 1 && pc$n >= 1) rbinom(1, pc$n, pc$k / pc$n) / pc$n * 100 else NA_real_
      )
    }))
  }
  boot_results <- rbindlist(lapply(seq_len(N_BOOT), function(i) {
    res <- boot_one(); res[, replicate := i]; res
  }))

  boot_summary <- boot_results[, {
    quad <- assign_quadrant(med_slope, pct_persist, x_mid, y_mid)
    orig_quad <- clock_2d[catA == .BY$catA, quadrant]
    if (length(orig_quad) == 0) orig_quad <- NA_character_
    .(slope_lo = quantile(med_slope, 0.025, na.rm=TRUE), slope_hi = quantile(med_slope, 0.975, na.rm=TRUE),
      persist_lo = quantile(pct_persist, 0.025, na.rm=TRUE), persist_hi = quantile(pct_persist, 0.975, na.rm=TRUE),
      quadrant_retention = mean(quad == orig_quad, na.rm = TRUE) * 100,
      original_quadrant = orig_quad[1])
  }, by = catA]
  boot_summary[, age_band := band]
  cat("  median quadrant retention across categories:",
      round(median(boot_summary$quadrant_retention), 1), "%\n")
  all_boot[[band]] <- boot_summary

  cat("  --- Check 2: leave-one-index-disease-out ---\n")
  all_diseases_by_cat <- rbind(
    slopes[!is.na(catA),    .(catA, disease_a)],
    cont_wide[!is.na(catA), .(catA, disease_a)]
  )[, .(diseases = list(unique(disease_a))), by = catA]

  pat_dis <- cont_wide[!is.na(catA), .(n = .N, k = sum(pattern == "Persistent conditional risk")),
                        by = .(catA, disease_a)]
  loo_results <- rbindlist(lapply(seq_len(nrow(all_diseases_by_cat)), function(i) {
    cat_i <- all_diseases_by_cat$catA[i]
    dis_i <- all_diseases_by_cat$diseases[[i]]
    sl_c  <- slopes[catA == cat_i, .(disease_a, slope)]
    pd_c  <- pat_dis[catA == cat_i]
    n_tot <- sum(pd_c$n); k_tot <- sum(pd_c$k)
    rbindlist(lapply(dis_i, function(d) {
      s_sub <- sl_c[disease_a != d, slope]
      n_sub <- n_tot - sum(pd_c[disease_a == d, n])
      k_sub <- k_tot - sum(pd_c[disease_a == d, k])
      if (length(s_sub) < 3 || n_sub < 3) return(NULL)
      data.table(catA = cat_i, left_out = d,
                 med_slope = median(s_sub, na.rm = TRUE),
                 pct_persist = k_sub / n_sub * 100)
    }))
  }))

  if (nrow(loo_results) == 0) {
    cat("  SKIP LOO for band", band, "-- no category had enough pairs to drop one disease.\n")
  } else {
    loo_results[, quadrant_loo := assign_quadrant(med_slope, pct_persist, x_mid, y_mid)]
    loo_results <- merge(loo_results, clock_2d[, .(catA, original_quadrant = quadrant)], by = "catA")
    loo_summary <- loo_results[, .(
      n_diseases = .N,
      quadrant_retention = mean(quadrant_loo == original_quadrant) * 100,
      original_quadrant = first(original_quadrant),
      most_influential = left_out[which.max(abs(med_slope - median(med_slope)))]
    ), by = catA][order(-quadrant_retention)]
    loo_summary[, age_band := band]
    cat("  median LOO quadrant retention across categories:",
        round(median(loo_summary$quadrant_retention), 1), "%\n")
    all_loo[[band]] <- loo_summary
  }

  cat("  --- Check 3: cluster validity ---\n")
  X <- clock_2d[, .(med_slope, pct_persist)]

  sd_slope   <- sd(X$med_slope)
  sd_persist <- sd(X$pct_persist)
  degenerate_axis <- (is.na(sd_slope) || sd_slope == 0 || is.na(sd_persist) || sd_persist == 0)
  if (degenerate_axis) {
    cat(sprintf("    SKIP Check 3 for band %s -- no variance in %s across categories ",
                band, if (sd_persist == 0) "pct_persist" else "med_slope"),
        "(every category has the same value; scaling/clustering is undefined). ",
        "Likely a low-power artefact given the small n_total_pat values in this band -- ",
        "flag for the same caution already applied to 80-90/90+.\n", sep = "")
  } else {
    X_scaled <- scale(X)
    rownames(X_scaled) <- clock_2d$catA

    ct_pearson  <- cor.test(clock_2d$med_slope, clock_2d$pct_persist, method = "pearson")
    ct_spearman <- suppressWarnings(cor.test(clock_2d$med_slope, clock_2d$pct_persist, method = "spearman"))
    cor_summary <- data.table(
      age_band = band,
      method   = c("Pearson","Spearman"),
      estimate = c(unname(ct_pearson$estimate), unname(ct_spearman$estimate)),
      ci_low   = c(ct_pearson$conf.int[1], NA),
      ci_high  = c(ct_pearson$conf.int[2], NA),
      p_value  = c(ct_pearson$p.value, ct_spearman$p.value)
    )
    all_corr[[band]] <- cor_summary

    K_MAX <- min(8, n_cats - 1)
    if (K_MAX >= 2) {
    d_scaled <- dist(X_scaled)
    set.seed(42)
    sil_by_k <- rbindlist(lapply(2:K_MAX, function(k) {
      km <- kmeans(X_scaled, centers = k, nstart = 50, iter.max = 100)
      sil <- silhouette(km$cluster, d_scaled)
      data.table(age_band = band, k = k, mean_silhouette_width = mean(sil[, "sil_width"]))
    }))
    all_silhouette[[band]] <- sil_by_k
    cat("    best k by silhouette:", sil_by_k$k[which.max(sil_by_k$mean_silhouette_width)], "\n")

    set.seed(42)
    gap_km <- tryCatch(
      clusGap(X_scaled, FUNcluster = function(x, k) kmeans(x, centers = k, nstart = 50),
              K.max = K_MAX, B = 500),
      error = function(e) NULL
    )
    if (!is.null(gap_km)) {
      best_k_gap <- maxSE(gap_km$Tab[, "gap"], gap_km$Tab[, "SE.sim"], method = "Tibs2001SEmax")
      gap_table <- as.data.table(gap_km$Tab); gap_table[, k := 1:.N]; gap_table[, age_band := band]
      gap_table[, best_k := best_k_gap]
      all_gap[[band]] <- gap_table
      cat("    optimal k by gap statistic:", best_k_gap,
          if (best_k_gap == 1) "(no discrete clusters supported)" else "", "\n")
    }
  } else {
    cat("    SKIP silhouette/gap for band", band, "-- too few categories with a clock position (",
        n_cats, ").\n")
  }

  if (n_cats >= 5) {
    X_raw <- as.matrix(X); rownames(X_raw) <- clock_2d$catA
    set.seed(42)
    cl_original      <- clock_2d$quadrant
    cl_kmeans_scaled <- kmeans(X_scaled, centers = 4, nstart = 50)$cluster
    cl_kmeans_raw    <- kmeans(X_raw,    centers = 4, nstart = 50)$cluster
    cl_hclust_ward   <- cutree(hclust(dist(X_scaled), method = "ward.D2"), k = 4)
    cl_pam_manhattan <- pam(X_scaled, k = 4, metric = "manhattan")$clustering

    cluster_specs <- list(
      "Fixed-reference classification (published)" = cl_original,
      "K-means, scaled, Euclidean"                 = cl_kmeans_scaled,
      "K-means, raw, Euclidean"                     = cl_kmeans_raw,
      "Hierarchical (Ward), scaled"                 = cl_hclust_ward,
      "PAM, scaled, Manhattan"                      = cl_pam_manhattan
    )
    ari_vs_original <- data.table(
      age_band = band,
      specification = names(cluster_specs),
      ARI_vs_fixed_ref = sapply(cluster_specs, adj_rand_index, y = cl_original)
    )
    all_ari[[band]] <- ari_vs_original
  } else {
    cat("    SKIP k=4 ARI comparison for band", band, "-- fewer than 5 categories.\n")
  }
  }

  cat("  --- Check 4: log-RR scale / nested-window check ---\n")
  slopes_log <- rr_traj[, {
    x <- window_num; y <- log_RR_shrunk
    se <- SE_RR_shrunk / RR_shrunk
    if (any(is.na(se)) || any(se <= 0) || length(x) < 3) {
      .(slope_log = NA_real_)
    } else {
      fit <- lm(y ~ x, weights = 1/se^2)
      .(slope_log = coef(fit)["x"])
    }
  }, by = .(pair, catA)]

  wide_traj <- dcast(rr_traj, pair + catA ~ window_num, value.var = c("log_RR_shrunk", "SE_RR_shrunk"))
  needed_cols <- c("log_RR_shrunk_1","log_RR_shrunk_5","SE_RR_shrunk_1","SE_RR_shrunk_5")
  if (all(needed_cols %in% names(wide_traj))) {
    setnames(wide_traj, needed_cols, c("logRR_w1","logRR_w5","SE_w1","SE_w5"))
    wide_traj[, twopoint_atten := logRR_w5 - logRR_w1]

    cat_raw <- slopes[!is.na(catA) & !is.na(slope), .(med_slope_raw = median(slope)), by = catA]
    cat_log <- slopes_log[!is.na(catA) & !is.na(slope_log), .(med_slope_log = median(slope_log)), by = catA]
    cat_2pt <- wide_traj[!is.na(catA) & !is.na(twopoint_atten), .(med_2pt = median(twopoint_atten)), by = catA]

    comp <- merge(cat_raw, cat_log, by = "catA")
    comp <- merge(comp, cat_2pt, by = "catA")
    if (nrow(comp) >= 3) {
      comp[, rank_raw := rank(med_slope_raw)]
      comp[, rank_log := rank(med_slope_log)]
      comp[, rank_2pt := rank(med_2pt)]
      comp[, age_band := band]

      rho_raw_log <- cor(comp$med_slope_raw, comp$med_slope_log, method = "spearman")
      rho_log_2pt <- cor(comp$med_slope_log, comp$med_2pt, method = "spearman")
      rho_raw_2pt <- cor(comp$med_slope_raw, comp$med_2pt, method = "spearman")
      cat(sprintf("    Spearman raw-vs-log=%.3f  log-vs-2pt=%.3f  raw-vs-2pt=%.3f\n",
                  rho_raw_log, rho_log_2pt, rho_raw_2pt))
      all_logrr_comp[[band]] <- comp

      clock_orig <- merge(comp[, .(catA, med_slope_raw)], pat_by_cat[, .(catA, pct_persist)], by = "catA")
      x_mid_orig <- median(clock_orig$med_slope_raw)
      clock_orig[, quadrant_orig := assign_quadrant(med_slope_raw, pct_persist, x_mid_orig, y_mid)]

      clock_2pt <- merge(comp[, .(catA, med_2pt)], pat_by_cat[, .(catA, pct_persist)], by = "catA")
      x_mid_2pt <- median(clock_2pt$med_2pt)
      clock_2pt[, quadrant_2pt := assign_quadrant(med_2pt, pct_persist, x_mid_2pt, y_mid)]

      quad_compare <- merge(clock_orig[, .(catA, quadrant_orig)], clock_2pt[, .(catA, quadrant_2pt)], by = "catA")
      quad_compare[, same := quadrant_orig == quadrant_2pt]
      quad_compare[, age_band := band]
      cat(sprintf("    quadrant unchanged (5-pt raw vs. nesting-free 2-pt): %d/%d (%.1f%%)\n",
                  sum(quad_compare$same), nrow(quad_compare), 100*mean(quad_compare$same)))
      all_logrr_quad[[band]] <- quad_compare
    } else {
      cat("    SKIP log-RR comparison for band", band, "-- fewer than 3 categories with all 3 measures.\n")
    }
  } else {
    cat("    SKIP two-point measure for band", band, "-- window 1 or window 5 missing after filtering.\n")
  }
}

cat("\n\n=== Saving outputs to", OUT_DIR, "===\n")

save_if_any <- function(lst, fname) {
  if (length(lst) == 0) { cat("  (nothing to save for", fname, ")\n"); return(invisible(NULL)) }
  out <- rbindlist(lst, use.names = TRUE, fill = TRUE)
  fwrite(out, file.path(OUT_DIR, fname))
  cat("  Saved:", fname, "(", nrow(out), "rows )\n")
}

save_if_any(all_clock,      "clock_2d_by_age.csv")
save_if_any(all_boot,       "bootstrap_quadrant_retention_by_age.csv")
save_if_any(all_loo,        "loo_quadrant_retention_by_age.csv")
save_if_any(all_corr,       "axis_correlation_by_age.csv")
save_if_any(all_silhouette, "silhouette_by_k_by_age.csv")
save_if_any(all_gap,        "gap_statistic_by_age.csv")
save_if_any(all_ari,        "ari_vs_fixed_ref_by_age.csv")
save_if_any(all_logrr_comp, "logrr_slope_comparison_by_age.csv")
save_if_any(all_logrr_quad, "logrr_quadrant_comparison_by_age.csv")

cat("\n=== Done ===\n")
