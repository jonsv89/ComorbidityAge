#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Co-occurrence network of the combined population, from the per-stratum statistics of 02_cmh_by_sex.R.
# Usage: Rscript 03_cooccurrence_cmh/03_cmh_combined.R

library(data.table)
library(Matrix)

stats_dir <- "./dervic_links_stratum_stats/"
out_dir   <- "./dervic_cmh_results/"

age_groups <- 1:10
all_windows       <- list(c(2008,2009), c(2010,2011), c(2012,2013),
                           c(2014,2015), c(2016,2017), c(2018,2018))
excl_2018_windows <- all_windows[1:5]
MIN_CELL <- 4

for (ag in age_groups) {
  for (w in all_windows) {
    outfile <- file.path(stats_dir, sprintf("stats_Sex_Total_Age_%d_Year_%d_%d.rds", ag, w[1], w[2]))
    if (file.exists(outfile)) next

    fF <- file.path(stats_dir, sprintf("stats_Sex_F_Age_%d_Year_%d_%d.rds", ag, w[1], w[2]))
    fM <- file.path(stats_dir, sprintf("stats_Sex_M_Age_%d_Year_%d_%d.rds", ag, w[1], w[2]))
    stF <- if (file.exists(fF)) readRDS(fF) else NULL
    stM <- if (file.exists(fM)) readRDS(fM) else NULL
    if (is.null(stF) && is.null(stM)) next

    combined <- if (is.null(stF)) stM else if (is.null(stM)) stF else
      list(M = stF$M + stM$M, colsum = stF$colsum + stM$colsum,
           n = stF$n + stM$n, codes = stF$codes)

    saveRDS(combined, outfile)
    cat(sprintf("Combinado Age=%d Year=%d_%d: n=%d\n", ag, w[1], w[2], combined$n))
  }
}

pool_cmh_vectorized <- function(sex, ag, windows_subset) {
  stat_list <- lapply(windows_subset, function(w) {
    f <- file.path(stats_dir, sprintf("stats_Sex_%s_Age_%d_Year_%d_%d.rds", sex, ag, w[1], w[2]))
    if (!file.exists(f)) return(NULL)
    readRDS(f)
  })
  stat_list <- Filter(Negate(is.null), stat_list)
  if (length(stat_list) < 2) return(NULL)

  codes <- stat_list[[1]]$codes
  p <- length(codes)

  num_sum <- matrix(0, p, p); den_sum <- matrix(0, p, p)
  a_sum <- matrix(0, p, p); ea_sum <- matrix(0, p, p); var_sum <- matrix(0, p, p)
  n_valid <- matrix(0L, p, p)

  for (st in stat_list) {
    a <- st$M; colsum <- st$colsum; nk <- st$n

    b <- sweep(-a, 1, colsum, "+")
    c_mat <- matrix(colsum, nrow = p, ncol = p, byrow = TRUE) - a
    d <- nk - a - b - c_mat

    valid <- (a > MIN_CELL) & (b > MIN_CELL) & (c_mat > MIN_CELL) & (d > MIN_CELL)

    n0 <- nk - colsum
    num_k <- a * (n0 / nk)
    den_k <- c_mat * (colsum / nk)

    u <- colsum * (nk - colsum)
    ea_k  <- outer(colsum, colsum) / nk
    var_k <- outer(u, u) / (nk^2 * (nk - 1))

    num_sum[valid] <- num_sum[valid] + num_k[valid]
    den_sum[valid] <- den_sum[valid] + den_k[valid]
    a_sum[valid]   <- a_sum[valid] + a[valid]
    ea_sum[valid]  <- ea_sum[valid] + ea_k[valid]
    var_sum[valid] <- var_sum[valid] + var_k[valid]
    n_valid[valid] <- n_valid[valid] + 1L
  }

  RR <- num_sum / den_sum
  chi2 <- (a_sum - ea_sum)^2 / var_sum
  pval <- pchisq(chi2, df = 1, lower.tail = FALSE)
  dimnames(RR) <- list(codes, codes); dimnames(pval) <- list(codes, codes)
  list(codes = codes, RR = RR, p = pval, n_strata_validas = n_valid)
}

extract_significant <- function(res, ag) {
  if (is.null(res)) return(NULL)
  sig_idx <- which(res$RR > 1.5 & res$p < 0.05, arr.ind = TRUE)
  sig_idx <- sig_idx[sig_idx[,1] != sig_idx[,2], , drop = FALSE]
  if (nrow(sig_idx) == 0) return(NULL)
  data.table(disease_a = res$codes[sig_idx[,1]], disease_b = res$codes[sig_idx[,2]],
             RR = res$RR[sig_idx], p = res$p[sig_idx], age_group = ag)
}

results_total <- lapply(age_groups, function(ag) pool_cmh_vectorized("Total", ag, all_windows))
names(results_total) <- age_groups
saveRDS(results_total, file.path(out_dir, "cmh_pooled_all_windows_total.rds"))

sig_total <- rbindlist(lapply(age_groups, function(ag) extract_significant(results_total[[ag]], ag)))
fwrite(sig_total, file.path(out_dir, "dervic_style_significant_all_windows_total.csv"))
cat(sprintf("\nSignificant pairs, combined population: %d\n", nrow(sig_total)))
