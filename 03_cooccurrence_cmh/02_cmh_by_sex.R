#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Non-directional co-occurrence networks by sex and age stratum following Dervic et al. (2024):
# pooled RR and Cochran-Mantel-Haenszel test over calendar periods (RR > 1.5, p < 0.05).
# Usage: Rscript 03_cooccurrence_cmh/02_cmh_by_sex.R

library(data.table)
library(Matrix)

links_dir <- "./dervic_links/"
stats_dir <- "./dervic_links_stratum_stats/"
out_dir   <- "./dervic_cmh_results/"
dir.create(stats_dir, showWarnings = FALSE)
dir.create(out_dir, showWarnings = FALSE)

sexes <- c("F", "M")
age_groups <- 1:10
all_windows  <- list(c(2008,2009), c(2010,2011), c(2012,2013),
                      c(2014,2015), c(2016,2017), c(2018,2018))
excl_2018_windows <- all_windows[1:5]

MIN_CELL <- 4

for (sex in sexes) {
  for (ag in age_groups) {
    for (w in all_windows) {
      y1 <- w[1]; y2 <- w[2]
      infile  <- file.path(links_dir, sprintf("Links_ES_Primary_Sex_%s_Age_%d_Year_%d_%d.csv.gz", sex, ag, y1, y2))
      outfile <- file.path(stats_dir, sprintf("stats_Sex_%s_Age_%d_Year_%d_%d.rds", sex, ag, y1, y2))
      if (!file.exists(infile)) next
      if (file.exists(outfile)) next

      dt <- fread(infile)
      codes <- names(dt)
      Xs <- Matrix(as.matrix(dt), sparse = TRUE)
      rm(dt); gc()

      M <- crossprod(Xs)
      colsum <- Matrix::colSums(Xs)
      n <- nrow(Xs)
      rm(Xs); gc()

      saveRDS(list(M = as.matrix(M), colsum = colsum, n = n, codes = codes), outfile)
      cat(sprintf("Estrato Sex=%s Age=%d Year=%d_%d: n=%d pacientes\n", sex, ag, y1, y2, n))
    }
  }
}

cat("\n========== Check ==========\n")

validate_windows <- excl_2018_windows
sex_val <- "F"; ag_val <- 5

stat_list_val <- lapply(validate_windows, function(w) {
  f <- file.path(stats_dir, sprintf("stats_Sex_%s_Age_%d_Year_%d_%d.rds", sex_val, ag_val, w[1], w[2]))
  if (!file.exists(f)) return(NULL)
  readRDS(f)
})
stat_list_val <- Filter(Negate(is.null), stat_list_val)
codes_val <- stat_list_val[[1]]$codes

test_pairs <- list(c("R10","T14"), c("M79","J00"), c("R51","N39"))

manual_mh_rr <- function(stat_list, i, j) {
  num <- 0; den <- 0
  for (st in stat_list) {
    a <- st$M[i, j]
    n1 <- st$colsum[i]; n1j <- st$colsum[j]; nk <- st$n
    b <- n1 - a; c_ <- n1j - a; d <- nk - a - b - c_
    if (a > MIN_CELL & b > MIN_CELL & c_ > MIN_CELL & d > MIN_CELL) {
      n0 <- nk - n1
      num <- num + a * n0 / nk
      den <- den + c_ * n1 / nk
    }
  }
  num / den
}

manual_mh_test <- function(stat_list, i, j) {
  arrs <- list()
  for (st in stat_list) {
    a <- st$M[i, j]
    n1 <- st$colsum[i]; n1j <- st$colsum[j]; nk <- st$n
    b <- n1 - a; c_ <- n1j - a; d <- nk - a - b - c_
    if (a > MIN_CELL & b > MIN_CELL & c_ > MIN_CELL & d > MIN_CELL) {
      arrs[[length(arrs) + 1]] <- matrix(c(a, c_, b, d), nrow = 2)
    }
  }
  if (length(arrs) < 2) return(NULL)
  arr <- array(unlist(arrs), dim = c(2, 2, length(arrs)))
  mantelhaen.test(arr, correct = FALSE)
}

for (pr in test_pairs) {
  i <- pr[1]; j <- pr[2]
  if (!(i %in% codes_val) || !(j %in% codes_val)) {
    cat(sprintf("Pair %s-%s is not in the code universe.\n", i, j))
    next
  }
  rr_manual <- manual_mh_rr(stat_list_val, i, j)
  test_r    <- manual_mh_test(stat_list_val, i, j)
  cat(sprintf("\nPar %s -> %s:\n", i, j))
  cat(sprintf("  MH-RR (formula manual):     %.4f\n", rr_manual))
  if (!is.null(test_r)) {
    cat(sprintf("  mantelhaen.test() p-valor:   %.6g\n", test_r$p.value))
    cat(sprintf("  mantelhaen.test() common OR:  %.4f  (an OR, not an RR)\n",
                unname(test_r$estimate)))
  }
}

cat("\n>>> Check that the p-values are valid (no NA).\n")
cat(">>> The RR and the R test are not directly comparable (RR vs OR);\n")
cat(">>> the p-values should agree.\n")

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

  num_sum <- matrix(0, p, p)
  den_sum <- matrix(0, p, p)
  a_sum   <- matrix(0, p, p)
  ea_sum  <- matrix(0, p, p)
  var_sum <- matrix(0, p, p)
  n_valid <- matrix(0L, p, p)

  for (st in stat_list) {
    a <- st$M
    colsum <- st$colsum
    nk <- st$n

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

  dimnames(RR) <- list(codes, codes)
  dimnames(pval) <- list(codes, codes)
  dimnames(n_valid) <- list(codes, codes)

  list(codes = codes, RR = RR, p = pval, n_strata_validas = n_valid)
}

results_all  <- list()
results_excl <- list()
for (sex in sexes) {
  for (ag in age_groups) {
    key <- sprintf("%s_%d", sex, ag)
    cat(sprintf("Pooling %s...\n", key))
    results_all[[key]]  <- pool_cmh_vectorized(sex, ag, all_windows)
    results_excl[[key]] <- pool_cmh_vectorized(sex, ag, excl_2018_windows)
  }
}
saveRDS(results_all,  file.path(out_dir, "cmh_pooled_all_windows.rds"))
saveRDS(results_excl, file.path(out_dir, "cmh_pooled_excl_2018.rds"))

extract_significant <- function(res, sex, ag) {
  if (is.null(res)) return(NULL)
  sig_idx <- which(res$RR > 1.5 & res$p < 0.05, arr.ind = TRUE)
  sig_idx <- sig_idx[sig_idx[,1] != sig_idx[,2], , drop = FALSE]
  if (nrow(sig_idx) == 0) return(NULL)
  data.table(
    disease_a = res$codes[sig_idx[,1]],
    disease_b = res$codes[sig_idx[,2]],
    RR = res$RR[sig_idx],
    p  = res$p[sig_idx],
    sex = sex, age_group = ag
  )
}

sig_all <- rbindlist(lapply(names(results_all), function(key) {
  parts <- strsplit(key, "_")[[1]]
  extract_significant(results_all[[key]], parts[1], as.integer(parts[2]))
}))
sig_excl <- rbindlist(lapply(names(results_excl), function(key) {
  parts <- strsplit(key, "_")[[1]]
  extract_significant(results_excl[[key]], parts[1], as.integer(parts[2]))
}))

cat(sprintf("\nSignificant pairs (RR>1.5, p<0.05), all periods:               %d\n", nrow(sig_all)))
cat(sprintf("Significant pairs (RR>1.5, p<0.05), without 2018:             %d\n", nrow(sig_excl)))

fwrite(sig_all,  file.path(out_dir, "dervic_style_significant_all_windows.csv"))
fwrite(sig_excl, file.path(out_dir, "dervic_style_significant_excl_2018.csv"))

cat(sprintf("\nSaved: %s\n", file.path(out_dir, "dervic_style_significant_all_windows.csv")))
cat(sprintf("Saved: %s\n", file.path(out_dir, "dervic_style_significant_excl_2018.csv")))
