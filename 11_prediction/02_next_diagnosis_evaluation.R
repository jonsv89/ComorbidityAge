#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Out-of-sample prediction of subsequent diagnoses, step 2: evaluation in the test half of the individuals.
#
# Every index point (first recorded diagnosis A, at least `horizon` years before the end of the study) of a
# test individual is scored. Candidates are the diagnoses not yet recorded; the targets are the diagnoses
# first recorded in the next `horizon` years. Models (probability of a new B after A, age stratum k of A):
#   M0  baseline probability of B, all ages
#   M1  baseline probability of B in stratum k
#   M2  pooled network: P(B | A) estimated over all ages
#   M3  pooled network scaled by the baseline of stratum k: lift(A -> B) pooled x baseline of B in k
#   M5  diagnostic only: in-sample frequency of each target in the test points of the stratum
#   M4  age-specific network: P(B | A, k), shrunk towards M3 (pseudo-count `shrink`), so that it only departs
#       from the pooled model where the stratum has evidence of its own
# All are estimated on the training half only; M0-M2 and the pooled terms use the same pseudo-count. M4 against M2 asks whether conditioning on age helps; M4 against M3 whether it
# helps beyond the change of baseline incidence with age. Metrics per index point: area under the ROC curve
# of the targets against the other candidates, and for the first diagnosis recorded after A (the next one)
# hit at 10 and reciprocal rank. Confidence intervals come from a bootstrap over individuals.
#
# Usage: Rscript 11_prediction/02_next_diagnosis_evaluation.R --out prediction_next_dx
# Sensitivity to the shrinkage constant (same split and same sampled points, different output files):
#        Rscript 11_prediction/02_next_diagnosis_evaluation.R --out prediction_next_dx --shrink 5 --tag _shrink5

suppressPackageStartupMessages({library(data.table); library(ggplot2)})
args <- commandArgs(trailingOnly = TRUE)
get <- function(flag, default) { i <- match(flag, args); if (is.na(i)) default else args[i + 1] }
OUT    <- get("--out", "prediction_next_dx")
SHRINK <- as.numeric(get("--shrink", "20"))
TAG    <- get("--tag", "")          # suffix of the output files, to compare several values of --shrink
MAXPTS <- as.integer(get("--max_points", "20000"))
NBOOT  <- as.integer(get("--n_boot", "200"))
SEED   <- as.integer(get("--seed", "123"))
set.seed(SEED)
setDTthreads(1)
AGE_LAB <- c("0-9", "10-19", "20-29", "30-39", "40-49", "50-59", "60-69", "70-79", "80-89", "90+")
K <- 10L

cnt <- readRDS(file.path(OUT, "train_counts.rds"))
nA <- cnt$n_A; pairs <- cnt$pairs; HZ <- cnt$horizon
vocab <- readRDS(file.path(OUT, "vocabulary.rds")); V <- length(vocab)
te <- readRDS(file.path(OUT, "test_events.rds"))
cidx <- function(x) match(x, vocab)

NIDX <- numeric(K); tmp <- nA[, .(N = sum(n_A)), by = k]; NIDX[tmp$k + 1L] <- tmp$N
NB <- matrix(0, K, V); NB[cbind(nA$k + 1L, cidx(nA$A))] <- nA$n_A
ab <- pairs[, .(aft = sum(n_after), bef = sum(n_before)), by = .(B, k)]
AFT <- matrix(0, K, V); BEF <- matrix(0, K, V)
AFT[cbind(ab$k + 1L, cidx(ab$B))] <- ab$aft
BEF[cbind(ab$k + 1L, cidx(ab$B))] <- ab$bef
RISK <- sweep(-NB, 1, NIDX, "+") - BEF
Bk <- AFT / pmax(RISK, 1)
Bpool <- colSums(AFT) / pmax(sum(NIDX) - colSums(NB) - colSums(BEF), 1)

pairs_pool <- pairs[, .(aft = sum(n_after), bef = sum(n_before)), by = .(A, B)]
nA_pool <- nA[, .(n = sum(n_A)), by = A]
setkey(pairs, A, k); setkey(pairs_pool, A); setkey(nA, A, k); setkey(nA_pool, A)

score_vectors <- function(a0, k0) {
  nAk <- nA[.(a0, k0), n_A]
  pr <- pairs[.(a0, k0), nomatch = NULL]
  aft <- bef <- numeric(V); ii <- cidx(pr$B); aft[ii] <- pr$n_after; bef[ii] <- pr$n_before
  pp <- pairs_pool[.(a0), nomatch = NULL]
  aft2 <- bef2 <- numeric(V); jj <- cidx(pp$B); aft2[jj] <- pp$aft; bef2[jj] <- pp$bef
  p_pool <- (aft2 + SHRINK * Bpool) / (nA_pool[.(a0), n] - bef2 + SHRINK)
  lift <- ifelse(Bpool > 0, p_pool / Bpool, 1)
  p3 <- pmin(1, lift * Bk[k0 + 1L, ])
  p_age <- (aft + SHRINK * p3) / (nAk - bef + SHRINK)
  rbind(M0 = Bpool, M1 = Bk[k0 + 1L, ], M2 = p_pool, M3 = p3, M4 = p_age)
}

pts <- te[elig == TRUE]
pts <- pts[, .SD[sample.int(.N, min(.N, MAXPTS))], by = k]
pts[, pid := .I]
setnames(pts, c("cod", "dat"), c("A", "dA"))
j <- merge(pts[, .(pid, idp, A, dA, k)], te[, .(idp, B = cod, dB = dat)], by = "idp", allow.cartesian = TRUE)
j[, gap := as.numeric(dB - dA)]
hist <- j[gap <= 0, .(h = list(cidx(B))), by = pid]
targ <- j[gap > 0 & gap <= HZ * 365.25, .(t = list(cidx(B)), nx = list(cidx(B)[gap == min(gap)])), by = pid]
pts <- merge(merge(pts[, .(pid, idp, A, k)], hist, by = "pid"), targ, by = "pid")
pts <- pts[order(A, k)]
cat(sprintf("Index points scored: %s (with at least one new diagnosis in %g years; sampled up to %d per stratum)\n",
            format(nrow(pts), big.mark = ","), HZ, MAXPTS))

mods <- paste0("M", 0:5)
NM <- length(mods)
# M5 is a diagnostic, not a model: the frequency of each diagnosis as a target in the scored test points of
# the stratum (in sample), the best any baseline by age can do. It must be clearly above M1.
OR <- matrix(0, K, V)
for (kk in 0:(K - 1)) {
  sub <- pts[k == kk]
  if (nrow(sub) == 0) next
  OR[kk + 1L, ] <- tabulate(unlist(sub$t), V) / pmax(nrow(sub) - tabulate(unlist(sub$h), V), 1)
}
res <- matrix(NA_real_, nrow(pts), 3 * NM)
info <- matrix(NA_real_, nrow(pts), 3, dimnames = list(NULL, c("n_targets", "n_other", "n_candidates")))
cur <- ""; S <- NULL
for (i in seq_len(nrow(pts))) {
  key <- paste(pts$A[i], pts$k[i])
  if (key != cur) { S <- rbind(score_vectors(pts$A[i], pts$k[i]), M5 = OR[pts$k[i] + 1L, ]); cur <- key }
  m <- rep(TRUE, V); m[pts$h[[i]]] <- FALSE; cand <- which(m)
  yt <- !is.na(match(cand, pts$t[[i]])); yn <- !is.na(match(cand, pts$nx[[i]]))
  nT <- sum(yt); nN <- length(cand) - nT
  info[i, ] <- c(nT, nN, length(cand))
  if (nT == 0 || nN == 0) next
  for (mm in seq_len(NM)) {
    r <- rank(S[mm, cand])
    best <- min(length(cand) + 1 - r[yn])
    res[i, mm]          <- (sum(r[yt]) - nT * (nT + 1) / 2) / (as.numeric(nT) * nN)
    res[i, NM + mm]     <- as.numeric(best <= 10)
    res[i, 2 * NM + mm] <- 1 / best
  }
  if (i %% 50000 == 0) cat(sprintf("  %d / %d\n", i, nrow(pts)))
}
colnames(res) <- c(paste0("auc_", mods), paste0("hit10_", mods), paste0("mrr_", mods))

bad <- which(rowSums(res[, 1:NM] < 0 | res[, 1:NM] > 1, na.rm = TRUE) > 0 | rowSums(!is.finite(res[, 1:NM]) & !is.na(res[, 1:NM])) > 0)
cat(sprintf("Index points with an AUC outside [0, 1]: %d of %d\n", length(bad), nrow(pts)))
if (length(bad) > 0) {
  print(head(cbind(pts[bad, .(A, k)], info[bad, , drop = FALSE], round(res[bad, 1:5, drop = FALSE], 3)), 15))
  res[bad, ] <- NA
}
cat(sprintf("Index points with an undefined AUC (no candidate or no target): %d\n", sum(is.na(res[, 1]))))
cat("Stratum codes among scored points (k):", paste(names(table(pts$k, useNA = "ifany")), collapse = " "), "\n")
cat("Summary of the point-level AUC of M1 (all points):\n"); print(summary(res[, 2]))
chk <- sample(which(!is.na(res[, 2])), min(200, sum(!is.na(res[, 2]))))
dif <- vapply(chk, function(i) {
  m <- rep(TRUE, V); m[pts$h[[i]]] <- FALSE; cand <- which(m)
  yt <- !is.na(match(cand, pts$t[[i]])); sc <- score_vectors(pts$A[i], pts$k[i])["M1", cand]
  pos <- sc[yt]; neg <- sc[!yt]
  brute <- (sum(outer(pos, neg, ">")) + 0.5 * sum(outer(pos, neg, "=="))) / (length(pos) * length(neg))
  abs(brute - res[i, 2]) }, numeric(1))
cat(sprintf("Brute-force check of the AUC on %d random points: maximum difference %.2e\n", length(chk), max(dif)))
cat("Example index points (no individual identifiers; target codes not listed):\n")
set.seed(SEED)
for (i in sample.int(nrow(pts), 3)) {
  S <- rbind(score_vectors(pts$A[i], pts$k[i]), M5 = OR[pts$k[i] + 1L, ])
  m <- rep(TRUE, V); m[pts$h[[i]]] <- FALSE; cand <- which(m)
  top <- function(v) paste(vocab[cand[order(-S[v, cand])][1:5]], collapse = " ")
  cat(sprintf("  A=%s stratum=%s, %d targets (not listed); top 5 M1: %s; top 5 M4: %s; top 5 M5: %s; of the top 5 of M1 / M4 / M5 that are targets: %d / %d / %d\n",
              pts$A[i], AGE_LAB[pts$k[i] + 1L], length(pts$t[[i]]), top("M1"), top("M4"), top("M5"),
              sum(vocab[cand[order(-S["M1", cand])][1:5]] %in% vocab[pts$t[[i]]]),
              sum(vocab[cand[order(-S["M4", cand])][1:5]] %in% vocab[pts$t[[i]]]),
              sum(vocab[cand[order(-S["M5", cand])][1:5]] %in% vocab[pts$t[[i]]])))
}

pt <- cbind(pts[, .(idp, k)], as.data.table(res))
cat("Point-level AUC of M1 and M4 by stratum (idp class:", class(pt$idp), "):\n")
print(pt[, .(points = .N, mean_M1 = mean(auc_M1, na.rm = TRUE), min_M1 = min(auc_M1, na.rm = TRUE),
             max_M1 = max(auc_M1, na.rm = TRUE), mean_M4 = mean(auc_M4, na.rm = TRUE), n_na = sum(is.na(auc_M1))), by = k][order(k)])
for (m in c("auc", "hit10", "mrr")) {
  pt[[paste0("d_", m, "_M4_M2")]] <- pt[[paste0(m, "_M4")]] - pt[[paste0(m, "_M2")]]
  pt[[paste0("d_", m, "_M4_M3")]] <- pt[[paste0(m, "_M4")]] - pt[[paste0(m, "_M3")]]
  pt[[paste0("d_", m, "_M4_M1")]] <- pt[[paste0(m, "_M4")]] - pt[[paste0(m, "_M1")]]
  pt[[paste0("d_", m, "_M3_M1")]] <- pt[[paste0(m, "_M3")]] - pt[[paste0(m, "_M1")]]
  pt[[paste0("d_", m, "_M2_M1")]] <- pt[[paste0(m, "_M2")]] - pt[[paste0(m, "_M1")]]
}
cols <- setdiff(names(pt), c("idp", "k"))

summarise <- function(d, label) {
  # Per-individual means with base R (rowsum): data.table's grouped mean returned corrupted values with threads.
  X <- as.matrix(d[, ..cols]); okx <- !is.na(X); X[!okx] <- 0
  g <- as.character(d$idp)
  sm <- rowsum(X, g, reorder = FALSE); nn <- rowsum(okx * 1, g, reorder = FALSE)
  PP <- sm / nn; PP[nn == 0] <- NA
  pp <- data.table(idp = rownames(PP), as.data.table(PP))
  rg <- range(pp$auc_M1, na.rm = TRUE)
  if (rg[1] < 0 || rg[2] > 1) {
    cat(sprintf("  WARNING stratum %s: per-individual AUC of M1 ranges %g to %g\n", label, rg[1], rg[2]))
    off <- pp[auc_M1 < 0 | auc_M1 > 1][order(-abs(auc_M1))][1:min(5, .N)]
    for (z in seq_len(nrow(off))) {
      dd <- d[idp == off$idp[z], .(k, auc_M0, auc_M1, auc_M4)]
      cat(sprintf("    individual with per-individual AUC(M1) = %g, %d points; point-level AUC(M1): %s; strata: %s\n",
                  off$auc_M1[z], nrow(dd), paste(signif(dd$auc_M1, 4), collapse = " "), paste(dd$k, collapse = " ")))
    }
  }
  M <- as.matrix(pp[, ..cols]); n <- nrow(M)
  stopifnot(all(M[, grepl("^(auc|hit10|mrr)_", cols)] >= 0 & M[, grepl("^(auc|hit10|mrr)_", cols)] <= 1, na.rm = TRUE))
  bs <- replicate(NBOOT, colMeans(M[sample.int(n, n, TRUE), , drop = FALSE], na.rm = TRUE))
  data.table(stratum = label, measure = cols, n_individuals = n, n_points = nrow(d),
             mean = colMeans(M, na.rm = TRUE), lo = apply(bs, 1, quantile, 0.025, na.rm = TRUE),
             hi = apply(bs, 1, quantile, 0.975, na.rm = TRUE))
}
out <- rbindlist(c(lapply(0:(K - 1), function(kk) if (any(pt$k == kk)) summarise(pt[k == kk], AGE_LAB[kk + 1L]) else NULL),
                   list(summarise(pt, "All"))))
out[, metric := sub("_.*", "", sub("^d_", "", measure))]
out[, kind := fifelse(grepl("^d_", measure), "difference", "model")]
out[, model := fifelse(kind == "model", sub("^[a-z0-9]+_", "", measure), sub("^d_[a-z0-9]+_", "", measure))]
out[, measure := NULL]
setcolorder(out, c("stratum", "kind", "metric", "model", "mean", "lo", "hi", "n_individuals", "n_points"))
fwrite(out, file.path(OUT, paste0("next_dx_results", TAG, ".csv")))

print(out[stratum == "All" & metric == "auc"], digits = 4)

lv <- c(AGE_LAB, "All")
a <- out[kind == "model" & metric == "auc"]; a[, stratum := factor(stratum, lv)]
d <- out[kind == "difference" & metric == "auc" & model %in% c("M4_M2", "M4_M3")]; d[, stratum := factor(stratum, lv)]
d[, comparison := fifelse(model == "M4_M2", "age-specific vs pooled network", "age-specific vs pooled network x age baseline")]
g1 <- ggplot(a, aes(stratum, mean, colour = model, group = model)) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(0.5), size = 0.25) +
  labs(x = "Age stratum of the index diagnosis", y = "AUC, new diagnoses within 5 years") + theme_bw(9)
g2 <- ggplot(d, aes(stratum, mean, colour = comparison)) + geom_hline(yintercept = 0, linetype = 2) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(0.5), size = 0.25) +
  labs(x = "Age stratum of the index diagnosis", y = "Difference in AUC") + theme_bw(9)
ggsave(file.path(OUT, paste0("next_dx_auc_models", TAG, ".png")), g1, width = 7, height = 3.5, dpi = 200)
ggsave(file.path(OUT, paste0("next_dx_auc_differences", TAG, ".png")), g2, width = 7, height = 3.5, dpi = 200)
cat("written:", file.path(OUT, paste0("next_dx_results", TAG, ".csv")), "\n")
