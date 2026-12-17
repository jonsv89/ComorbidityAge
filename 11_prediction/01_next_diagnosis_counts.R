#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Out-of-sample prediction of subsequent diagnoses, step 1: counts in the training half of the individuals.
#
# Individuals are split at random into a training and a test half. Every first recorded diagnosis A of
# a training individual is an index point if it was recorded at least `horizon` years before the end of
# the study. For each index point in age stratum k (age at A, ten-year strata) and every other diagnosis B:
#   n_after   B first recorded within `horizon` years after A
#   n_before  B already recorded on or before the date of A (not at risk of a new B)
# and, per (A, k), the number of index points n_A. These counts give, for each age stratum and pooled over
# all ages, the 5-year probability of a new B after A and its baseline probability, with the same estimator.
#
# It also saves the events of the test individuals (test_events.rds) for the evaluation.
#
# Input: CaseControlStudy/cohort.rds (idp, cod, dat) and pop_birthdates.rds (idp, dnaix).
# Usage: Rscript 11_prediction/01_next_diagnosis_counts.R --cohort CaseControlStudy/cohort.rds --birth pop_birthdates.rds --out prediction_next_dx

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
get <- function(flag, default) { i <- match(flag, args); if (is.na(i)) default else args[i + 1] }
COHORT   <- get("--cohort", "CaseControlStudy/cohort.rds")
BIRTH    <- get("--birth", "pop_birthdates.rds")
OUT      <- get("--out", "prediction_next_dx")
END      <- as.Date(get("--end", "2018-12-31"))
HORIZON  <- as.numeric(get("--horizon", "5"))
TRAIN    <- as.numeric(get("--train_frac", "0.5"))
SEED     <- as.integer(get("--seed", "123"))
MIN_PAT  <- as.integer(get("--min_patients", "500"))
CHUNK    <- as.integer(get("--chunk", "100000"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
setDTthreads(as.integer(get("--threads", "8")))

cat("Reading cohort...\n")
ev <- readRDS(COHORT); setDT(ev)
ev <- ev[, .(idp, cod, dat = as.Date(dat))]
ev <- ev[, .(dat = min(dat)), by = .(idp, cod)]
bd <- readRDS(BIRTH); setDT(bd); bd <- bd[!is.na(dnaix), .(idp, dnaix = as.Date(dnaix))]
ev <- merge(ev, bd, by = "idp")
ev[, age := as.numeric(dat - dnaix) / 365.25]
ev <- ev[age >= 0]
ev[, k := pmin(floor(age / 10), 9L)]
ev[, elig := dat <= END - HORIZON * 365.25]

ids <- unique(ev$idp)
set.seed(SEED)
train_ids <- sample(ids, floor(TRAIN * length(ids)))
split <- data.table(idp = ids, set = fifelse(ids %in% train_ids, "train", "test"))
saveRDS(split, file.path(OUT, "split.rds"))
cat(sprintf("Individuals: %d (train %d, test %d)\n", length(ids), length(train_ids), length(ids) - length(train_ids)))

tr <- ev[idp %in% train_ids]
npat <- tr[, .(n = uniqueN(idp)), by = cod]
vocab <- sort(npat[n >= MIN_PAT, cod])
cat(sprintf("Vocabulary: %d diagnoses present in at least %d training individuals\n", length(vocab), MIN_PAT))
saveRDS(vocab, file.path(OUT, "vocabulary.rds"))
te <- ev[!(idp %in% train_ids) & cod %in% vocab, .(idp, cod, dat, k, elig)]
saveRDS(te, file.path(OUT, "test_events.rds"))
tr <- tr[cod %in% vocab]
setkey(tr, idp)

nA <- tr[elig == TRUE, .(n_A = .N), by = .(A = cod, k)]
tr_ids <- unique(tr$idp)
chunks <- split(tr_ids, ceiling(seq_along(tr_ids) / CHUNK))
res <- vector("list", length(chunks))
for (c in seq_along(chunks)) {
  e <- tr[.(chunks[[c]])]
  idx <- e[elig == TRUE, .(idp, A = cod, dA = dat, k)]
  oth <- e[, .(idp, B = cod, dB = dat)]
  j <- merge(idx, oth, by = "idp", allow.cartesian = TRUE)
  j <- j[A != B]
  j[, gap := as.numeric(dB - dA)]
  res[[c]] <- j[, .(n_after = sum(gap > 0 & gap <= HORIZON * 365.25), n_before = sum(gap <= 0)), by = .(A, B, k)]
  cat(sprintf("  chunk %d/%d: %s pair rows\n", c, length(chunks), format(nrow(j), big.mark = ",")))
  rm(j, idx, oth, e); invisible(gc())
}
pairs <- rbindlist(res)[, .(n_after = sum(n_after), n_before = sum(n_before)), by = .(A, B, k)]
pairs <- pairs[n_after > 0 | n_before > 0]
saveRDS(list(n_A = nA, pairs = pairs, horizon = HORIZON, end = END), file.path(OUT, "train_counts.rds"))
cat(sprintf("Saved %s pair-by-stratum rows\n", format(nrow(pairs), big.mark = ",")))
