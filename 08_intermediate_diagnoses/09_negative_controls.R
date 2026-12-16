#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Contact background: the same comparison for negative-control diagnoses that could not be intermediate
# (no A -> D or D -> B association in the stratum).
# Usage: Rscript 08_intermediate_diagnoses/09_negative_controls.R  (options: N_CORES, OUT_DIR, MIN_EVENTS, N_POOL, MAX_PER_GROUP)

suppressPackageStartupMessages({library(data.table); library(parallel)})
setDTthreads(1)

IN_DIR     <- "mediation_by_A/"
OUT_DIR    <- Sys.getenv("OUT_DIR", "age_manuscript_figures_tables/mediation_full_byage/negative_controls_v2/")
PROGRESS   <- paste0(OUT_DIR, "progress_log.csv")
N_CORES    <- as.integer(Sys.getenv("N_CORES", "8"))
N_POOL     <- as.integer(Sys.getenv("N_POOL", "300"))
MIN_EVENTS <- as.integer(Sys.getenv("MIN_EVENTS", "10"))
MAX_PER_GROUP <- as.integer(Sys.getenv("MAX_PER_GROUP", "20000"))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

FRANJAS_CENTRALES <- c("30-40", "40-50", "50-60", "60-70", "70-80")
SIG_FILTER <- quote(lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10)

pares <- fread("age_manuscript_figures_tables/persistent_pairs_both_sexes.csv")
pares[, c("pA", "pB") := tstrsplit(pair_key, "_")]
As <- unique(pares$pA)

sig <- readRDS("results_by_age_rr/significant_rr_by_age.rds")
sig_cand <- sig[window == "0_5" & population == "total" & age_band %in% FRANJAS_CENTRALES &
                  eval(SIG_FILTER), .(disease_a, disease_b, age_band)]
sig_any <- unique(sig[age_band %in% FRANJAS_CENTRALES & eval(SIG_FILTER),
                      .(disease_a, disease_b, age_band)])
rm(sig); invisible(gc())
setkey(sig_any, age_band)
setkey(sig_cand, age_band)

asociados <- function(X, banda) {
  s <- sig_any[.(banda)]
  unique(c(s[disease_a == X, disease_b], s[disease_b == X, disease_a]))
}

q_or_na <- function(x, p) if (length(x)) as.numeric(quantile(x, p, names = FALSE)) else NA_real_

procesar_par_neg <- function(A, B, coh, pool) {
  f <- sprintf("matched/matched_complete_%s_%s.rds", A, B)
  if (!file.exists(f)) return(NULL)
  m <- tryCatch(readRDS(f)$matched, error = function(e) NULL)
  if (is.null(m)) return(NULL)
  casos <- unique(m[, .(case_idp, ini = as.Date(case_index_date),
                        fin_seg = as.Date(case_followup_end), fB = as.Date(case_dat_B), rangos)])
  rm(m)
  casos[, dias := as.numeric(fB - ini)]
  casos[, grp := fifelse(!is.na(dias) & dias <= 5 * 365.25, 1L, 2L)]
  casos[, fin := fifelse(grp == 1L, fB, pmin(ini + 5 * 365.25, fin_seg, na.rm = TRUE))]
  lower_age <- as.numeric(sub("-.*", "", casos$rangos))
  decade_lo <- floor(lower_age / 10) * 10
  casos[, age_band := sprintf("%d-%d", decade_lo, decade_lo + 10)]
  casos <- casos[age_band %in% FRANJAS_CENTRALES]
  if (nrow(casos) == 0) return(NULL)
  n_tab <- casos[, .N, by = .(grp, age_band)]

  rbindlist(lapply(FRANJAS_CENTRALES, function(banda) {
    n1 <- n_tab[grp == 1L & age_band == banda, N]; n1 <- if (length(n1)) n1 else 0L
    n2 <- n_tab[grp == 2L & age_band == banda, N]; n2 <- if (length(n2)) n2 else 0L
    if (n1 < 20 || n2 == 0) return(NULL)
    A_to_D_b <- sig_cand[age_band == banda & disease_a == A, disease_b]
    D_to_B_b <- sig_cand[age_band == banda & disease_b == B, disease_a]
    if (length(setdiff(intersect(A_to_D_b, D_to_B_b), c(A, B))) == 0) return(NULL)

    neg <- setdiff(pool, c(A, B, A_to_D_b, D_to_B_b))
    if (length(neg) == 0) return(NULL)
    estrictos <- setdiff(neg, c(asociados(A, banda), asociados(B, banda)))
    casos_b <- casos[age_band == banda]
    n1_full <- n1; n2_full <- n2
    if (MAX_PER_GROUP > 0 && max(n1, n2) > MAX_PER_GROUP) {
      set.seed(sum(utf8ToInt(paste(A, B, banda))))
      casos_b <- casos_b[, .SD[sample(.N, min(.N, MAX_PER_GROUP))], by = grp]
      n1 <- casos_b[grp == 1L, .N]; n2 <- casos_b[grp == 2L, .N]
    }
    j <- coh[cod %in% neg][casos_b, on = .(idp = case_idp), nomatch = 0L, allow.cartesian = TRUE]
    j <- j[dat > ini & dat < fin]
    if (nrow(j) == 0) return(NULL)
    cnt <- j[, .(n = uniqueN(idp)), by = .(cod, grp)]
    cnt <- dcast(cnt, cod ~ grp, value.var = "n", fill = 0L)
    if (!"1" %in% names(cnt)) cnt[, `1` := 0L]
    if (!"2" %in% names(cnt)) cnt[, `2` := 0L]
    setnames(cnt, c("1", "2"), c("x1", "x2"))
    cnt <- cnt[x2 > 0 & x1 + x2 >= MIN_EVENTS]
    if (nrow(cnt) == 0) return(NULL)
    cnt[, le := log((x1 / n1) / (x2 / n2))]
    cnt <- cnt[is.finite(le)]
    le <- cnt$le
    ls <- cnt[cod %in% estrictos, le]
    data.table(A = A, B = B, age_band = banda, n_g1 = n1, n_g2 = n2,
               n_g1_full = n1_full, n_g2_full = n2_full,
               n_pool_eligible = length(neg), n_neg = length(le),
               mean_log_enr_neg = if (length(le)) mean(le) else NA_real_,
               med_log_enr_neg = q_or_na(le, 0.5), q90_log_enr_neg = q_or_na(le, 0.9),
               q95_log_enr_neg = q_or_na(le, 0.95), q99_log_enr_neg = q_or_na(le, 0.99),
               frac_neg_ge_1.5 = mean(le >= log(1.5)),
               n_strict = length(ls), med_log_enr_strict = q_or_na(ls, 0.5),
               q95_log_enr_strict = q_or_na(ls, 0.95))
  }))
}

procesar_A <- function(A) {
  f_out <- sprintf("%snegctl_%s.csv", OUT_DIR, A)
  if (file.exists(f_out)) return(data.table(A = A, estado = "ya_hecho", segundos = 0))
  t0 <- Sys.time()
  Bs <- pares[pA == A, pB]
  res <- tryCatch({
    coh <- readRDS(sprintf("%scohort_A/cohort_A_%s.rds", IN_DIR, A))
    coh <- as.data.table(coh)[, .(idp, cod, dat = as.Date(dat))]
    freq <- coh[cod != A, .(n = uniqueN(idp)), by = cod][order(-n)]
    pool <- head(freq$cod, N_POOL)
    coh <- coh[cod %in% pool]
    setkey(coh, idp)
    rbindlist(lapply(Bs, function(B)
      tryCatch(procesar_par_neg(A, B, coh, pool),
               error = function(e) { message(sprintf("ERROR %s->%s: %s", A, B, conditionMessage(e))); NULL })),
      fill = TRUE)
  }, error = function(e) { message(sprintf("ERROR in %s: %s", A, conditionMessage(e))); NULL })
  seg <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  estado <- if (is.null(res) || nrow(res) == 0) "vacio" else "ok"
  if (estado == "vacio") res <- data.table(A = character(), B = character(), age_band = character())
  fwrite(res, f_out)
  fila <- data.table(A = A, estado = estado, segundos = round(seg, 1), n_B = length(Bs),
                     hora = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  fwrite(fila, PROGRESS, append = file.exists(PROGRESS))
  fila[, .(A, estado, segundos)]
}

A0 <- As[1]
coh0 <- readRDS(sprintf("%scohort_A/cohort_A_%s.rds", IN_DIR, A0))
cat(sprintf("Check with %s: %d distinct codes in cohort_A; %d associated with A in a central stratum.\n",
            A0, uniqueN(coh0$cod), length(unique(unlist(lapply(FRANJAS_CENTRALES, function(b) asociados(A0, b)))))))
cat("If both numbers are almost equal, cohort_A only holds diagnoses associated with A and cannot provide negative controls.\n")
rm(coh0); invisible(gc())

cat(sprintf("Processing %d index diagnoses with %d cores (N_POOL = %d, MIN_EVENTS = %d)...\n", length(As), N_CORES, N_POOL, MIN_EVENTS))
t0 <- Sys.time()
log_all <- rbindlist(mclapply(As, procesar_A, mc.cores = N_CORES, mc.preschedule = FALSE), fill = TRUE)
cat(sprintf("Time: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
print(table(log_all$estado))
faltan <- As[!file.exists(sprintf("%snegctl_%s.csv", OUT_DIR, As))]
cat(sprintf("Index diagnoses without results (failed processes): %d\n", length(faltan)))
if (length(faltan)) cat("Run again to process only the missing ones; lower N_CORES if it fails again.\n",
                        paste(head(faltan, 40), collapse = " "), "\n")
cat(sprintf("Results by index diagnosis in: %s\nNext: Rscript 10_negative_controls_aggregate.R\n", OUT_DIR))
