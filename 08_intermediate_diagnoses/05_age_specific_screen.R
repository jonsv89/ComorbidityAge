#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Screen of intermediate diagnoses within each central age stratum, with candidates from that stratum's network.
# Usage: Rscript 08_intermediate_diagnoses/05_age_specific_screen.R

suppressPackageStartupMessages({library(data.table); library(parallel)})
setDTthreads(1)

IN_DIR   <- "mediation_by_A/"
OUT_DIR  <- "age_manuscript_figures_tables/mediation_full_byage/"
RES_DIR  <- paste0(OUT_DIR, "results/")
PROGRESS <- paste0(RES_DIR, "progress_log.csv")
N_CORES  <- as.integer(Sys.getenv("N_CORES", "56"))
dir.create(RES_DIR, recursive = TRUE, showWarnings = FALSE)

FRANJAS_CENTRALES <- c("30-40", "40-50", "50-60", "60-70", "70-80")
SIG_FILTER <- quote(lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10)

pares <- fread("age_manuscript_figures_tables/persistent_pairs_both_sexes.csv")
pares[, c("pA", "pB") := tstrsplit(pair_key, "_")]
As <- unique(pares$pA)

sig <- readRDS("results_by_age_rr/significant_rr_by_age.rds")
sig_byage <- sig[window == "0_5" & population == "total" & age_band %in% FRANJAS_CENTRALES &
                    eval(SIG_FILTER), .(disease_a, disease_b, age_band)]
rm(sig); invisible(gc())

procesar_par_byage <- function(A, B, coh) {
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

  out <- rbindlist(lapply(FRANJAS_CENTRALES, function(banda) {
    n1 <- n_tab[grp == 1L & age_band == banda, N]; n1 <- if (length(n1)) n1 else 0L
    n2 <- n_tab[grp == 2L & age_band == banda, N]; n2 <- if (length(n2)) n2 else 0L
    if (n1 < 20 || n2 == 0) return(NULL)

    A_to_D_b <- sig_byage[age_band == banda & disease_a == A, disease_b]
    D_to_B_b <- sig_byage[age_band == banda & disease_b == B, disease_a]
    cand <- setdiff(intersect(A_to_D_b, D_to_B_b), c(A, B))
    if (length(cand) == 0) return(NULL)

    casos_b <- casos[age_band == banda]
    j <- coh[cod %in% cand][casos_b, on = .(idp = case_idp), nomatch = 0L, allow.cartesian = TRUE]
    j <- j[dat > ini & dat < fin]
    if (nrow(j) == 0) return(NULL)

    cnt <- j[, .(n = uniqueN(idp)), by = .(cod, grp)]
    cnt <- dcast(cnt, cod ~ grp, value.var = "n", fill = 0L)
    if (!"1" %in% names(cnt)) cnt[, `1` := 0L]
    if (!"2" %in% names(cnt)) cnt[, `2` := 0L]
    setnames(cnt, c("1", "2"), c("x1", "x2"))
    cnt <- cnt[x2 > 0]
    if (nrow(cnt) == 0) return(NULL)
    cnt[, p_value := mapply(function(a, b)
            tryCatch(prop.test(c(a, b), c(n1, n2))$p.value, error = function(e) NA_real_), x1, x2)]
    cnt[, .(A = A, B = B, D = cod, age_band = banda, n_g1 = n1, pct_g1 = x1 / n1,
            n_g2 = n2, pct_g2 = x2 / n2, specific_enrichment = (x1 / n1) / (x2 / n2), p_value)]
  }))
  out
}

cargar_coh_byage <- function(A) {
  cand_A <- unique(sig_byage[disease_a == A, disease_b])
  coh <- readRDS(sprintf("%scohort_A/cohort_A_%s.rds", IN_DIR, A))
  coh <- coh[cod %in% cand_A, .(idp, cod, dat = as.Date(dat))]
  setkey(coh, idp)
  coh
}

procesar_A <- function(A) {
  f_out <- sprintf("%sresult_%s.csv", RES_DIR, A)
  if (file.exists(f_out)) return(data.table(A = A, estado = "ya_hecho", segundos = 0))
  t0 <- Sys.time()
  Bs <- pares[pA == A, pB]
  resultado <- tryCatch({
    coh <- cargar_coh_byage(A)
    rbindlist(lapply(Bs, function(B)
      tryCatch(procesar_par_byage(A, B, coh),
               error = function(e) { message(sprintf("ERROR in %s->%s: %s", A, B, conditionMessage(e))); NULL })), fill = TRUE)
  }, error = function(e) { message(sprintf("ERROR in %s: %s", A, conditionMessage(e))); NULL })

  seg <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  estado <- "ok"
  if (is.null(resultado) || nrow(resultado) == 0) {
    estado <- "vacio"
    resultado <- data.table(A = character(), B = character(), D = character(), age_band = character(),
                            n_g1 = integer(), pct_g1 = numeric(), n_g2 = integer(), pct_g2 = numeric(),
                            specific_enrichment = numeric(), p_value = numeric(), fdr = numeric())
  } else {
    resultado[, fdr := p.adjust(p_value, method = "BH"), by = .(A, B, age_band)]
  }
  fwrite(resultado, f_out)
  fila <- data.table(A = A, estado = estado, segundos = round(seg, 1), n_B = length(Bs),
                     hora = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  fwrite(fila, PROGRESS, append = file.exists(PROGRESS))
  fila[, .(A, estado, segundos)]
}

cat(sprintf("Processing %d index diagnoses with %d cores...\n", length(As), N_CORES))
t0 <- Sys.time()
log_all <- rbindlist(mclapply(As, procesar_A, mc.cores = N_CORES, mc.preschedule = FALSE), fill = TRUE)
cat(sprintf("Time: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
print(table(log_all$estado))
if (any(log_all$estado != "ya_hecho" & !is.na(log_all$segundos)))
  cat(sprintf("Slowest index diagnosis: %s (%.1f min)\n", log_all[which.max(segundos), A], max(log_all$segundos, na.rm = TRUE) / 60))

cat(sprintf("\nSaved by index diagnosis in: %s\n", RES_DIR))
cat("When all are done, run 06_age_specific_aggregate.R\n")
cat("\n")
cat("\n")
