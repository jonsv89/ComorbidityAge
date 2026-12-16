#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Screen of intermediate diagnoses in the pooled analysis: for each pair A -> B and candidate D, enrichment
# of D between A and B in individuals who develop B within five years versus those who do not.
# Usage: Rscript 08_intermediate_diagnoses/03_pooled_screen.R <chunk> [validate|calibrate]

suppressPackageStartupMessages({library(data.table); library(parallel)})
setDTthreads(1)

args <- commandArgs(trailingOnly = TRUE)
CHUNK <- as.integer(args[1])
MODO <- if (length(args) >= 2) args[2] else "normal"
CALIBRAR <- MODO == "calibrate"
VALIDAR <- MODO == "validate"

N_CORES_SMALL <- as.integer(Sys.getenv("N_CORES_SMALL", "56"))
N_CORES_BIG   <- as.integer(Sys.getenv("N_CORES_BIG", "8"))
BIG_ROWS      <- as.numeric(Sys.getenv("BIG_ROWS", "5e6"))
SIG_FILTER <- quote(lfsr < 0.05 & CI_low_RR_shrunk >= 1.01 & cases_event >= 10)
IN_DIR <- "mediation_by_A/"
RES_DIR <- paste0(IN_DIR, "results/")
PROGRESS <- paste0(IN_DIR, "progress_log.csv")
dir.create(RES_DIR, showWarnings = FALSE)

pares <- fread("age_manuscript_figures_tables/persistent_pairs_both_sexes.csv")
pares[, c("pA", "pB") := tstrsplit(pair_key, "_")]

sig <- readRDS("results_by_age_rr/significant_rr_by_age.rds")
sig_05 <- sig[window == "0_5" & population == "total" & eval(SIG_FILTER), .(disease_a, disease_b)]
rm(sig); invisible(gc())

procesar_par <- function(A, B, coh, A_to_D) {
  cand <- setdiff(intersect(A_to_D, sig_05[disease_b == B, disease_a]), c(A, B))
  if (length(cand) == 0) return(NULL)
  m <- readRDS(sprintf("matched/matched_complete_%s_%s.rds", A, B))$matched
  casos <- unique(m[, .(case_idp, ini = as.Date(case_index_date),
                        fin_seg = as.Date(case_followup_end), fB = as.Date(case_dat_B))])
  rm(m)
  casos[, dias := as.numeric(fB - ini)]
  g1 <- casos[!is.na(dias) & dias <= 5 * 365.25, .(case_idp, ini, fin = fB)]
  if (nrow(g1) < 20) return(NULL)
  g2 <- casos[is.na(dias) | dias > 5 * 365.25,
              .(case_idp, ini, fin = pmin(ini + 5 * 365.25, fin_seg, na.rm = TRUE))]
  n1 <- nrow(g1); n2 <- nrow(g2)
  if (n2 == 0) return(NULL)

  ventanas <- rbind(g1[, .(case_idp, ini, fin, grp = 1L)],
                    g2[, .(case_idp, ini, fin, grp = 2L)])
  j <- coh[cod %in% cand][ventanas, on = .(idp = case_idp), nomatch = 0L, allow.cartesian = TRUE]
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
  cnt[, .(A = A, B = B, D = cod, n_g1 = n1, pct_g1 = x1 / n1, n_g2 = n2, pct_g2 = x2 / n2,
          specific_enrichment = (x1 / n1) / (x2 / n2), p_value)]
}

cargar_coh <- function(A, A_to_D) {
  coh <- readRDS(sprintf("%scohort_A/cohort_A_%s.rds", IN_DIR, A))
  coh <- coh[cod %in% A_to_D, .(idp, cod, dat = as.Date(dat))]
  setkey(coh, idp)
  coh
}

if (VALIDAR) {
  A <- "E11"; B <- "E53"
  t0 <- Sys.time()
  A_to_D <- sig_05[disease_a == A, disease_b]
  coh <- cargar_coh(A, A_to_D)
  nuevo <- procesar_par(A, B, coh, A_to_D)
  nuevo[, fdr := p.adjust(p_value, method = "BH")]
  cat(sprintf("E11->E53 recomputed in %.1f s: %d candidates\n",
              as.numeric(difftime(Sys.time(), t0, units = "secs")), nrow(nuevo)))

  piloto <- fread("age_manuscript_figures_tables/mediation_pilot_E11_E53_v4_commoncause.csv")
  cmp <- merge(nuevo, piloto, by.x = "D", by.y = "disease_D", all = TRUE)
  cat(sprintf("Candidates: new %d | pilot %d | common %d\n",
              nrow(nuevo), nrow(piloto), cmp[!is.na(pct_g1) & !is.na(pct_grupo1_con_D), .N]))
  cat(sprintf("n group 1: new %d | pilot %d ;  n group 2: new %d | pilot %d\n",
              nuevo$n_g1[1], piloto$n_grupo1[1], nuevo$n_g2[1], piloto$n_grupo2[1]))
  cat(sprintf("Max |diff| pct_g1: %.2e | pct_g2: %.2e | enrichment: %.2e\n",
              cmp[, max(abs(pct_g1 - pct_grupo1_con_D), na.rm = TRUE)],
              cmp[, max(abs(pct_g2 - pct_grupo2_con_D), na.rm = TRUE)],
              cmp[is.finite(enriquecimiento_especifico),
                  max(abs(specific_enrichment - enriquecimiento_especifico), na.rm = TRUE)]))
  sig_n <- nuevo[fdr < 0.05 & specific_enrichment >= 1.5, D]
  sig_p <- piloto[fdr < 0.05 & enriquecimiento_especifico >= 1.5, disease_D]
  cat(sprintf("Intermediate diagnoses: new %d | pilot %d | common %d\n",
              length(sig_n), length(sig_p), length(intersect(sig_n, sig_p))))
  if (length(setdiff(sig_n, sig_p))) cat("Only in new: ", paste(setdiff(sig_n, sig_p), collapse = ", "), "\n")
  if (length(setdiff(sig_p, sig_n))) cat("Only in pilot:", paste(setdiff(sig_p, sig_n), collapse = ", "), "\n")
  cat(if (setequal(sig_n, sig_p)) "\n>>> OK: same set of intermediate diagnoses\n"
      else "\n>>> WARNING: the sets differ\n")
  fwrite(cmp, paste0(IN_DIR, "validation_E11_E53.csv"))
  quit(status = 0)
}

manifiesto <- fread(paste0(IN_DIR, "manifest_A.csv"))
manifiesto[, `:=`(coste = as.numeric(coste), n_rows = as.numeric(n_rows))]
if (CALIBRAR) {
  set.seed(1)
  manifiesto[, q := cut(rank(n_rows), 6, labels = FALSE)]
  mi_parte <- manifiesto[, .SD[sample(.N, min(.N, 5))], by = q]
  cat(sprintf("Calibration mode: %d index diagnoses sampled by size\n", nrow(mi_parte)))
} else {
  mi_parte <- manifiesto[chunk == CHUNK]
  cat(sprintf("Chunk %d: %d index diagnoses, %d pairs\n", CHUNK, nrow(mi_parte), sum(mi_parte$n_pairs)))
}
tag <- if (CALIBRAR) "calibration" else sprintf("chunk%d", CHUNK)

procesar_A <- function(A) {
  f_out <- sprintf("%sresult_%s.csv", RES_DIR, A)
  if (file.exists(f_out)) return(data.table(A = A, estado = "ya_hecho", segundos = 0, n_B = 0L, n_filas = 0L))
  t0 <- Sys.time()
  Bs <- pares[pA == A, pB]
  resultado <- tryCatch({
    A_to_D <- sig_05[disease_a == A, disease_b]
    coh <- cargar_coh(A, A_to_D)
    rbindlist(lapply(Bs, function(B)
      tryCatch(procesar_par(A, B, coh, A_to_D),
               error = function(e) { message(sprintf("ERROR in %s->%s: %s", A, B, conditionMessage(e))); NULL })))
  }, error = function(e) { message(sprintf("ERROR in %s: %s", A, conditionMessage(e))); NULL })

  seg <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  estado <- "ok"
  if (is.null(resultado) || nrow(resultado) == 0) {
    estado <- "vacio"
    resultado <- data.table(A = character(), B = character(), D = character(), n_g1 = integer(),
                            pct_g1 = numeric(), n_g2 = integer(), pct_g2 = numeric(),
                            specific_enrichment = numeric(), p_value = numeric(), fdr = numeric())
  } else {
    resultado[, fdr := p.adjust(p_value, method = "BH"), by = .(A, B)]
  }
  fwrite(resultado, f_out)
  fila <- data.table(A = A, estado = estado, segundos = round(seg, 1), n_B = length(Bs),
                     n_filas = nrow(resultado), tag = tag, hora = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  fwrite(fila, PROGRESS, append = file.exists(PROGRESS))
  fila[, .(A, estado, segundos, n_B, n_filas)]
}

setorder(mi_parte, -coste)
grandes <- mi_parte[n_rows > BIG_ROWS, A]
pequenas <- mi_parte[n_rows <= BIG_ROWS, A]
cat(sprintf("Large index diagnoses (>%.0e rows): %d with %d cores | small: %d with %d cores\n",
            BIG_ROWS, length(grandes), N_CORES_BIG, length(pequenas), N_CORES_SMALL))

t_total <- Sys.time()
log1 <- if (length(grandes)) rbindlist(mclapply(grandes, procesar_A, mc.cores = N_CORES_BIG, mc.preschedule = FALSE), fill = TRUE) else NULL
log2 <- if (length(pequenas)) rbindlist(mclapply(pequenas, procesar_A, mc.cores = N_CORES_SMALL, mc.preschedule = FALSE), fill = TRUE) else NULL
log_all <- merge(rbindlist(list(log1, log2), fill = TRUE), mi_parte[, .(A, n_rows, n_pairs, coste)], by = "A", all.y = TRUE)
log_all[is.na(estado), estado := "fallo_hijo"]
t_min <- as.numeric(difftime(Sys.time(), t_total, units = "mins"))

fwrite(log_all, sprintf("%slog_%s.csv", IN_DIR, tag))
cat(sprintf("\nDone in %.1f min. Status:\n", t_min)); print(table(log_all$estado))

if (CALIBRAR) {
  ok <- log_all[estado %in% c("ok", "vacio") & segundos > 0]
  ajuste <- lm(segundos ~ 0 + coste, data = ok)
  horas_cpu <- sum(predict(ajuste, newdata = manifiesto)) / 3600
  cat(sprintf("\n=== Estimated CPU time for 17,424 pairs: %.0f core-hours ===\n", horas_cpu))
  cat(sprintf("With 10 nodes x ~40 effective cores: ~%.1f wall-clock hours\n", horas_cpu / 400))
  cat(sprintf("Slowest index diagnosis in the sample: %.1f min (%s, %.1e rows)\n",
              max(ok$segundos) / 60, ok[which.max(segundos), A], ok[which.max(segundos), n_rows]))
  pred_max <- max(predict(ajuste, newdata = manifiesto)) / 3600
  cat(sprintf("Most expensive index diagnosis (predicted): %.1f h\n", pred_max))
}
