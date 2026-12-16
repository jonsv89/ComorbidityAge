#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Two-year washout sensitivity of the validated reversals: RR recomputed with index dates from 2010
# onwards (unshrunk, window 0-5) and the reversal test repeated.
# Usage: Rscript 04_order_reversals/13_washout.R --base ./ --cores 16 [--resume]

suppressPackageStartupMessages({library(data.table); library(parallel); library(ggplot2)})
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) { i <- which(args == flag); if (!length(i)) default else args[i + 1] }
BASE    <- get_arg("--base", "./")
MATCHED <- get_arg("--matched_dir", file.path(BASE, "matched"))
TABLES  <- get_arg("--tables_dir", file.path(BASE, "age_manuscript_figures_tables"))
OUT     <- file.path(BASE, "washout_reversals"); dir.create(OUT, showWarnings = FALSE)
WASH    <- as.Date(get_arg("--washout_start", "2010-01-01"))
CORES   <- as.integer(get_arg("--cores", Sys.getenv("SLURM_CPUS_PER_TASK", "8")))
setDTthreads(1)

AGE_BANDS <- c("0-10","10-20","20-30","30-40","40-50","50-60","60-70","70-80","80-90","90+")
POPS      <- c(Combined = "total", Women = "mujeres", Men = "hombres")
SEXCODE   <- c(total = NA, mujeres = "D", hombres = "H")
WINDOWS   <- list("0_1" = 1, "0_5" = 5)

vfiles <- c(`1` = "power_check_reversal_mincases1.csv",
            `10` = "power_check_directional_reversal_v2.csv",
            `20` = "power_check_reversal_mincases20.csv")
val <- rbindlist(lapply(names(vfiles), function(k) {
  f <- file.path(TABLES, vfiles[[k]])
  if (!file.exists(f)) stop("missing ", f)
  x <- fread(f)[fdr < 0.05]
  x[, .(population, disease_x, disease_y, ab_fwd, ab_bwd, z_shrunk = z, fdr_shrunk = fdr, min_cases = as.integer(k))]
}))
nthr <- val[, .(thresholds = paste(sort(unique(min_cases)), collapse = ","), n_thr = uniqueN(min_cases)),
            by = .(population, disease_x, disease_y)]
val[, pri := match(min_cases, c(10L, 1L, 20L))]
tested <- val[order(pri)][, .SD[1], by = .(population, disease_x, disease_y)][, pri := NULL]
tested <- merge(tested, nthr, by = c("population", "disease_x", "disease_y"))
tested[, core_pop  := n_thr == 3]
core_pairs <- val[, .(core_pair = uniqueN(min_cases) == 3), by = .(disease_x, disease_y)]
tested <- merge(tested, core_pairs, by = c("disease_x", "disease_y"))
cat(sprintf("Validated pair x population combinations: %d (%d unique pairs)\n", nrow(tested), uniqueN(tested[, .(disease_x, disease_y)])))
cat(sprintf("  validated at all three thresholds, same population: %d; pairs validated at all three thresholds in any population: %d\n",
            sum(tested$core_pop), uniqueN(tested[core_pair == TRUE, .(disease_x, disease_y)])))
cat("  (the manuscript reports a core of 16 pairs: check which of the two definitions reproduces it)\n")

rr_contingency <- function(N_A_B, N_A, N_B, N_0) {
  if (N_A_B == 0 | N_B == 0 | N_A == 0 | N_0 == 0)
    return(list(RR = NA_real_, CI_low_RR = NA_real_, CI_high_RR = NA_real_, log_RR = NA_real_, SE_RR = NA_real_))
  RR <- (N_A_B / N_A) / (N_B / N_0); log_RR <- log(RR)
  SE <- sqrt(1/N_A_B - 1/N_A + 1/N_B - 1/N_0)
  list(RR = RR, CI_low_RR = exp(log_RR - 1.96 * SE), CI_high_RR = exp(log_RR + 1.96 * SE), log_RR = log_RR, SE_RR = SE)
}
get_abcd_cum <- function(data, t_end) {
  days_end <- t_end * 365.25
  cu <- data[, .(index_date = first(case_index_date), fu_end = first(case_followup_end), dat_B = first(case_dat_B)), by = case_idp]
  has_fu <- as.numeric(cu$fu_end - cu$index_date) >= days_end
  ev <- !is.na(cu$dat_B) & as.numeric(cu$dat_B - cu$index_date) > 0 & as.numeric(cu$dat_B - cu$index_date) <= days_end
  has_fu_c <- as.numeric(data$ctrl_followup_end - data$ctrl_index_date) >= days_end
  ev_c <- !is.na(data$ctrl_dat_B) & as.numeric(data$ctrl_dat_B - data$ctrl_index_date) > 0 &
          as.numeric(data$ctrl_dat_B - data$ctrl_index_date) <= days_end
  list(a = sum(ev & has_fu, na.rm = TRUE), b = sum(!ev & has_fu, na.rm = TRUE),
       c = sum(ev_c & has_fu_c, na.rm = TRUE), d = sum(!ev_c & has_fu_c, na.rm = TRUE))
}

one_direction <- function(da, db) {
  f <- file.path(MATCHED, sprintf("matched_complete_%s_%s.rds", da, db))
  if (!file.exists(f)) return(NULL)
  mc <- readRDS(f)$matched
  mc <- mc[, .(case_idp, ctrl_idp, sexe, rangos, case_index_date, case_followup_end, case_dat_B,
               ctrl_index_date, ctrl_followup_end, ctrl_dat_B)]
  gc(verbose = FALSE)
  mc <- mc[!is.na(case_idp) & !is.na(ctrl_idp) & !is.na(sexe) & !is.na(rangos)]
  lo <- floor(as.numeric(sub("-.*", "", mc$rangos)) / 10) * 10
  mc[, age_band := fifelse(lo >= 90, "90+", sprintf("%d-%d", lo, lo + 10))]
  conds <- list(no_washout = mc,
                washout = mc[as.Date(case_index_date) >= WASH & as.Date(ctrl_index_date) >= WASH])
  res <- list()
  for (cn in names(conds)) for (ab in AGE_BANDS) {
    x_ab <- conds[[cn]][age_band == ab]
    for (pop in POPS) {
      x <- if (is.na(SEXCODE[[pop]])) x_ab else x_ab[sexe == SEXCODE[[pop]]]
      for (w in names(WINDOWS)) {
        if (!nrow(x)) next
        k <- get_abcd_cum(x, WINDOWS[[w]])
        rr <- rr_contingency(k$a, k$a + k$b, k$c, k$c + k$d)
        res[[length(res) + 1]] <- data.table(disease_a = da, disease_b = db, age_band = ab, population = pop,
          window = w, condition = cn, n_cases = k$a + k$b, cases_event = k$a, n_ctrl = k$c + k$d, ctrl_events = k$c,
          RR = rr$RR, CI_low_RR = rr$CI_low_RR, CI_high_RR = rr$CI_high_RR, log_RR = rr$log_RR, SE_RR = rr$SE_RR)
      }
    }
  }
  rbindlist(res)
}

pairs <- unique(tested[, .(disease_x, disease_y)])
jobs <- unique(rbind(pairs[, .(da = disease_x, db = disease_y)], pairs[, .(da = disease_y, db = disease_x)]))
CELLS_F <- file.path(OUT, "washout_rr_cells.csv")
old <- NULL
if ("--resume" %in% args && file.exists(CELLS_F)) {
  old <- fread(CELLS_F)
  jobs <- jobs[!paste(da, db) %in% old[, paste(disease_a, disease_b)]]
  cat(sprintf("\nResuming: %d directed pairs already done\n", uniqueN(old[, .(disease_a, disease_b)])))
}
cat(sprintf("\nRecomputing %d directed pairs on %d cores...\n", nrow(jobs), CORES))
cells <- mclapply(seq_len(nrow(jobs)), function(i) tryCatch(one_direction(jobs$da[i], jobs$db[i]),
                  error = function(e) data.table(disease_a = jobs$da[i], disease_b = jobs$db[i], error = conditionMessage(e))),
                  mc.cores = CORES, mc.preschedule = FALSE)
cells <- rbindlist(c(list(old), cells), fill = TRUE)
if ("error" %in% names(cells) && any(!is.na(cells$error))) {
  print(unique(cells[!is.na(error), .(disease_a, disease_b, error)])); cells <- cells[is.na(error)][, error := NULL]
}
missing <- jobs[!paste(da, db) %in% cells[, paste(disease_a, disease_b)]]
if (nrow(missing)) { cat("Not computed (no matched_complete file, or the worker ran out of memory):\n"); print(missing) }
fwrite(cells, file.path(OUT, "washout_rr_cells.csv"))

setkey(cells, disease_a, disease_b, age_band, population, window, condition)
get1 <- function(a, b, ab, pop, cn) {
  r <- cells[.(a, b, ab, pop, "0_5", cn)]
  if (!nrow(r) || is.na(r$log_RR[1])) c(NA_real_, NA_real_, NA_real_) else c(r$log_RR[1], r$SE_RR[1], r$cases_event[1])
}
tests <- rbindlist(lapply(seq_len(nrow(tested)), function(i) {
  t <- tested[i]; pop <- POPS[[t$population]]; x <- t$disease_x; y <- t$disease_y
  rbindlist(lapply(c("no_washout", "washout"), function(cn) {
    ff <- get1(x, y, t$ab_fwd, pop, cn); bf <- get1(y, x, t$ab_fwd, pop, cn)
    fb <- get1(x, y, t$ab_bwd, pop, cn); bb <- get1(y, x, t$ab_bwd, pop, cn)
    s_fwd <- ff[1] - bf[1]; s_bwd <- fb[1] - bb[1]
    se_f <- sqrt(ff[2]^2 + bf[2]^2); se_b <- sqrt(fb[2]^2 + bb[2]^2)
    z <- (s_bwd - s_fwd) / sqrt(se_f^2 + se_b^2)
    data.table(condition = cn, score_fwd = s_fwd, score_bwd = s_bwd, z = z, p = 2 * pnorm(-abs(z)),
               min_events = min(ff[3], bf[3], fb[3], bb[3]))
  }))[, `:=`(population = t$population, disease_x = x, disease_y = y, ab_fwd = t$ab_fwd, ab_bwd = t$ab_bwd,
             z_shrunk = t$z_shrunk, thresholds = t$thresholds, core_pop = t$core_pop, core_pair = t$core_pair)]
}))
tests[, fdr := p.adjust(p, "BH"), by = condition]
tw <- dcast(tests, population + disease_x + disease_y + ab_fwd + ab_bwd + z_shrunk + thresholds + core_pop + core_pair ~ condition,
            value.var = c("score_fwd", "score_bwd", "z", "p", "fdr", "min_events"))
tw[, pattern_no_washout := score_fwd_no_washout > 0 & score_bwd_no_washout < 0]
tw[, same_sign := score_fwd_washout > 0 & score_bwd_washout < 0]
tw[, retained_p05 := same_sign & z_washout < 0 & p_washout < 0.05]
tw[, z_ratio := z_washout / z_no_washout]
fwrite(tw[order(-core_pair, z_no_washout)], file.path(OUT, "washout_reversal_tests.csv"))

sink(file.path(OUT, "washout_summary.txt"), split = TRUE)
cat(sprintf("Washout: index dates from %s onwards (cases and controls)\n\n", WASH))
ret <- cells[window == "0_5", .(cases = sum(n_cases)), by = .(condition)]
cat(sprintf("Exposed individuals retained after washout (validated pairs, 0-5-year window, all bands and populations): %.1f%%\n",
            100 * ret[condition == "washout", cases] / ret[condition == "no_washout", cases]))
cmp <- dcast(cells[window == "0_5"], disease_a + disease_b + age_band + population ~ condition, value.var = c("RR", "cases_event"))
cmp <- cmp[cases_event_no_washout >= 10 & cases_event_washout >= 10 & !is.na(RR_no_washout) & !is.na(RR_washout)]
cat(sprintf("RR with / without washout, cells with >= 10 exposed cases in both (n = %d): median ratio %.3f (IQR %.3f-%.3f); Spearman of log RR %.3f\n",
            nrow(cmp), median(cmp$RR_washout / cmp$RR_no_washout), quantile(cmp$RR_washout / cmp$RR_no_washout, .25),
            quantile(cmp$RR_washout / cmp$RR_no_washout, .75), cor(log(cmp$RR_washout), log(cmp$RR_no_washout), method = "spearman")))
cat("  (parent paper, 35 index diseases: median reduction 14%, Spearman 0.93)\n\n")
summ <- function(x, lab) cat(sprintf("%-38s n = %3d | expected pattern without washout (raw) %d | z (no washout, raw) median %.2f | z (washout) median %.2f | expected pattern with washout %d (%.0f%%) | retained p<0.05 %d (%.0f%%) | retained FDR<0.05 %d\n",
  lab, nrow(x), sum(x$pattern_no_washout, na.rm = TRUE), median(x$z_no_washout, na.rm = TRUE), median(x$z_washout, na.rm = TRUE), sum(x$same_sign, na.rm = TRUE),
  100 * mean(x$same_sign, na.rm = TRUE), sum(x$retained_p05, na.rm = TRUE), 100 * mean(x$retained_p05, na.rm = TRUE),
  sum(x$same_sign & x$fdr_washout < 0.05 & x$z_washout < 0, na.rm = TRUE)))
summ(tw, "All validated (any threshold)")
summ(tw[grepl("10", thresholds)], "Validated at >= 10 (Supp. Table S9)")
summ(tw[core_pop == TRUE], "Core, same population")
summ(tw[core_pair == TRUE], "Core, pair in any population")
cat("\nCore pairs:\n")
print(tw[core_pair == TRUE, .(population, pair = paste(disease_x, disease_y, sep = "-"), ab_fwd, ab_bwd,
                              z_shrunk = round(z_shrunk, 2), z_raw = round(z_no_washout, 2), z_washout = round(z_washout, 2),
                              score_fwd = sprintf("%.2f -> %.2f", score_fwd_no_washout, score_fwd_washout),
                              score_bwd = sprintf("%.2f -> %.2f", score_bwd_no_washout, score_bwd_washout),
                              min_events_washout, retained_p05)][order(z_raw)], nrows = 200)
sink()

pl <- rbind(tw[, .(stratum = "Stratum favouring A first", before = score_fwd_no_washout, after = score_fwd_washout, core_pair)],
            tw[, .(stratum = "Stratum favouring B first", before = score_bwd_no_washout, after = score_bwd_washout, core_pair)])
pl[, Set := fifelse(core_pair, "Core", "Other validated")]
g1 <- ggplot(pl, aes(before, after, colour = Set)) + geom_hline(yintercept = 0, colour = "grey70") +
  geom_vline(xintercept = 0, colour = "grey70") + geom_abline(linetype = 2) + geom_point(size = 1.6, alpha = .8) +
  facet_wrap(~ stratum) + scale_colour_manual(values = c(Core = "#B03A2E", `Other validated` = "grey45"), name = NULL) +
  labs(x = "Directional preference, no washout (log RR A->B minus log RR B->A)", y = "With two-year washout") +
  theme_minimal(base_size = 9) + theme(legend.position = "bottom")
g2 <- ggplot(tw, aes(z_no_washout, z_washout, colour = fifelse(core_pair, "Core", "Other validated"))) +
  geom_abline(linetype = 2) + geom_hline(yintercept = -1.96, colour = "grey60", linetype = 3) + geom_point(size = 1.6, alpha = .8) +
  scale_colour_manual(values = c(Core = "#B03A2E", `Other validated` = "grey45"), name = NULL) +
  labs(x = "z for the change in preference, no washout (unshrunk)", y = "z, with two-year washout") +
  theme_minimal(base_size = 9) + theme(legend.position = "bottom")
pdf(file.path(OUT, "fig_washout_reversals.pdf"), width = 9, height = 3.8)
print(g1); print(g2); invisible(dev.off())

RAW <- file.path(BASE, "time_directionality", "directionality_full.rds")
if (file.exists(RAW)) {
  cat("\nExtracting the raw order of first recorded diagnoses for the validated pairs...\n")
  rs <- readRDS(RAW)$summary
  key <- unique(tested[, .(code_a = pmin(disease_x, disease_y), code_b = pmax(disease_x, disease_y))])
  rs <- merge(rs, key, by = c("code_a", "code_b"))
  keep <- intersect(c("code_a", "code_b", "sex", "age_group", "n", "n_a_first30", "n_b_first30", "n_within30",
                      "prop_a_first30", "prop_a_first", "median_dt_days"), names(rs))
  fwrite(rs[age_group != "All", ..keep][order(code_a, code_b, sex, age_group)], file.path(OUT, "raw_order_validated_pairs.csv"))
  cat("  written raw_order_validated_pairs.csv (age = age at first recorded visit, not at the index diagnosis)\n")
}
cat("\nDone. Outputs in", OUT, "\n")
