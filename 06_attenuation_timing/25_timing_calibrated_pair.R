#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Calibrated timing estimate: observed difference in age at diagnosis minus the difference expected
# from the higher risk of B among exposed individuals (bootstrap CI). One pair per call.
# Usage: Rscript 06_attenuation_timing/25_timing_calibrated_pair.R --disease_a E11 --disease_b I10 --matched_dir ./matched/ --out_dir ./age_acceleration_calibrated/ --window_years 5 --n_boot 200

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- which(args == flag); if (length(i) == 0) return(default); args[i + 1]
}
disease_a   <- get_arg("--disease_a")
disease_b   <- get_arg("--disease_b")
matched_dir <- get_arg("--matched_dir")
out_dir     <- get_arg("--out_dir")
T_WIN       <- as.numeric(get_arg("--window_years", "5"))
N_BOOT      <- as.integer(get_arg("--n_boot", "200"))
MIN_EV_BAND <- 5L
MIN_EV_GLOB <- 10L

out_file <- file.path(out_dir, sprintf("ageacc_cal_%s_%s.rds", disease_a, disease_b))
if (file.exists(out_file)) { cat("SKIP: exists\n"); quit(status = 0) }

infile <- file.path(matched_dir, sprintf("matched_complete_%s_%s.rds", disease_a, disease_b))
if (!file.exists(infile)) { cat("SKIP: no matched_complete\n"); quit(status = 0) }

mc <- readRDS(infile)$matched
mc <- mc[!is.na(case_idp) & !is.na(ctrl_idp) & !is.na(sexe) & !is.na(rangos)]
if (nrow(mc) == 0) { cat("SKIP: empty\n"); quit(status = 0) }

lower_age <- as.numeric(sub("-.*", "", mc$rangos))
decade_lo <- floor(lower_age / 10) * 10
mc[, age_band := sprintf("%d-%d", decade_lo, decade_lo + 10)]
mc[decade_lo >= 90, age_band := "90+"]

days_end <- T_WIN * 365.25

cases <- mc[, .(age_band = first(age_band), index_date = first(case_index_date),
                fu_end = first(case_followup_end), dat_B = first(case_dat_B)), by = case_idp]
ctrls <- mc[, .(age_band = first(age_band), index_date = first(ctrl_index_date),
                fu_end = first(ctrl_followup_end), dat_B = first(ctrl_dat_B)), by = ctrl_idp]
prep <- function(d) {
  d <- d[as.numeric(fu_end - index_date) >= days_end]
  d[, t := as.numeric(dat_B - index_date) / 365.25]
  d[, event := !is.na(t) & t > 0 & t <= T_WIN]
  d[]
}
cases <- prep(cases); ctrls <- prep(ctrls)

cond_mean_ph <- function(t0_ev, n0, HR) {
  ts <- sort(t0_ev); k <- length(ts)
  grid <- c(0, ts, T_WIN)
  S <- 1 - (0:k) / n0
  S_hr <- S^HR
  S_T <- S_hr[k + 1]
  sum((S_hr - S_T) * diff(grid)) / (1 - S_T)
}

band_stats <- function(t1_ev, n1, t0_ev, n0) {
  e1 <- length(t1_ev); e0 <- length(t0_ev)
  p1 <- e1 / n1; p0 <- e0 / n0
  if (e1 == 0 || e0 == 0 || p1 >= 1 || p0 >= 1) return(NULL)
  HR <- log(1 - p1) / log(1 - p0)
  m1 <- mean(t1_ev); m0 <- mean(t0_ev)
  e1_exp <- cond_mean_ph(t0_ev, n0, HR)
  c(diff_obs = m1 - m0, expected_diff = e1_exp - m0, excess = m1 - e1_exp,
    HR_ph = HR, RR = p1 / p0)
}

boot_band <- function(t1_ev, n1, t0_ev, n0, B) {
  p1 <- length(t1_ev) / n1; p0 <- length(t0_ev) / n0
  out <- matrix(NA_real_, B, 3, dimnames = list(NULL, c("diff_obs", "expected_diff", "excess")))
  for (b in seq_len(B)) {
    e1b <- rbinom(1, n1, p1); e0b <- rbinom(1, n0, p0)
    if (e1b == 0 || e0b == 0 || e1b >= n1 || e0b >= n0) next
    t1b <- sample(t1_ev, e1b, replace = TRUE)
    t0b <- sample(t0_ev, e0b, replace = TRUE)
    s <- band_stats(t1b, n1, t0b, n0)
    if (!is.null(s)) out[b, ] <- s[c("diff_obs", "expected_diff", "excess")]
  }
  out
}

set.seed(as.integer(sum(utf8ToInt(paste0(disease_a, disease_b)))))
bands <- sort(unique(c(cases$age_band, ctrls$age_band)))

by_age <- list(); boots <- list(); weights <- c()
for (ab in bands) {
  c1 <- cases[age_band == ab]; c0 <- ctrls[age_band == ab]
  t1_ev <- c1[event == TRUE, t]; t0_ev <- c0[event == TRUE, t]
  n1 <- nrow(c1); n0 <- nrow(c0)
  row <- data.table(disease_a = disease_a, disease_b = disease_b, age_band = ab,
                    n_cases = n1, n_controls = n0,
                    events_cases = length(t1_ev), events_controls = length(t0_ev))
  if (length(t1_ev) >= MIN_EV_BAND && length(t0_ev) >= MIN_EV_BAND) {
    s <- band_stats(t1_ev, n1, t0_ev, n0)
    if (!is.null(s)) {
      bt <- boot_band(t1_ev, n1, t0_ev, n0, N_BOOT)
      row[, `:=`(diff_obs = s["diff_obs"], expected_diff = s["expected_diff"],
                 excess = s["excess"], HR_ph = s["HR_ph"], RR = s["RR"],
                 se_diff_obs = sd(bt[, "diff_obs"], na.rm = TRUE),
                 se_expected = sd(bt[, "expected_diff"], na.rm = TRUE),
                 se_excess = sd(bt[, "excess"], na.rm = TRUE))]
      boots[[ab]] <- bt; weights[ab] <- length(t1_ev)
    }
  }
  by_age[[ab]] <- row
}
by_age <- rbindlist(by_age, fill = TRUE)

global <- NULL
if (length(weights) > 0 && sum(by_age$events_cases) >= MIN_EV_GLOB &&
    sum(by_age$events_controls) >= MIN_EV_GLOB) {
  w <- weights / sum(weights)
  est <- by_age[age_band %in% names(w)]
  est <- est[match(names(w), age_band)]
  agg <- function(col) sum(w * est[[col]])
  bmat <- Reduce(`+`, lapply(names(w), function(ab) w[ab] * boots[[ab]]))
  global <- data.table(disease_a = disease_a, disease_b = disease_b,
                       n_bands = length(w),
                       events_cases = sum(est$events_cases), events_controls = sum(est$events_controls),
                       diff_obs = agg("diff_obs"), expected_diff = agg("expected_diff"),
                       excess = agg("excess"),
                       se_diff_obs = sd(bmat[, "diff_obs"], na.rm = TRUE),
                       se_expected = sd(bmat[, "expected_diff"], na.rm = TRUE),
                       se_excess = sd(bmat[, "excess"], na.rm = TRUE),
                       n_boot_ok = sum(complete.cases(bmat)))
}

saveRDS(list(global = global, by_age = by_age), out_file)
cat(sprintf("Saved: %s\n", out_file))
