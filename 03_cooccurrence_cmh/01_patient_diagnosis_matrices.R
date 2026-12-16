#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Patient x diagnosis presence matrices (three-character ICD-10) by sex, age stratum and two-year
# calendar period, used to build the non-directional co-occurrence networks.
# Usage: Rscript 03_cooccurrence_cmh/01_patient_diagnosis_matrices.R

library(data.table)

diag_file <- "../SIDIAP/BSCCOMOR_entregable_diagnostics_20190730_112647.txt"
pop_file  <- "../SIDIAP/BSCCOMOR_entregable_poblacio_20190730_112647.txt"
out_dir   <- "./dervic_links/"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

COUNTRY   <- "ES"
CARE_TYPE <- "Primary"

diag <- fread(diag_file, sep = "|", colClasses = "character")
diag[, cod3 := substr(cod, 1, 3)]
diag[, dat := as.IDate(dat, format = "%Y%m%d")]
diag <- diag[dat >= as.IDate("2008-01-01") & dat <= as.IDate("2018-12-31")]

cat(sprintf("Diagnoses after date filter: %d\n", nrow(diag)))

pop <- fread(pop_file, sep = "|", colClasses = "character")
pop[, sexe_std := fifelse(sexe == "D", "F", fifelse(sexe == "H", "M", NA_character_))]
pop[, dnaix := as.IDate(dnaix, format = "%Y%m%d")]
pop <- pop[!is.na(sexe_std) & !is.na(dnaix)]

cat(sprintf("Individuals with valid sex and date of birth: %d\n", nrow(pop)))

all_rr <- readRDS("results_by_age_rr/all_rr_shrunk_by_age.rds")
study_codes <- sort(unique(c(all_rr$disease_a, all_rr$disease_b)))
rm(all_rr); gc()

cat(sprintf("Diagnoses (columns): %d\n", length(study_codes)))

window_starts <- seq(2008, 2018, by = 2)
windows <- lapply(window_starts, function(y) {
  y2 <- if (y == 2018) y else y + 1
  list(year1 = y, year2 = y2,
       start = as.IDate(sprintf("%d-01-01", y)),
       end   = as.IDate(sprintf("%d-12-31", y2)))
})

age_group_table <- data.table(
  age_group = 1:10,
  age_min   = c(0, 10, 20, 30, 40, 50, 60, 70, 80, 90),
  age_max   = c(9, 19, 29, 39, 49, 59, 69, 79, 89, 199),
  label     = c("0-10","10-20","20-30","30-40","40-50",
                "50-60","60-70","70-80","80-90","90+")
)

assign_age_group <- function(age_years) {
  findInterval(age_years, age_group_table$age_min, rightmost.closed = FALSE)
}

n_files <- 0L
for (w in windows) {

  pop[, age_at_window := as.numeric(w$start - dnaix) / 365.25]
  pop[, age_group := assign_age_group(age_at_window)]

  diag_w <- diag[dat >= w$start & dat <= w$end]

  for (sex_label in c("F", "M")) {
    cohort_sex <- pop[sexe_std == sex_label & age_group >= 1 & age_group <= 10]

    for (ag in 1:10) {
      cohort_ids <- cohort_sex[age_group == ag, idp]
      if (length(cohort_ids) == 0) next

      diag_stratum <- diag_w[idp %in% cohort_ids & cod3 %in% study_codes]

      if (nrow(diag_stratum) > 0) {
        wide <- dcast(diag_stratum, idp ~ cod3,
                       fun.aggregate = function(x) 1L,
                       value.var = "cod3", fill = 0L)
      } else {
        wide <- data.table(idp = character())
      }

      full <- data.table(idp = cohort_ids)
      full <- merge(full, wide, by = "idp", all.x = TRUE)

      missing_codes <- setdiff(study_codes, names(full))
      if (length(missing_codes) > 0) full[, (missing_codes) := 0L]

      present_codes <- intersect(study_codes, names(wide))
      if (length(present_codes) > 0) {
        full[, (present_codes) := lapply(.SD, function(x) fifelse(is.na(x), 0L, x)),
             .SDcols = present_codes]
      }

      setcolorder(full, c("idp", study_codes))

      fname <- sprintf("Links_%s_%s_Sex_%s_Age_%d_Year_%d_%d.csv.gz",
                        COUNTRY, CARE_TYPE, sex_label, ag, w$year1, w$year2)
      fwrite(full[, -"idp"], file.path(out_dir, fname), col.names = TRUE, compress = "gzip")
      n_files <- n_files + 1L
    }
  }
  cat(sprintf("Window %d-%d done.\n", w$year1, w$year2))
}

cat(sprintf("\nFiles written: %d\n", n_files))
