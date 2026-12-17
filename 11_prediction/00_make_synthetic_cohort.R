#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Small synthetic cohort (no real data) with the structure the prediction scripts read, to test them end to end.
# Some associations are stronger in young or in old patients on purpose, so the age-specific model should win.
# --links and --strength set how many associations are added and how strong they are at their peak age.
# Usage: Rscript 11_prediction/00_make_synthetic_cohort.R --out synthetic_prediction --n 40000

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
get <- function(flag, default) { i <- match(flag, args); if (is.na(i)) default else args[i + 1] }
OUT <- get("--out", "synthetic_prediction")
N   <- as.integer(get("--n", "40000"))
NLINKS   <- as.integer(get("--links", "90"))
STRENGTH <- as.numeric(get("--strength", "0.6"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
set.seed(7)

codes <- sprintf("X%02d", 1:60)
birth <- as.Date("1920-01-01") + sample(0:(365 * 85), N, replace = TRUE)
pop <- data.table(idp = sprintf("P%06d", 1:N), dnaix = as.IDate(birth))
start <- as.Date("2008-01-01"); end <- as.Date("2018-12-31")

links <- data.table(A = sample(codes, NLINKS, TRUE), B = sample(codes, NLINKS, TRUE))[A != B]
links <- unique(links)
links[, `:=`(peak = sample(c(15, 35, 55, 75), .N, TRUE), strength = runif(.N, STRENGTH / 2.4, STRENGTH))]
base_rate <- runif(length(codes), 0.002, 0.02); names(base_rate) <- codes

Ai <- match(links$A, codes); Bi <- match(links$B, codes)
nc <- length(codes); span <- as.integer(end - start)
ev <- vector("list", N)
for (i in seq_len(N)) {
  age_mid <- as.numeric(start - birth[i]) / 365.25 + 5
  rate <- base_rate * exp(0.015 * (age_mid - 40))
  has <- runif(nc) < pmin(rate * 11, 0.9)
  dt <- rep(NA_real_, nc)
  dt[has] <- as.numeric(start) + sample(0:span, sum(has), TRUE)
  age_a <- (dt[Ai] - as.numeric(birth[i])) / 365.25
  p <- links$strength * exp(-((age_a - links$peak) / 18)^2)
  fire <- has[Ai] & !has[Bi] & runif(nrow(links)) < p
  if (any(fire)) {
    dB <- dt[Ai][fire] + sample(30:1800, sum(fire), TRUE)
    ok <- dB <= as.numeric(end)
    if (any(ok)) {
      nb <- data.table(b = Bi[fire][ok], d = dB[ok])[, .(d = min(d)), by = b]
      has[nb$b] <- TRUE; dt[nb$b] <- nb$d
    }
  }
  if (any(has)) ev[[i]] <- data.table(idp = pop$idp[i], cod = codes[has], dat = as.Date(dt[has], origin = "1970-01-01"))
}
cohort <- rbindlist(ev)[, .(idp, cod, dat)]
saveRDS(cohort, file.path(OUT, "cohort.rds"))
saveRDS(pop, file.path(OUT, "pop_birthdates.rds"))
cat(sprintf("cohort: %d events, %d individuals, %d codes\n", nrow(cohort), uniqueN(cohort$idp), uniqueN(cohort$cod)))
