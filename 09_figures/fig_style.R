#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Shared style of the figures (age-group labels, ICD-10 chapter colours and names).
# Usage: sourced by the scripts in 09_figures

suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})

AGE <- c("0-10","10-20","20-30","30-40","40-50","50-60","60-70","70-80","80-90","90+")
AGE_LAB <- c("0-9","10-19","20-29","30-39","40-49","50-59","60-69","70-79","80-89","90+")
age_lab <- function(x) { x <- as.character(x); x[x == ">90"] <- "90+"; y <- AGE_LAB[match(x, AGE)]; ifelse(is.na(y), x, y) }
age_factor <- function(x) factor(age_lab(x), levels = AGE_LAB)
transition_lab <- function(a, b) paste(age_lab(a), "to", age_lab(b))

CHAPTER_NAME <- c(I = "Infectious", II = "Neoplasms", III = "Blood/immune", IV = "Endocrine/metabolic",
                  V = "Mental/behavioural", VI = "Nervous", VII = "Eye", VIII = "Ear", IX = "Circulatory",
                  X = "Respiratory", XI = "Digestive", XII = "Skin", XIII = "Musculoskeletal",
                  XIV = "Genitourinary", XV = "Pregnancy", XVI = "Perinatal", XVII = "Congenital",
                  XVIII = "Symptoms", XIX = "Injury/poisoning", XX = "External causes", XXI = "Health services",
                  XXII = "Special codes")
CHAP_RANGES <- data.table(
  lo = c("A00","C00","D50","E00","F00","G00","H00","H60","I00","J00","K00","L00","M00","N00","O00","P00","Q00","R00","S00","V01","Z00","U00"),
  hi = c("B99","D48","D89","E90","F99","G99","H59","H95","I99","J99","K93","L99","M99","N99","O99","P96","Q99","R99","T98","Y98","Z99","U99"),
  rom = c("I","II","III","IV","V","VI","VII","VIII","IX","X","XI","XII","XIII","XIV","XV","XVI","XVII","XVIII","XIX","XX","XXI","XXII"))
chapter_name <- function(x) {
  x <- as.character(x)
  rom <- sub("^([IVXL]+)([^A-Za-z].*)?$", "\\1", x)
  out <- unname(CHAPTER_NAME[rom])
  is_code <- is.na(out) & grepl("^[A-Z][0-9]{2}", x)
  if (any(is_code)) out[is_code] <- vapply(substr(x[is_code], 1, 3), function(cd) {
    k <- which(CHAP_RANGES$lo <= cd & cd <= CHAP_RANGES$hi); if (length(k)) CHAPTER_NAME[[CHAP_RANGES$rom[k[1]]]] else NA_character_ }, "")
  ifelse(is.na(out), x, out)
}

POP_COL <- c(Women = "#B6453A", Men = "#4A75A9", Combined = "#39767E")
POP_EN  <- c(mujeres = "Women", hombres = "Men", total = "Combined", Women = "Women", Men = "Men", Combined = "Combined")

theme_paper <- function(base = 9) theme_minimal(base_size = base) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = base + 2),
        strip.text = element_text(face = "bold"), axis.title = element_text(size = base))
theme_set(theme_paper())

save_fig <- function(p, file, w, h) {
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  if (capabilities("aqua")) { grDevices::quartz(type = "pdf", file = file, width = w, height = h, bg = "white"); print(p); invisible(dev.off()) }
  else if (capabilities("cairo")) ggsave(file, p, width = w, height = h, device = cairo_pdf)
  else ggsave(file, p, width = w, height = h)
  png_file <- sub("\\.pdf$", ".png", file)
  ggsave(png_file, p, width = w, height = h, dpi = 300, bg = "white")
  cat("saved", file, "and", basename(png_file), "\n")
}
FIG_OUT <- "age_manuscript_figures_tables/final_figures"; dir.create(FIG_OUT, showWarnings = FALSE, recursive = TRUE)
