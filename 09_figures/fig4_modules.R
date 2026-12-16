#### This code has been developed by Jon Sanchez-Valle at BSC ####
# Figure 4. Multilayer comorbidity modules across age.
# Usage: Rscript 09_figures/fig4_modules.R --dir multilayer_modules/ml_out --rate 0.15

source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "fig_style.R"))
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- which(args == flag); if (length(i) == 0) return(default); args[i + 1]
}
DIR      <- get_arg("--dir", "multilayer_modules/ml_out")
RATE     <- format(as.numeric(get_arg("--rate", "0.15")), nsmall = 1)
DISEASES <- strsplit(get_arg("--diseases", "M81,S72,E11,F10,F17,F32"), ",")[[1]]
LABELS   <- get_arg("--labels", "icd10_3char_labels.csv")
OUT      <- FIG_OUT; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

AGE <- c("0-10","10-20","20-30","30-40","40-50","50-60","60-70","70-80","80-90","90+")
POP <- c(mujeres = "Women", hombres = "Men", total = "Combined")
COL_POP <- c(Women = "#C0392B", Men = "#2471A3", Combined = "grey35")
rate_lab <- function(r) sprintf("r = %s", sub("\\.0$", "", as.character(as.numeric(r))))

save_pdf <- function(p, file, w, h) invisible(NULL)
theme_set(theme_paper())

CHAP <- data.table(lo = c("A00","C00","D50","E00","F00","G00","H00","H60","I00","J00","K00","L00","M00","N00",
                          "O00","P00","Q00","R00","S00","V01","Z00"),
                   hi = c("B99","D48","D89","E90","F99","G99","H59","H95","I99","J99","K93","L99","M99","N99",
                          "O99","P96","Q99","R99","T98","Y98","Z99"),
                   lab = c("Infectious","Neoplasms","Blood/immune","Endocrine/metabolic","Mental/behavioural",
                           "Nervous","Eye","Ear","Circulatory","Respiratory","Digestive","Skin","Musculoskeletal",
                           "Genitourinary","Pregnancy","Perinatal","Congenital","Symptoms","Injury/poisoning",
                           "External causes","Health services"))
chapter_of <- function(code) vapply(substr(code, 1, 3), function(x) {
  k <- which(CHAP$lo <= x & x <= CHAP$hi); if (length(k)) CHAP$lab[k[1]] else "Other" }, character(1))

read_mod <- function(pop, r) {
  f <- file.path(DIR, "modules", sprintf("modules_%s_r%s.csv", pop, format(as.numeric(r), nsmall = 1)))
  if (!file.exists(f)) return(NULL)
  m <- fread(f)
  nd <- m[, uniqueN(disease), by = module][V1 >= 2, module]
  m <- m[module %in% nd]
  m[, `:=`(population = POP[pop], relax_rate = as.numeric(r), age_i = match(age_band, AGE))]
  m
}

span <- rbindlist(lapply(names(POP), function(p) rbindlist(lapply(c(0.05, 0.15, 0.3), function(r) {
  m <- read_mod(p, r); if (is.null(m)) return(NULL)
  m[, .(n_dec = uniqueN(age_band)), by = .(module, population, relax_rate)]
}))))
span[, n_dec_c := factor(pmin(n_dec, 6), levels = 1:6, labels = c(1:5, "6+"))]
sb <- span[, .N, by = .(population, relax_rate, n_dec_c)][, pct := 100 * N / sum(N), by = .(population, relax_rate)]
pb <- ggplot(sb, aes(n_dec_c, pct, fill = population)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  facet_wrap(~ rate_lab(relax_rate), nrow = 1) +
  scale_fill_manual(values = COL_POP, name = NULL) +
  labs(x = "Decades spanned by the module", y = "Modules (%)")
save_pdf(pb, file.path(OUT, "fig_modules_b_lifespan.pdf"), 7, 2.8)

tr <- rbindlist(lapply(c("mujeres", "hombres"), function(p) rbindlist(lapply(c("0", RATE), function(r) {
  f <- file.path(DIR, "chapter_stability", sprintf("transitions_%s_r%s.csv", p, format(as.numeric(r), nsmall = 1)))
  if (!file.exists(f)) return(NULL)
  d <- fread(f); d[, `:=`(population = POP[p], relax_rate = as.numeric(r))]; d
}))))
set.seed(1)
boot_med <- function(x) { b <- replicate(500, median(sample(x, replace = TRUE))); quantile(b, c(0.025, 0.975)) }
sc <- tr[, { ci <- boot_med(jaccard); .(med = median(jaccard), lo = ci[1], hi = ci[2], n = .N) },
         by = .(population, relax_rate, from_age)]
sc <- sc[n >= 10]
sc[, i := match(from_age, AGE)]
sc[, coupling := ifelse(relax_rate == 0, "Each age group clustered separately (r = 0)", sprintf("Multilayer (%s)", rate_lab(relax_rate)))]
pc <- ggplot(sc, aes(10 * i, med, colour = population, fill = population)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.4) +
  facet_wrap(~ coupling, nrow = 1) +
  scale_colour_manual(values = COL_POP, name = NULL) + scale_fill_manual(values = COL_POP, name = NULL) +
  scale_x_continuous(breaks = seq(10, 90, 10), labels = transition_lab(AGE[1:9], AGE[2:10])) +
  scale_y_continuous(limits = c(0, 1)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Consecutive age groups (years)",
       y = "Module-mate stability\n(median Jaccard, 95% bootstrap CI)")
save_pdf(pc, file.path(OUT, "fig_modules_c_stability_by_age.pdf"), 7, 3)

cs <- fread(file.path(DIR, "chapter_stability", "chapter_stability.csv"))
cs <- cs[n_diseases >= 5 & relax_rate %in% c(0, as.numeric(RATE))]
cs[, chapter := sub("^[IVXL]+ ", "", chapter)]
cs[, population := POP[population]]
ord <- cs[population == "Combined" & relax_rate == as.numeric(RATE)][order(mean_adj_stability), chapter]
cs <- cs[chapter %in% ord]
cs[, chapter := factor(chapter, levels = ord)]
cs[, coupling := ifelse(relax_rate == 0, "r = 0", rate_lab(relax_rate))]
pd <- ggplot(cs, aes(mean_adj_stability, chapter, colour = population, shape = coupling)) +
  geom_point(size = 1.8, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = COL_POP, name = NULL) +
  scale_shape_manual(values = c(1, 16), name = NULL) +
  labs(x = "Module-mate stability (degree-adjusted mean)", y = NULL) +
  guides(colour = guide_legend(nrow = 1), shape = guide_legend(nrow = 1)) +
  theme(legend.box = "vertical")
save_pdf(pd, file.path(OUT, "fig_modules_d_chapter.pdf"), 4.6, 5)

SHORT <- c(M81 = "Osteoporosis", S72 = "Hip fracture", E11 = "Type 2 diabetes", F10 = "Alcohol use",
           F17 = "Tobacco use", F32 = "Depression", N95 = "Menopausal disorders", I10 = "Hypertension",
           J44 = "COPD", I25 = "Ischaemic heart disease", G30 = "Alzheimer disease")
lab <- if (file.exists(LABELS)) { l <- fread(LABELS); setnames(l, 1:2, c("code", "label")); l } else NULL
lab_of <- function(x) {
  if (all(x %in% names(SHORT))) return(paste0(SHORT[x], " (", x, ")"))
  if (is.null(lab)) return(x)
  y <- lab$label[match(x, lab$code)]; ifelse(is.na(y), x, paste0(substr(y, 1, 28), " (", x, ")"))
}
traj <- rbindlist(lapply(c("mujeres", "hombres"), function(p) {
  m <- read_mod(p, RATE); if (is.null(m)) return(NULL)
  pers <- m[, .(n_age = .N), by = .(module, disease)]
  mctx <- m[, .(ctx = names(sort(table(chapter_of(disease)), decreasing = TRUE))[1]), by = module]
  rbindlist(lapply(DISEASES, function(d) {
    x <- m[disease == d]
    if (!nrow(x)) return(NULL)
    rbindlist(lapply(seq_len(nrow(x)), function(k) {
      mates <- m[module == x$module[k] & age_band == x$age_band[k] & disease != d, disease]
      if (!length(mates)) return(NULL)
      top <- pers[module == x$module[k] & disease %in% mates][order(-n_age, disease)][1:min(3, .N), disease]
      data.table(population = POP[p], disease = d, age_band = x$age_band[k], module = x$module[k],
                 context = mctx[module == x$module[k], ctx], n_mates = length(mates),
                 example = paste(top, collapse = " "))
    }))
  }))
}))
traj[, row := paste0(lab_of(disease), " - ", population)]
traj[, row := factor(row, levels = rev(unique(traj[order(match(disease, DISEASES), population)]$row)))]
traj[, age_band := factor(age_band, levels = AGE)]
traj[, few := n_mates < 3]
setorder(traj, row, age_band)
sw <- traj[, .(x = as.integer(age_band)[-1] - 0.5, same = module[-1] == module[-.N],
               adj = diff(as.integer(age_band)) == 1), by = row][adj & !same]
pal <- c("Mental/behavioural" = "#8E44AD", "Respiratory" = "#5DADE2", "Digestive" = "#D68910",
         "Musculoskeletal" = "#7F8C8D", "Injury/poisoning" = "#C0392B", "Endocrine/metabolic" = "#27AE60",
         "Pregnancy" = "#F1948A", "Genitourinary" = "#F4D03F", "Nervous" = "#1F618D", "Circulatory" = "#922B21",
         "Infectious" = "#A9CCE3", "Neoplasms" = "#4D5656", "Symptoms" = "#D5D8DC", "Blood/immune" = "#E59866",
         "Eye" = "#76D7C4", "Skin" = "#F5CBA7", "Ear" = "#ABEBC6", "Other" = "white")
pe <- ggplot(traj, aes(age_band, row)) +
  geom_tile(aes(fill = context, alpha = few), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = example), size = 1.75, lineheight = 0.8) +
  geom_segment(data = sw, aes(x = x, xend = x, y = as.numeric(row) - 0.45, yend = as.numeric(row) + 0.45),
               inherit.aes = FALSE, linewidth = 0.9) +
  scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = 0.35), guide = "none") +
  scale_fill_manual(values = pal, name = "Main chapter of module-mates", drop = TRUE) +
  scale_x_discrete(drop = FALSE, labels = age_lab) +
  labs(x = "Age group (years)", y = NULL) +
  guides(fill = guide_legend(nrow = 2, title.position = "top")) +
  theme(panel.grid = element_blank(), legend.position = "bottom")
save_pdf(pe, file.path(OUT, "fig_modules_e_trajectories.pdf"), 9.5, 0.32 * uniqueN(traj$row) + 2.2)
fwrite(traj, file.path(OUT, "trajectories_selected_diseases.csv"))

schematic <- function() {
  L <- data.table(layer = 1:3, lab = paste(c("30-39", "40-49", "50-59"), "years"), y0 = c(3.4, 1.7, 0))
  poly <- L[, .(x = c(0, 7.2, 8.0, 0.8), y = y0 + c(0, 0, 1.1, 1.1)), by = .(layer, lab)]
  N <- data.table(node = c("A", "B", "C", "D", "E", "F", "G"),
                  xr = c(0.9, 1.9, 2.8, 3.8, 4.8, 5.6, 6.3), yr = c(0.75, 0.3, 0.8, 0.45, 0.8, 0.3, 0.75))
  mod <- rbind(data.table(layer = 1, node = N$node, module = c("1","1","1","2","2","2","2")),
               data.table(layer = 2, node = N$node, module = c("1","1","1","2","2","2","2")),
               data.table(layer = 3, node = N$node, module = c("1","1","1","1","2","2","2")))
  nd <- merge(merge(mod, N, by = "node"), L, by = "layer")[, `:=`(x = xr + 0.8 * yr, y = y0 + yr * 1.0)]
  E1 <- data.table(from = c("A","A","B","D","D","E","E","F","D"), to = c("B","C","C","E","F","F","G","G","G"))
  E3 <- data.table(from = c("A","A","B","D","D","E","E","F"), to = c("B","C","C","B","C","F","G","G"))
  E <- rbind(cbind(layer = 1, E1), cbind(layer = 2, E1), cbind(layer = 3, E3))
  ed <- merge(merge(E, nd[, .(layer, from = node, x1 = x, y1 = y)], by = c("layer", "from")),
              nd[, .(layer, to = node, x2 = x, y2 = y)], by = c("layer", "to"))
  cp <- merge(nd[layer < 3, .(node, layer, x1 = x, y1 = y)], nd[layer > 1, .(node, layer = layer - 1, x2 = x, y2 = y)], by = c("node", "layer"))
  ang <- seq(0, 2 * pi, length.out = 25)[-25]
  hull <- nd[, {pts <- rbindlist(lapply(seq_len(.N), function(i) data.table(x = x[i] + 0.42 * cos(ang), y = y[i] + 0.42 * sin(ang))))
                pts[chull(x, y)]}, by = .(layer, module)]
  sw <- nd[node == "D" & layer == 3]
  ggplot() +
    geom_polygon(data = poly, aes(x, y, group = layer), fill = "grey97", colour = "grey70", linewidth = 0.3) +
    geom_polygon(data = hull, aes(x, y, group = interaction(layer, module), fill = module), alpha = 0.22, colour = NA) +
    geom_segment(data = cp, aes(x1, y1, xend = x2, yend = y2), linetype = "dashed", colour = "grey55", linewidth = 0.3) +
    geom_segment(data = ed, aes(x1, y1, xend = x2, yend = y2), colour = "grey35", linewidth = 0.55) +
    geom_point(data = nd, aes(x, y, fill = module), shape = 21, size = 5, colour = "white", stroke = 0.6) +
    geom_text(data = nd, aes(x, y, label = node), size = 2.4, colour = "white", fontface = "bold") +
    geom_point(data = sw, aes(x, y), shape = 21, size = 8, colour = "black", fill = NA, stroke = 0.7) +
    geom_text(data = L, aes(-0.15, y0 + 0.55, label = lab), hjust = 1, size = 2.7) +
    annotate("text", x = 8.5, y = c(3.95, 2.25, 0.55), hjust = 0, size = 2.3, colour = "grey25", lineheight = 0.9,
             label = c("Node: one disease in one age group.\nShaded area: a module, diagnoses more\nstrongly connected with one another\nthan with the rest of the network",
                       "Dashed line: the same disease in the\nnext age group (coupling, relax rate r).\nA module keeps its identity (colour)\nwhile its connections persist",
                       "Circled: D changes module. Its\nstrongest connections are now with\nB and C, so it moves from the blue\nmodule to the orange one")) +
    scale_fill_manual(values = c("1" = "#D98B3F", "2" = "#4A75A9"), guide = "none") +
    coord_equal(xlim = c(-1.6, 12.4), clip = "off") + theme_void(base_size = 9) +
    theme(plot.tag = element_text(face = "bold", size = 11), plot.margin = margin(5, 25, 5, 5))
}
pa <- schematic()

comb <- ((pa | pb) + plot_layout(widths = c(1.25, 1))) / pc / ((pd | pe) + plot_layout(widths = c(1, 2.6))) + plot_layout(heights = c(1.1, 1, 2.3)) +
  plot_annotation(tag_levels = "a")
save_fig(comb, file.path(OUT, "Figure4_modules.pdf"), 13, 14)
