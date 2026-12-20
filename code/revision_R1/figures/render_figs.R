# Revision R1, Figs 3-7 drafts (D40), style of the approved Fig. 2 pilot (variant 2). Spec: FIGURE_LEGENDS_draft8.md (K14 redraw).
# Data: 05_figures/data/fig*.tsv (prep_figs.py). 170 mm wide; 9 pt axes, 7 pt in-panel text and keys, 11 pt bold letters.
suppressMessages({library(ggplot2); library(patchwork); library(data.table); library(jsonlite)})
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
source(file.path(here, "..", "..", "repo", "code", "figures", "theme_publication_ckm.R"))
source(file.path(here, "style_c55.R")); theme_set(theme_c55()); D <- file.path(here, "data"); PT7 <- 7 / .pt
MN <- function(b) sub("-", "\u2212", scales::number(b, big.mark = ""), fixed = TRUE)  # true minus sign in tick labels (C21)
FX <- fromJSON(file.path(D, "figs_facts.json")); rd <- function(f) fread(file.path(D, f))
LO <- "#2166AC"; HI <- "#B2182B"; REF <- "grey45"; DIET <- FAMCOL[["Diet or lifestyle"]]; SURG <- FAMCOL[["Bariatric surgery"]]
# intervention families, fixed across Figs 1a, 5b and 7a (C20): diet orange, surgery blue, drug purple
D1 <- scales::label_number(accuracy = 0.1)  # one decimal on every correlation and ratio axis
inkey <- function(x, y) theme(legend.position = c(x, y), legend.justification = c(x, y), legend.box.margin = margin(0, 0, 0, 0), legend.background = element_rect(fill = "white", colour = NA))
key <- theme(plot.margin = margin(4, 10, 4, 4), legend.position = "bottom", legend.direction = "vertical", legend.text = element_text(size = 7),
             legend.title = element_text(size = 7), legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(8, "pt"), legend.box.margin = margin(-6, 0, 0, 0), legend.justification = "left")
tag <- theme(plot.tag = element_text(size = 11, face = "bold"), plot.tag.position = c(0, 1))
T <- function(p, l) wrap_elements(full = p + labs(tag = l) + tag)
f2 <- function(x) formatC(x, format = "f", digits = 2)
save <- function(fig, name, h) { out <- file.path(here, "out"); pdf_path <- file.path(out, paste0(name, ".pdf"))
  ggsave(pdf_path, fig, width = 170, height = h, units = "mm", device = cairo_pdf)
  png::writePNG(pdftools::pdf_render_page(pdf_path, page = 1, dpi = 300, numeric = TRUE), file.path(out, paste0(name, ".png")), dpi = 300); cat("saved", name, "\n") }
which_fig <- Sys.getenv("FIGS", "3,4,5,6,7"); want <- function(i) as.character(i) %in% strsplit(which_fig, ",")[[1]]

if (want(3)) {
  # data file names keep the first lettering: fig3b.tsv = enzymes (now panel c), fig3c.tsv = correlation with bypass (now panel b)
  a <- rd("fig3a.tsv"); a[, label := ETAL(label)]; a[, label := factor(label, rev(label))]
  pa <- ggplot(a, aes(estimate, label)) + geom_vline(xintercept = c(0, 1), linewidth = 0.3, colour = "grey60") +  # 0 and 1 are reference values, not chance: solid lines
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.4, orientation = "y", colour = DIET) + geom_point(size = 1.9, colour = DIET) +
    annotate("text", x = c(0.03, 0.97), y = 2.72, label = c("back to\nbaseline", "no change\nafter diet"), hjust = c(0, 1), vjust = 0.5, size = PT7, lineheight = 0.9, colour = "grey30") +
    scale_x_continuous(limits = c(-0.1, 1.1), breaks = c(0, 0.5, 1), labels = D1, expand = c(0, 0)) + scale_y_discrete(expand = expansion(add = c(0.6, 1.0))) +
    labs(x = "Later-visit change /\nend-of-diet change", y = NULL) + theme(axis.text.y = element_text(size = 7)) + key
  cc <- rd("fig3c.tsv"); cc[, cohort := ETAL(cohort)]; cc[, lab := paste0(cohort, " (n = ", n, ")")]; cc[, lab := factor(lab, rev(unique(lab)))]
  PH <- c("End of diet", "During the program", "Later visit", "Stable weight, about 10 months"); cc[, phase := factor(phase, PH)]
  pc <- ggplot(cc, aes(rho, lab, colour = phase, shape = phase)) + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.4, orientation = "y", position = position_dodge(width = 0.55), show.legend = FALSE) +
    geom_point(size = 1.9, stroke = 0.6, fill = "white", position = position_dodge(width = 0.55)) +
    scale_colour_manual(values = rep(DIET, 4), name = "Diet sample") + scale_shape_manual(values = c(16, 17, 21, 22), name = "Diet sample") +
    scale_x_continuous(limits = c(-0.05, 0.65), breaks = c(0, 0.2, 0.4, 0.6), labels = D1) +
    labs(x = "Spearman correlation with the response\n2 years after gastric bypass", y = NULL) + theme(axis.text.y = element_text(size = 7)) + key + guides(colour = guide_legend(ncol = 2), shape = guide_legend(ncol = 2)) + theme(legend.title = element_blank())  # no empty corner: key below, two columns
  b <- rd("fig3b.tsv"); G <- c("ACLY", "ACACA", "FASN", "ELOVL6", "SCD"); b[, gene := factor(gene, G)]
  V <- c("End of diet", "Later visit", "2 years", "5 years"); b[, visit := factor(visit, V)]
  b[, cohort := factor(cohort, c("DiOGenes", "Vink", "Kerr, gastric bypass"), c("DiOGenes (n = 107)", "Vink et al. (n = 46)", "Kerr et al., gastric bypass (n = 49 and 36)"))]
  pb <- ggplot(b, aes(gene, mean_log2_change, colour = visit, shape = visit)) + geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.4, position = position_dodge(width = 0.5), show.legend = FALSE) +
    geom_point(size = 1.7, stroke = 0.6, fill = "white", position = position_dodge(width = 0.5)) + facet_wrap(~cohort, nrow = 1) +
    scale_colour_manual(values = c(DIET, DIET, SURG, SURG), name = NULL, labels = c("End of diet", "Later visit", "2 years after bypass", "5 years after bypass")) + scale_shape_manual(values = c(16, 21, 17, 24), name = NULL, labels = c("End of diet", "Later visit", "2 years after bypass", "5 years after bypass")) +
    labs(x = NULL, y = expression(log[2] * " change from baseline")) + scale_y_continuous(labels = MN) +
    theme(axis.text.x = element_text(size = 7, face = "italic", angle = 45, hjust = 1), strip.text = element_text(size = 7), legend.position = "bottom", legend.direction = "horizontal",
          legend.text = element_text(size = 7), legend.key.size = unit(8, "pt"), legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-6, 0, 0, 0), plot.margin = margin(4, 10, 4, 4))
  # layout of C20: ratio (a) and correlation with bypass (b) on top, enzymes (c) across the full width
  toprow <- wrap_elements(full = (pa + labs(tag = "a") + tag) + (pc + labs(tag = "b") + tag) + plot_layout(widths = c(1, 1.9)) + plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0))))  # not wrapped inside: the two plot areas and x-axes align
  save(wrap_plots(toprow, T(pb, "c"), ncol = 1, heights = c(1, 1.15)), "Fig3_draft", 115)
}
ggpubr_free_legend <- function(p) { g <- ggplotGrob(p + theme(legend.position = "bottom", legend.justification = "left")); g$grobs[[which(g$layout$name == "guide-box-bottom")]] }
if (want(4)) {
  r5 <- fread(file.path(here, "..", "04_analysis", "p8_summary.tsv"))[statistic == "retained_5y"]; stopifnot(nrow(r5) == 1)
  a <- rd("fig4a.tsv"); a[, label := factor(label, rev(label))]
  pa <- ggplot(a, aes(estimate, label)) + geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.4, orientation = "y") +
    geom_point(aes(shape = label, colour = label), size = 1.9, stroke = 0.5, show.legend = FALSE) + scale_shape_manual(values = c(5, 16)) + scale_colour_manual(values = c(REF, "black")) +
    scale_x_continuous(limits = c(0.5, 1), breaks = c(0.6, 0.8, 1), labels = D1, expand = c(0, 0.01)) + scale_y_discrete(expand = expansion(add = c(0.9, 0.5))) +
    annotate("text", x = 0.51, y = 0.42, label = sprintf("5-year / 2-year change:\n%s (%s to %s)", f2(r5$estimate), f2(r5$lo), f2(r5$hi)), hjust = 0, size = PT7, lineheight = 0.95) +
    labs(x = "Spearman correlation of\nstandardized changes\nbetween halves", y = NULL) + theme(axis.text.y = element_text(size = 7)) + key
  b <- rd("fig4b.tsv"); L <- c("Moved back", "Moved further", "No change between 2 and 12 years"); n <- FX$fig4b
  LL <- c("Moved back between 2 and 12 years", "Moved further in the same direction", "Not changed between 2 and 12 years")  # key wording as the Results (changed = FDR < 0.05)
  lab <- setNames(sprintf("%s (%d)", LL, c(n[["Moved back"]], n[["Moved further"]], n[["No change between 2 and 12 years"]])), L); b[, late := factor(late, rev(L))]; setorder(b, late)
  CS <- Sys.getenv("FIG4_COLS", "A"); C4 <- switch(CS, "A" = c(BACK, SAME_DIR), "B" = c("#762A83", "#1B7837"), "C" = c("#B2182B", "#2166AC"), "D" = c("black", "#E69F00"), c("black", "grey50"))  # colour sets for the author
  pb <- ggplot(b, aes(t_2y, t_late, colour = late)) + geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
    geom_point(size = 0.9, alpha = 0.75, stroke = 0) + scale_colour_manual(values = c("Moved back" = C4[1], "Moved further" = C4[2], "No change between 2 and 12 years" = "grey70"), breaks = L, labels = lab, name = "Proteins in b",
                                                                             guide = guide_legend(override.aes = list(size = 1.7, alpha = 1))) +
    labs(x = "Change at 2 years (paired *t* statistic)", y = "Change between 2 and 12 years<br>(paired *t* statistic)") + scale_x_continuous(labels = MN) + key
  # a is a short panel; the key of b sits under a (C19 section 6)
  V <- Sys.getenv("FIG4_VARIANT", "4"); nm <- if (V == "4" && CS == "A") "Fig4_draft" else paste0("Fig4_variant", V, CS)  # author chose variant 4, colour set A (2026-12-10)  # layout variants for the author
  if (V == "0") { kb <- wrap_elements(full = ggpubr_free_legend(pb)); pb0 <- pb + theme(legend.position = "none")
    save((wrap_plots(T(pa, "a"), kb, ncol = 1, heights = c(1.7, 0.6)) | T(pb0, "b")) + plot_layout(widths = c(1, 1.25)), nm, 75) }
  pb <- pb + guides(colour = guide_legend(title = NULL, override.aes = list(size = 1.7, alpha = 1)))
  if (V == "1")  # key inside b, below the points (y-axis extended), a at full height beside it
    save((T(pa, "a") | T(pb + scale_y_continuous(limits = c(-24, NA), breaks = c(-10, 0, 10)) + inkey(0.99, 0.01), "b")) + plot_layout(widths = c(1, 1.25)), nm, 80)
  if (V == "2")  # key under b's axis; a short, top-aligned
    save((wrap_plots(T(pa, "a"), plot_spacer(), ncol = 1, heights = c(1.3, 1)) | T(pb, "b")) + plot_layout(widths = c(1, 1.25)), nm, 85)
  if (V == "3")  # a as a strip across the top; b below with its key at the right
    save(wrap_plots(T(pa + labs(x = "Spearman correlation of standardized changes between halves"), "a"), T(pb + theme(legend.position = "right", legend.justification = "center", legend.box.margin = margin(0, 0, 0, 6)), "b"), ncol = 1, heights = c(1, 2.6)), nm, 110)
  if (V == "4") {  # no key: the three groups are named in the panel, in their colours
    tx <- data.table(x = c(-25.5, 24.5, -25.5), y = c(19.5, 19.5, -17.5), hj = c(0, 1, 0), late = factor(L, rev(L)), lab = sub(" in the", "\nin the", sub(" between", "\nbetween", lab))); stopifnot(fromJSON(file.path(here, "..", "04_analysis", "p8_yousri.json"))$of_fdr05_2y$same_sign_at_12y == 730)
    pb4 <- pb + geom_text(data = tx, aes(x, y, label = lab, hjust = hj), size = PT7, lineheight = 0.9, vjust = 0.5, show.legend = FALSE, colour = c(C4, "grey35")) +
      scale_y_continuous(limits = c(-20, 21), breaks = c(-10, 0, 10), labels = MN) + theme(legend.position = "none", axis.title.x = element_markdown(size = 9), axis.title.y = element_markdown(size = 9, lineheight = 1.1)) +
      annotate("text", x = 24.5, y = -17.5, label = "Of all 866, 730 kept the same\ndirection at 12 years as at 2", hjust = 1, size = PT7, lineheight = 0.9)
    save((T(pa, "a") | T(pb4, "b")) + plot_layout(widths = c(0.72, 1.28)), nm, 72) }
}
if (want(5)) {
  # the ~71,000 points as one 600-dpi transparent image inside the vector panel; one vector point per group stays so the key is drawn
  RASTER <- function(d, x, y, lv, cols, sz, al) { xr <- range(d[[x]]); yr <- range(d[[y]]); xr <- xr + c(-1, 1) * 0.03 * diff(xr); yr <- yr + c(-1, 1) * 0.03 * diff(yr)
    f <- tempfile(fileext = ".png"); ragg::agg_png(f, width = 66, height = 60, units = "mm", res = 600, background = "transparent")
    print(ggplot(d, aes(.data[[x]], .data[[y]])) + geom_point(aes(size = changed, alpha = changed, colour = changed), stroke = 0) + scale_size_manual(values = sz) + scale_alpha_manual(values = al) + scale_colour_manual(values = cols) +
            scale_x_continuous(limits = xr, expand = c(0, 0)) + scale_y_continuous(limits = yr, expand = c(0, 0)) + theme_void() + theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0), plot.background = element_blank(), panel.background = element_blank()))
    dev.off(); annotation_raster(png::readPNG(f), xr[1], xr[2], yr[1], yr[2], interpolate = TRUE) }
  sc <- function(d, x, y, lv, cols, xl, yl, txt, sz, ylo) { d[, changed := factor(changed, lv)]; setorder(d, changed); n <- table(d$changed)
    ggplot(d, aes(.data[[x]], .data[[y]], colour = changed)) + geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
      RASTER(d, x, y, lv, setNames(cols, lv), setNames(sz, lv), setNames(c(0.5, 0.6, 0.9, 0.9), lv)) + geom_point(data = d[!duplicated(changed)], aes(size = changed), alpha = 0, stroke = 0) + scale_size_manual(values = setNames(sz, lv), guide = "none") + 
      scale_colour_manual(values = setNames(cols, lv), breaks = rev(lv), labels = sprintf("%s (%s)", rev(lv), format(as.integer(n[rev(lv)]), big.mark = ",", trim = TRUE)), name = "Changed (FDR < 0.05):",
                                                                             guide = guide_legend(override.aes = list(size = 1.7, alpha = 1))) +
      annotate("text", x = -Inf, y = Inf, label = txt, hjust = -0.06, vjust = 1.5, size = PT7) + labs(x = xl, y = yl) + scale_y_continuous(limits = range(d[[y]]) * 1.03 + c(0, ylo), breaks = -2:2, labels = MN) + scale_x_continuous(limits = range(d[[x]]) * 1.03, labels = MN) + key + guides(colour = guide_legend(ncol = 2, byrow = TRUE, title.position = "top", override.aes = list(size = 1.7, alpha = 1))) }  # key below the axis, axes trimmed to the data
  a <- rd("fig5a.tsv"); f <- FX$fig5a
  pa <- sc(a, "d_lcd", "d_vlcd", c("Neither", "Very-low-calorie only", "Low-calorie only", "Both arms"), c("grey75", BACK, SAME_DIR, "black"),  # not the family colours: both arms are diets
          
           "Standardized change,\nlow-calorie diet (n = 24)", "Standardized change,\nvery-low-calorie diet (n = 24)", sprintf("ρ = %s (%s to %s)", f2(f$rho), f2(f$lo), f2(f$hi)), c(0.6, 0.6, 0.8, 0.8), 0.25)
  b <- rd("fig5b.tsv"); f <- FX$fig5b
  pb <- sc(b, "d_diet", "d_surgery", c("Neither", "Surgery only", "Diet only", "Both groups"), c("grey75", SURG, DIET, "black"),
           "Standardized change,\ndiet program (n = 28)", "Standardized change,\nbariatric surgery (n = 25)", sprintf("ρ = %s (%s to %s)", f2(f$rho), f2(f$lo), f2(f$hi)), c(0.6, 0.6, 1.6, 1.6), 0.3)
  save(T(pa, "a") | T(pb, "b"), "Fig5_draft", 90)
}
if (want(6)) {
  a <- rd("fig6a.tsv"); f <- FX$fig6a; L <- c(sprintf("Changed in By-Band-Sleeve (%d)", f$changed_bbs), sprintf("Not changed (%d)", f$shared - f$changed_bbs))
  a[, grp := factor(ifelse(changed_bbs, L[1], L[2]), rev(L))]; setorder(a, grp)
  pa <- ggplot(a, aes(z_bbs, z_yousri, colour = grp)) + geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
    geom_point(size = 0.9, alpha = 0.75, stroke = 0) + scale_colour_manual(values = setNames(c("black", "grey70"), L), breaks = L, name = NULL, guide = guide_legend(override.aes = list(size = 1.7, alpha = 1))) +
    annotate("text", x = -Inf, y = Inf, label = sprintf("ρ = %s, %d proteins", f2(f$rho), f$shared), hjust = -0.06, vjust = 1.5, size = PT7) +
    labs(x = "Change in By-Band-Sleeve\n(effect / standard error)", y = "Change 2 years after bypass,<br>Yousri et al. (paired *t* statistic)") + scale_y_continuous(limits = c(-25, NA), breaks = c(-20, -10, 0, 10, 20), labels = MN) + scale_x_continuous(labels = MN) + key + inkey(0.99, 0.01) + theme(axis.title.y = element_markdown(size = 9, lineheight = 1.1))
  b <- rd("fig6b.tsv"); b[, label := ETAL(label)]; b[, label := factor(label, rev(label))]
  pb <- ggplot(b, aes(share, label, fill = design)) + geom_col(width = 0.6) + geom_vline(xintercept = 0.5, linewidth = 0.3, linetype = "22", colour = CHANCE) +
    geom_text(aes(x = 0.02, label = sprintf("%d of %d", opposite_to_bmi, with_reference), colour = design), hjust = 0, size = PT7, show.legend = FALSE) + scale_colour_manual(values = c("Within-person change" = "white", "Randomized comparison" = "black")) +
    annotate("text", x = 0.48, y = 5.62, label = "expected by chance", size = PT7, hjust = 1, colour = "grey30") +
    scale_fill_manual(values = c("Within-person change" = "grey25", "Randomized comparison" = "grey80"), breaks = c("Within-person change", "Randomized comparison"), name = NULL) +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = scales::percent_format(accuracy = 1), expand = c(0, 0)) + scale_y_discrete(expand = expansion(add = c(0.5, 0.9))) +
    labs(x = "Changed proteins that moved opposite\nto the effect of BMI", y = NULL) + theme(axis.text.y = element_text(size = 7)) + key
  save(T(pa, "a") | T(pb, "b"), "Fig6_draft", 80)
}
if (want(7)) {
  a <- rd("fig7a.tsv"); FAMS <- c("Diet or lifestyle", "Bariatric surgery", "Diet and surgery", "Drug", "Exercise"); a[, family := factor(family, FAMS)]
  a[, row := factor(paste(sub(" tissue$", "", tissue_group), tolower(layer)))]; tot <- a[, .(n = sum(comparisons)), by = row]; a[, row := factor(row, tot[order(n)]$row)]
  pa <- ggplot(a, aes(comparisons, row, fill = family)) + geom_col(width = 0.65, position = position_stack(reverse = TRUE)) + geom_text(data = tot, aes(n, row, label = n), inherit.aes = FALSE, hjust = -0.4, size = PT7) +
    scale_fill_manual(values = FAMCOL, name = NULL) +
    scale_x_continuous(limits = c(0, 21.5), breaks = c(0, 5, 10, 15), expand = c(0, 0)) + labs(x = sprintf("Comparisons\n(%d from %d panels)", FX$fig7a$comparisons, FX$fig7a$panels), y = NULL) + theme(axis.text.y = element_text(size = 7)) + key +
    theme(legend.location = "plot", legend.key.size = unit(6.5, "pt"), legend.box.margin = margin(-2, 0, 0, 0), plot.margin = margin(4, 4, 4, 4), axis.title.x = element_text(size = 9, hjust = 1)) + guides(fill = guide_legend(ncol = 2))  # key below: the narrow panel has no free corner
  f <- FX$fig7c
  pc <- ggplot(data.table(share = f$share_one_direction), aes(share, "Observed")) + geom_col(width = 0.5, fill = "grey75") + geom_text(aes(label = scales::percent(share, accuracy = 1)), hjust = -0.25, size = PT7) +
    annotate("segment", x = f$chance, xend = f$chance, y = 0.55, yend = 1.75, linewidth = 0.3, linetype = "22", colour = CHANCE) +
    annotate("text", x = f$chance, y = 1.98, label = sprintf("expected by chance, %s", scales::percent(f$chance, accuracy = 1)), hjust = 0.5, size = PT7, colour = "grey30") +
    scale_x_continuous(limits = c(0, 0.5), breaks = c(0, 0.25, 0.5), labels = scales::percent_format(accuracy = 1), expand = c(0, 0)) + scale_y_discrete(expand = expansion(add = c(0.45, 1.2))) +
    labs(x = sprintf("CpG sites moving one way in all\n%d blood methylome cohorts", f$cohorts), y = NULL, title = " ") + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.text.x = element_text(hjust = c(0, 0.5, 1)), plot.margin = margin(4, 4, 4, 4))
  # ---- full Fig. 7 draft (a-d): b = what the atlas returns for SCD (prep_fig7b.py, read from the built site tables); d = schematic of the two template files
  b <- rd("fig7b.tsv"); stopifnot(nrow(b) == 31, uniqueN(b$panel) == 23); stopifnot(min(b$lo, na.rm = TRUE) > -2.3)  # no interval may fall outside the axis and be dropped
  b[, tissue := factor(sub(" ", "\n", tissue), c("Adipose\ntissue", "Liver", "Skeletal\nmuscle", "Blood"))]; b[, family := factor(family, FAMS)]
  RN <- c("Castaner et al." = "Casta\u00f1er et al.", "Sanchez-Lopez et al." = "S\u00e1nchez-L\u00f3pez et al.", "Barberio et al. 2016" = "Barberio et al. 2016\u2020"); stopifnot(names(RN) %in% b$panel); b[panel %in% names(RN), panel := RN[panel]]; b <- b[order(tissue, -seq_len(.N))]; b[, y := factor(seq_len(.N))]
  b[, sig := ifelse(q < 0.05, "FDR < 0.05", "FDR ≥ 0.05")]; XT <- 2.5
  b[, qt := ifelse(q < 0.001, "<0.001", ifelse(q > 0.99, ">0.99", ifelse(q < 0.1, formatC(q, format = "f", digits = 3), formatC(q, format = "f", digits = 2))))]
  pb <- ggplot(b, aes(effect, y, colour = family)) + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.35, na.rm = TRUE) + geom_point(aes(shape = sig), size = 1.6, fill = "white", stroke = 0.6) +
    geom_text(aes(x = XT, label = n), colour = "black", size = PT7, hjust = 1) + geom_text(aes(x = XT + 1.75, label = qt), colour = "black", size = PT7, hjust = 1) +
    facet_grid(tissue ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_colour_manual(values = FAMCOL, guide = "none") + scale_shape_manual(values = c("FDR < 0.05" = 16, "FDR ≥ 0.05" = 21), name = NULL) +
    scale_x_continuous(limits = c(-2.3, XT + 1.8), breaks = c(-2, -1, 0, 1), labels = MN, sec.axis = dup_axis(breaks = c(XT - 0.15, XT + 1.3), labels = c("n", "FDR"), name = NULL)) +
    labs(x = "*SCD*, mean change in<br>log<sub>2</sub> expression<br>(each platform\u2019s own scale)", y = NULL) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), strip.text.y.left = element_blank(), axis.title.x = element_markdown(size = 9, hjust = 0, lineheight = 1.1), axis.text.x.top = element_text(size = 7, face = "bold"), axis.ticks.x.top = element_blank(), axis.line.x.top = element_blank(),
          strip.background = element_blank(), panel.spacing = unit(3, "pt"),
          legend.position = "bottom", legend.text = element_text(size = 7), legend.margin = margin(-4, 0, 0, 0), legend.key.size = unit(8, "pt"), plot.margin = margin(4, 4, 2, 4))
  b[, first := !duplicated(panel, fromLast = TRUE)]; b[panel == "Magkos et al.", comparison := "baseline to stable weight"]; b[comparison == "baseline to post (both routes)", comparison := "both routes"]
  ptx <- ggplot(b, aes(y = y)) + geom_text(aes(x = 0.47, label = comparison), hjust = 0, size = PT7) + geom_text(aes(x = 0, label = ifelse(first, panel, "")), hjust = 0, size = PT7) +  # one data set for both layers: a subset layer reorders the discrete axis
    facet_grid(tissue ~ ., scales = "free_y", space = "free_y", switch = "y") + scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + theme_void() +
    theme(strip.placement = "outside", strip.text.y.left = element_text(size = 7, angle = 90, face = "bold", lineheight = 0.9, margin = margin(0, 3, 0, 0)), panel.spacing = unit(3, "pt"), plot.margin = margin(4, 0, 2, 4))
  bx <- function(x0, x1, y0, y1, title, body) list(annotate("rect", xmin = x0, xmax = x1, ymin = y0, ymax = y1, fill = "grey96", colour = "grey40", linewidth = 0.3),
    annotate("text", x = x0 + 0.025, y = y1 - 0.03, label = title, hjust = 0, vjust = 1, size = PT7, fontface = "bold", lineheight = 0.9), annotate("text", x = x0 + 0.025, y = y1 - 0.17, label = body, hjust = 0, vjust = 1, size = PT7, lineheight = 0.95))
  ar <- function(x) annotate("segment", x = x, xend = x, y = 0.33, yend = 0.255, arrow = arrow(length = unit(4, "pt")), linewidth = 0.4)
  pd <- ggplot() + bx(0, 0.485, 0.33, 1, "1. One line\nof details", "name, layer, tissue,\nplatform, design,\nintervention, time,\nphase, participants,\nweight change,\naccession, citation,\nlicense") +
    bx(0.515, 1, 0.33, 1, "2. One effect\ntable", "feature, effect, se,\nn, p, d; one row\nper gene, protein,\nmetabolite or\nCpG site") + ar(0.2425) + ar(0.7575) +
    annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 0.25, fill = "white", colour = "black", linewidth = 0.4) +
    annotate("text", x = 0.025, y = 0.22, label = "In the atlas", hjust = 0, vjust = 1, size = PT7, fontface = "bold") +
    annotate("text", x = 0.025, y = 0.15, label = "FDR added; searchable beside the other\ncohorts; no individual-level data", hjust = 0, vjust = 1, size = PT7, lineheight = 0.95) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") + labs(title = " ") + theme_void() + theme(plot.title = element_text(size = 11), plot.margin = margin(4, 4, 4, 4))
  # a, b on the first row; c and d under a (letters read left to right, top to bottom); b runs the full height
  z <- plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0)))
  left <- wrap_plots(T(pa, "a"), T(pc, "c"), T(pd, "d"), ncol = 1, heights = c(62, 30, 56))
  right <- wrap_elements(full = (ptx + labs(tag = "b") + tag) + pb + plot_layout(widths = c(1.3, 1)) + z)
  save((left | right) + plot_layout(widths = c(55, 115)), "Fig7_draft", 148)
}

if (want("S")) {
  j <- fromJSON(file.path(here, "..", "04_analysis", "p18_step2.json")); a <- fromJSON(file.path(here, "..", "04_analysis", "p18_arms.json")); s1 <- fromJSON(file.path(here, "..", "04_analysis", "p18_step1.json"))
  stopifnot(j$core_measured == 525, j$n_diet == 50, j$n_control == 18)
  g <- function(lab, x, grp) data.table(lab = lab, est = x$estimate, lo = x$lo, hi = min(x$hi, 1), grp = grp)
  d <- rbind(g(sprintf("Diet arms pooled (n = %d)", j$n_diet), j$T1_diet_share, "Schutte et al. (GSE197285)"),
             g(sprintf("High-quality diet (n = %d)", a$ER_high_quality$n), a$ER_high_quality, "Schutte et al. (GSE197285)"),
             g(sprintf("Low-quality diet (n = %d)", a$ER_low_quality$n), a$ER_low_quality, "Schutte et al. (GSE197285)"),
             g(sprintf("Habitual-diet controls (n = %d)", j$n_control), j$T2_control_share, "Schutte et al. (GSE197285)"),
             g("Diet arms against controls", j$T2_contrast_share, "Schutte et al. (GSE197285)"))
  NM <- c(gse84046_adipose = "Van Bussel et al.", gse141221_adipose = "DiOGenes", gse43471_adipose = "Campbell et al.", gse77962_adipose = "Vink et al.")
  k <- grep("3_of_3$", names(s1), value = TRUE); stopifnot(length(k) == 4)
  d <- rbind(d, rbindlist(lapply(k, function(x) data.table(lab = sprintf("%s (n = %d; %d genes)", NM[sub("\\|.*", "", x)], s1[[x]]$n_left_out, s1[[x]]$genes), est = s1[[x]]$same_sign_share, lo = NA_real_, hi = NA_real_, grp = "Defining cohorts, each left out in turn"))))
  d[, grp := factor(grp, unique(grp))]; d[, lab := factor(lab, rev(lab))]; d[, kind := ifelse(is.na(lo), "Left-out cohort", "Schutte et al.")]
  p <- ggplot(d, aes(est, lab)) + geom_vline(xintercept = 0.5, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4, na.rm = TRUE) + geom_point(aes(shape = kind), size = 2, fill = "white", stroke = 0.6, show.legend = FALSE) +
    geom_text(aes(x = 1.04, label = scales::percent(est, accuracy = 1)), hjust = 0, size = PT7) + scale_shape_manual(values = c("Left-out cohort" = 21, "Schutte et al." = 16)) +
    facet_grid(grp ~ ., scales = "free_y", space = "free_y") + scale_x_continuous(limits = c(0.3, 1.1), breaks = seq(0.4, 1, 0.2), labels = scales::percent_format(accuracy = 1)) +
    labs(x = sprintf("Share of the %d measured core genes changing in the core's direction", j$core_measured), y = NULL) +
    theme(axis.text.y = element_text(size = 7), axis.title.x = element_text(size = 9), strip.text.y = element_text(size = 7, angle = 0, hjust = 0, face = "bold"), strip.background = element_blank(), plot.margin = margin(4, 4, 4, 4))
  out <- file.path(here, "out"); pdf_path <- file.path(out, "AdditionalFile_Schutte_core_draft.pdf"); ggsave(pdf_path, p, width = 170, height = 75, units = "mm", device = cairo_pdf)
  png::writePNG(pdftools::pdf_render_page(pdf_path, page = 1, dpi = 300, numeric = TRUE), file.path(out, "AdditionalFile_Schutte_core_draft.png"), dpi = 300); cat("saved AdditionalFile_Schutte_core_draft\n")
}
