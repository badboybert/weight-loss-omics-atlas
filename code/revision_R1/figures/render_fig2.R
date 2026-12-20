# Revision R1, Fig. 2 (D40; K14 redraw: one key line for a and b, d limited to +/-0.15, 160 mm; D87: randomized trial added as panel d, 185 mm). Spec: FIGURE_LEGENDS_draft8.md. Data: 05_figures/data/fig2*.tsv (prep_fig2.py).
# Standard: 170 mm wide; body 9 pt; panel letters 11 pt bold; in-panel text and keys 7 pt; Arial; keys in the graphic.
suppressMessages({library(ggplot2); library(patchwork); library(data.table); library(jsonlite)})
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
source(file.path(here, "..", "..", "repo", "code", "figures", "theme_publication_ckm.R"))
source(file.path(here, "style_c55.R")); theme_set(theme_c55()); D <- file.path(here, "data"); PT7 <- 7 / .pt
MN <- function(b) sub("-", "\u2212", scales::number(b, big.mark = ""), fixed = TRUE)  # true minus sign in tick labels (C21)
facts <- fromJSON(file.path(D, "fig2_facts.json"))
COH <- c("DiOGenes", "Vink et al.", "Campbell et al.", "Van Bussel et al.")
SH <- function(x) x; COHS <- COH  # full names on the figure (C55)
LO <- "#2166AC"; HI <- "#B2182B"; OPP <- BACK; SAME <- SAME_DIR; REF <- "grey45"
key <- theme(plot.margin = margin(4, 10, 4, 4), legend.position = "bottom", legend.direction = "vertical", legend.text = element_text(size = 7), legend.margin = margin(0, 0, 0, 0),
             legend.key.size = unit(8, "pt"), legend.box.margin = margin(-6, 0, 0, 0), legend.justification = "left")
fill_d <- function() scale_fill_gradient2(low = LO, mid = "white", high = HI, midpoint = 0, limits = c(-1.5, 1.5), oob = scales::squish,
  name = "Standardized\nchange (c, f)", breaks = c(-1.5, 0, 1.5), labels = c("≤ −1.5", "0", "≥ 1.5"),
  guide = guide_colourbar(barwidth = unit(5, "pt"), barheight = unit(36, "pt"), ticks = FALSE, theme = theme(legend.text = element_text(size = 7), legend.title = element_text(size = 7))))

# ---- a: ordered pairs, share with the same sign
a <- fread(file.path(D, "fig2a.tsv")); stopifnot(nrow(a) == 12)
a[, first := factor(paste0("First cohort:\n", SH(first)), paste0("First cohort:\n", COHS))]; a[, second := factor(SH(second), rev(COHS))]
W <- c("Pair of cohorts", "Within DiOGenes, same sizes", "Expected by chance (a)")
al <- rbind(a[, .(first, second, x = same_sign, lo = same_sign_lo, hi = same_sign_hi, what = W[1])],
            a[, .(first, second, x = same_sign_ceiling, lo = NA, hi = NA, what = W[2])],
            a[, .(first, second, x = chance, lo = NA, hi = NA, what = W[3])]); al[, what := factor(what, W)]
ch <- al[what == W[3]]; ch[, k := { l <- rev(COHS); l <- l[l %in% as.character(second)]; match(as.character(second), l) }, by = first]; stopifnot(!anyNA(ch$k), all(ch$k %in% 1:3))
pa <- ggplot(al, aes(x, second, shape = what, colour = what)) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.4, na.rm = TRUE, show.legend = FALSE, orientation = "y") + geom_point(data = al[what != W[3]], size = 1.7, stroke = 0.5) +
  geom_segment(data = ch, aes(x = x, xend = x, y = k - 0.5, yend = k + 0.5), linewidth = 0.3, linetype = "22", colour = CHANCE, show.legend = FALSE) +  # chance differs by pair: a stepped dashed line
  facet_grid(first ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_shape_manual(values = c(16, 5, 124), name = NULL) + scale_colour_manual(values = c("black", REF, REF), name = NULL) +
  scale_x_continuous(limits = c(0.4, 1.02), breaks = c(0.5, 0.75, 1), labels = scales::percent_format(accuracy = 1), expand = c(0, 0)) +
  labs(x = "Changed genes with the\nsame sign in the second cohort", y = NULL) +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, size = 7), panel.spacing.y = unit(4, "pt"), axis.text.y = element_text(size = 7)) + key

# ---- b: unordered pairs, correlation
b <- fread(file.path(D, "fig2b.tsv")); stopifnot(nrow(b) == 6)
b[, pair := paste0(SH(first), " – ", SH(second))]; b[, pair := factor(pair, rev(pair))]
br <- b[, .(pair, x = ref)]  # one reference diamond per pair (author, D45)
pb <- ggplot(b, aes(y = pair)) +
  geom_errorbar(aes(xmin = rho_lo, xmax = rho_hi), width = 0, linewidth = 0.4, orientation = "y") +
  geom_point(data = br, aes(x = x, shape = "Within DiOGenes, same sizes", colour = "Within DiOGenes, same sizes"), size = 1.7, stroke = 0.5, show.legend = FALSE) +
  geom_point(aes(x = rho, shape = "Pair of cohorts", colour = "Pair of cohorts"), size = 1.7, show.legend = FALSE) +
  scale_shape_manual(values = c("Pair of cohorts" = 16, "Within DiOGenes, same sizes" = 5), name = NULL) +
  scale_colour_manual(values = c("Pair of cohorts" = "black", "Within DiOGenes, same sizes" = REF), name = NULL) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), expand = c(0, 0.02)) +
  labs(x = "Spearman correlation of\nstandardized changes", y = NULL) + theme(axis.text.y = element_text(size = 7)) + key

# ---- c: core genes
cc <- fread(file.path(D, "fig2c.tsv")); stopifnot(nrow(cc) == 584)
cl <- melt(cc, id.vars = c("row", "gene", "direction"), measure.vars = COH, variable.name = "cohort", value.name = "d"); cl[, cohort := factor(SH(as.character(cohort)), COHS)]
mk <- rbind(cc[fatty_acid == TRUE, .(row, set = "Fatty acid")], cc[ribosomal == TRUE, .(row, set = "Ribosomal")])
nup <- facts$up; ndn <- facts$down
pc <- ggplot(cl, aes(cohort, row)) + geom_raster(aes(fill = d)) + fill_d() + geom_hline(yintercept = nup - 0.5, linewidth = 0.3) +
  scale_y_reverse(expand = c(0, 0), breaks = c(nup / 2, nup + ndn / 2), labels = c(sprintf("Up\n(%d)", nup), sprintf("Down\n(%d)", ndn))) +
  scale_x_discrete(expand = c(0, 0)) + labs(x = NULL, y = sprintf("%d core genes", facts$core)) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
        axis.text.y = element_text(size = 7), legend.position = "none", plot.margin = margin(4, 1, 4, 4))
pm <- ggplot(mk, aes(set, row)) + geom_tile(height = 2.5, width = 0.9, fill = "black") +
  scale_y_reverse(expand = c(0, 0), limits = c(nrow(cc) - 0.5, -0.5)) + scale_x_discrete(expand = c(0, 0.1)) + labs(x = NULL, y = NULL) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.y = element_blank(), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
        plot.margin = margin(4, 4, 4, 1), panel.background = element_rect(fill = "white", colour = NA), panel.border = element_rect(fill = NA, colour = "grey60", linewidth = 0.25))

# ---- d: direction relative to the BMI association
d <- fread(file.path(D, "fig2d.tsv")); stopifnot(nrow(d) == facts$d_n, sum(d$opposite) == facts$d_opposite)
G <- c("Opposite to the BMI association", "Same sign as the BMI association"); d[, grp := factor(ifelse(opposite, G[1], G[2]), G)]
lab <- sprintf("%d of %d opposite (%.0f%%);\n50%% expected by chance", facts$d_opposite, facts$d_n, 100 * facts$d_opposite / facts$d_n)
XL <- 0.15; d[, out := abs(bmi_beta) > XL]; d[, xp := pmax(pmin(bmi_beta, XL), -XL)]; stopifnot(sum(d$out) == 2)  # two genes beyond the axis, drawn at its edge as open circles and named
ol <- d[out == TRUE, .(xp, mean_d, grp, lab = sprintf("%s\n(%s)", gene, sub("-", "−", formatC(bmi_beta, format = "f", digits = 2))), hj = ifelse(xp < 0, 0, 1), vj = ifelse(xp < 0, -0.25, 1.25))]
pd <- ggplot(d[out == FALSE], aes(xp, mean_d, colour = grp)) + geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_point(size = 0.9, alpha = 0.75, stroke = 0) + scale_colour_manual(values = c(OPP, SAME), name = NULL, guide = guide_legend(override.aes = list(size = 1.7, alpha = 1))) +
  geom_point(data = ol, shape = 1, size = 1.6, stroke = 0.5, show.legend = FALSE) + geom_text(data = ol, aes(label = lab, hjust = hj, vjust = vj), size = PT7, colour = "black", fontface = "italic", lineheight = 0.85, show.legend = FALSE) +
  annotate("text", x = Inf, y = Inf, label = lab, hjust = 1.03, vjust = 1.3, size = PT7, lineheight = 0.9) + scale_x_continuous(limits = c(-XL, XL) * 1.02, breaks = c(-0.1, 0, 0.1), labels = MN, expand = c(0, 0)) + scale_y_continuous(limits = c(-2.2, 1.9), breaks = c(-1, 0, 1), labels = MN) +
  labs(x = expression("Association of expression with BMI, " * log[2] * " per kg/m"^2), y = "Mean standardized\nchange, diets") + key +
  theme(legend.position = c(0.01, 0.01), legend.justification = c(0, 0), legend.box.margin = margin(0, 0, 0, 0), legend.background = element_rect(fill = "white", colour = NA)) + theme(axis.title.y = element_text(hjust = 0)) + coord_cartesian(clip = "off")

# ---- e: fatty acid metabolism genes that fell
e <- fread(file.path(D, "fig2e.tsv")); stopifnot(nrow(e) == 25); ROWS <- c(COH, "Gastric bypass, 2 years"); RS <- c(COHS, "Bypass, 2 years")
el <- melt(e, id.vars = "gene", measure.vars = ROWS, variable.name = "cohort", value.name = "d"); el[, gene := factor(gene, e$gene)]
el[, cohort := factor(RS[match(cohort, ROWS)], rev(RS))]
pe <- ggplot(el, aes(gene, cohort, fill = d)) + geom_tile(colour = "white", linewidth = 0.3) + fill_d() +
  geom_hline(yintercept = 1.5, linewidth = 0.3) + scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7, face = "italic"),
        axis.text.y = element_text(size = 7), legend.position = "right", legend.title = element_text(size = 7), legend.text = element_text(size = 7))

DW <- as.numeric(Sys.getenv("FIG2_D_WIDTH", "1.1")); SUF <- Sys.getenv("FIG2_SUFFIX", "")  # width of d relative to c (variants for the author)
tag <- theme(plot.tag = element_text(size = 11, face = "bold"), plot.tag.position = c(0, 1))
# one key line under a and b (the two panels share the symbols)
kd <- data.table(x = c(0.20, 0.41, 0.70), lab = W, sh = c(16, 5, 124), col = c("black", REF, REF))
pk <- ggplot(kd) + geom_point(data = kd[1:2], aes(x, 0, shape = I(sh), colour = I(col)), size = 1.7, stroke = 0.5) + annotate("segment", x = 0.70, xend = 0.70, y = -1, yend = 1, linewidth = 0.3, linetype = "22", colour = CHANCE) + scale_y_continuous(limits = c(-1, 1)) + geom_text(aes(x + 0.012, 0, label = lab), hjust = 0, size = PT7) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + theme_void()
nokey <- theme(legend.position = "none")
top <- wrap_elements(full = pa + nokey + labs(tag = "a") + tag) | wrap_elements(full = pb + nokey + labs(tag = "b") + tag)
cpanel <- (pc + labs(tag = "c") + tag) + pm + plot_layout(widths = c(4, 0.7)) + plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0)))
# ---- d: the core in the randomized trial
j <- fromJSON(file.path(here, "..", "04_analysis", "p18_step2.json")); if (!is.null(j$results)) j <- j$results
g <- function(lab, v) data.table(lab = lab, est = v$estimate, lo = v$lo, hi = pmin(v$hi, 1))
tr <- rbind(g(sprintf("Diet arms (n = %d)", j$n_diet), j$T1_diet_share), g(sprintf("Control arm (n = %d)", j$n_control), j$T2_control_share), g("Diet arms against control", j$T2_contrast_share))
stopifnot(nrow(tr) == 3, !anyNA(tr)); tr[, lab := factor(lab, rev(lab))]
pt <- ggplot(tr, aes(est, lab)) + geom_vline(xintercept = 0.5, linewidth = 0.3, colour = CHANCE, linetype = "22") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.4, orientation = "y") + geom_point(size = 1.7) +
  geom_text(aes(x = 1.03, label = scales::percent(est, accuracy = 1)), hjust = 0, size = PT7) +
  scale_x_continuous(limits = c(0.4, 1.12), breaks = c(0.5, 0.75, 1), labels = scales::percent_format(accuracy = 1), expand = c(0, 0)) +
  labs(x = sprintf("Core genes (of %d measured) moving\nin the core\u2019s direction, randomized trial", j$core_measured), y = NULL) + theme(axis.text.y = element_text(size = 7), plot.margin = margin(4, 6, 2, 4))
right <- wrap_elements(full = pt + labs(tag = "d") + tag) / wrap_elements(full = pd + labs(tag = "e") + tag) + plot_layout(heights = c(26, 46))
mid <- wrap_elements(full = cpanel) + right + plot_layout(widths = c(1, DW))
fig <- wrap_plots(top, pk, mid, wrap_elements(full = pe + labs(tag = "f") + tag), ncol = 1, heights = c(50, 4, 72, 34))
out <- file.path(here, "out"); pdf_path <- file.path(out, paste0(if (SUF == "") "Fig2_draft" else paste0("Fig2_pilot", SUF), ".pdf"))
ggsave(pdf_path, fig, width = 170, height = 160, units = "mm", device = cairo_pdf)
bm <- pdftools::pdf_render_page(pdf_path, page = 1, dpi = 300, numeric = TRUE); png::writePNG(bm, file.path(out, paste0(if (SUF == "") "Fig2_draft" else paste0("Fig2_pilot", SUF), ".png")), dpi = 300)
cat("saved", pdf_path, "\n")
