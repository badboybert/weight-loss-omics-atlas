# Revision R1, Fig. 1 draft (D40): study design. Panel a is drawn from the registry (data/fig1a.tsv, prep_figs.py);
# panels b-d are schematics (b uses made-up illustrative values, not study data). Spec: FIGURE_LEGENDS_draft7.md (K14 redraw: columns of a sized to content, d one line per row, 172 mm).
suppressMessages({library(ggplot2); library(patchwork); library(data.table); library(jsonlite)})
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
source(file.path(here, "..", "..", "repo", "code", "figures", "theme_publication_ckm.R"))
source(file.path(here, "style_c55.R")); theme_set(theme_c55()); D <- file.path(here, "data"); PT7 <- 7 / .pt; FX <- fromJSON(file.path(D, "figs_facts.json"))
tag <- theme(plot.tag = element_text(size = 11, face = "bold"), plot.tag.position = c(0, 1))
T <- function(p, l) wrap_elements(full = p + labs(tag = l) + tag)
void <- theme_void(base_family = "Arial") + theme(plot.margin = margin(6, 6, 4, 4))

# ---- a: 40 panels by tissue and layer (rows), intervention family (columns), analysis set (colour)
a <- fread(file.path(D, "fig1a.tsv")); stopifnot(sum(a$panels) == 40)
FAMS <- c("Diet or lifestyle", "Bariatric surgery", "Diet and surgery", "Drug", "Exercise"); SETS <- c("Primary", "Secondary", "Atlas only")
a[, row := paste(sub(" tissue$", "", tissue_group), tolower(layer))]; tot <- a[, .(n = sum(panels)), by = row][order(-n)]
a[, set3 := factor(set3, SETS)]; setorder(a, row, family, set3)
dots <- a[rep(seq_len(.N), panels)]; dots[, k := seq_len(.N) - 1, by = .(row, family)]
# column width follows the largest count in the column; dots are centred in their column
mx <- dots[, .(n = .N), by = .(row, family)][, .(m = max(n)), by = family]; mx <- mx[match(FAMS, family)]; stopifnot(!anyNA(mx$m), max(mx$m) <= 8)
wd <- pmax(mx$m, 3.2) + 1; ctr <- cumsum(wd) - wd / 2; names(ctr) <- FAMS; dots[, nn := .N, by = .(row, family)]
dots[, `:=`(x = ctr[family] + (k - (nn - 1) / 2) * 0.8, y = match(row, rev(tot$row)))]
pa <- ggplot(dots, aes(x, y, fill = set3)) + geom_hline(yintercept = seq(1.5, nrow(tot) - 0.5), linewidth = 0.2, colour = "grey88") +
  geom_point(shape = 21, size = 1.9, stroke = 0.3, colour = "grey20") +
  scale_fill_manual(values = c("Primary" = "black", "Secondary" = "grey65", "Atlas only" = "white"), name = "Analysis set",
                    labels = sprintf("%s (%d)", SETS, as.integer(FX$fig1a$by_set[SETS]))) +
  geom_vline(xintercept = head(cumsum(wd), -1), linewidth = 0.2, colour = "grey88") +
  scale_x_continuous(breaks = ctr, labels = c("Diet or\nlifestyle", "Bariatric\nsurgery", "Diet and\nsurgery", "Drug", "Exercise"), limits = c(0, sum(wd)), expand = c(0, 0), position = "top") +
  scale_y_continuous(breaks = seq_len(nrow(tot)), labels = sprintf("%s (%d)", rev(tot$row), rev(tot$n)), limits = c(0.5, nrow(tot) + 0.5), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) + theme(axis.text = element_text(size = 7), axis.text.x.top = element_text(colour = FAMCOL[FAMS], face = "bold", lineheight = 0.9), axis.line = element_blank(), axis.ticks = element_blank(), legend.position = "bottom",
    legend.text = element_text(size = 7), legend.title = element_text(size = 7), legend.key.size = unit(8, "pt"), legend.margin = margin(0, 0, 0, 0), plot.margin = margin(4, 6, 4, 4))

# ---- b: the response of one feature (illustrative values)
set.seed(1); pre <- c(6.9, 7.6, 7.2, 8.1, 7.4, 6.6, 7.9); ch <- c(-0.9, -0.5, -1.2, -0.3, -0.8, 0.1, -0.7)
bd <- data.table(id = rep(1:7, 2), t = rep(c(1, 2), each = 7), v = c(pre, pre + ch))
pb <- ggplot(bd, aes(t, v, group = id)) + geom_line(colour = "grey55", linewidth = 0.35) + geom_point(size = 1.1, colour = "grey25") +
  annotate("segment", x = 2.35, xend = 2.35, y = mean(pre), yend = mean(pre + ch), arrow = arrow(length = unit(3, "pt")), linewidth = 0.5, colour = "grey30") +
  annotate("text", x = 2.45, y = mean(pre) + mean(ch) / 2, label = "mean\nchange", hjust = 0, size = PT7, lineheight = 0.9, colour = "grey30") +
  annotate("text", x = 3.35, y = 7.85, hjust = 0, vjust = 1, size = PT7, lineheight = 1.05,
           label = "For each feature:\nmean change ± standard error\n\nStandardized change =\nmean change / SD of change\nbetween people\n\nRandomized trials:\ndifference between arms") +
  scale_x_continuous(breaks = c(1, 2), labels = c("Before", "After"), limits = c(0.7, 5.6)) + labs(x = NULL, y = "Level of one feature") +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.text.x = element_text(size = 7), axis.title.y = element_text(size = 7), axis.line.x = element_blank(), plot.margin = margin(4, 4, 4, 4))

# ---- c: sampling phase of the post-intervention sample (schematic weight curves)
cv <- rbind(data.table(g = "Diet", x = c(0, 0.8, 1.6, 3, 4.2, 5), y = c(1, 0.86, 0.78, 0.80, 0.82, 0.82)), data.table(g = "Surgery", x = c(0, 0.6, 1.6, 3.2, 5), y = c(0.6, 0.47, 0.36, 0.33, 0.35)))
sm <- cv[, as.data.table(spline(x, y, n = 80)), by = g]
yat <- function(gr, x0) { s <- sm[g == gr]; approx(s$x, s$y, x0)$y }
ph <- data.table(g = rep(c("Diet", "Surgery"), c(3, 2)), x = c(1.35, 2.9, 4.5, 0.6, 4.4), lab = c("during active\nweight loss\n(e.g. end of diet)", "after the\ndiet ended\n(e.g. later visit)", "at confirmed\nstable weight\n(e.g. later visit)", "early after\nsurgery", "long after\nsurgery"),
                 ly = c(0.965, 0.935, 0.95, 0.56, 0.44), lx = c(1.55, 3.0, 4.5, 1.2, 4.4)); ph[, y := mapply(yat, g, x)]
pc <- ggplot() + geom_line(data = sm, aes(x, y, group = g), linewidth = 0.6, colour = "grey35") +
  geom_point(data = data.table(x = 0, y = c(1, 0.6)), aes(x, y), size = 1.6, shape = 21, fill = "white") + geom_point(data = ph, aes(x, y), size = 1.8, colour = "black") +
  geom_text(data = ph, aes(lx, ly, label = lab), size = PT7, lineheight = 0.9, colour = "black") +
  annotate("text", x = 5.05, y = c(0.82, 0.35), label = c("Diet", "Surgery"), hjust = 0, size = PT7, fontface = "bold") + annotate("text", x = 0, y = c(1.06, 0.66), label = "baseline", size = PT7, hjust = 0.2) +
  scale_x_continuous(limits = c(-0.2, 5.8)) + scale_y_continuous(limits = c(0.28, 1.08)) + labs(x = "Time since the start of the intervention", y = "Body weight") +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.title.x = element_text(size = 7), axis.title.y = element_text(size = 7), plot.margin = margin(4, 4, 4, 4))

# ---- d: the questions and the panels that answer them
q <- data.table(y = 6:1, q = c("Do adipose responses to diets agree across cohorts?", "What remains after the diet ends?", "How much of the bypass response remains years later?",
  "How do interventions compare within one study?", "Do circulating proteins agree, and oppose the effect of BMI?", "Do gene annotations predict response size?"),
  p = c("Four diet cohorts and a randomized trial, adipose", "DiOGenes and Vink et al., three visits", "Kerr et al., adipose, 5 years; Yousri et al., plasma, 12 years", "Vink et al., two diets; Lefebvre et al., diet or surgery",
        "Five proteome comparisons", "Primary transcriptome panels"), f = c("Fig. 2", "Fig. 3", "Fig. 4", "Fig. 5", "Fig. 6", "Results"))
pd <- ggplot(q) + geom_text(aes(0, y, label = q), hjust = 0, size = PT7, lineheight = 0.9, fontface = "bold") + geom_text(aes(4.75, y, label = p), hjust = 0, size = PT7, lineheight = 0.9) +
  geom_text(aes(9.0, y, label = f), hjust = 0, size = PT7, colour = "black") + geom_hline(yintercept = seq(1.5, 5.5), linewidth = 0.2, colour = "grey88") +
  annotate("text", x = 0, y = 0.15, hjust = 0, size = PT7, label = "Every response enters the web atlas (Fig. 7).", fontface = "italic") +
  annotate("text", x = c(0, 4.75, 9.0), y = 6.85, hjust = 0, size = PT7, label = c("Question", "Panels", "Shown in"), colour = "grey35") +
  scale_x_continuous(limits = c(0, 9.6), expand = c(0, 0)) + scale_y_continuous(limits = c(-0.2, 7.9), expand = c(0, 0)) + void

fig <- wrap_plots(T(pa, "a"), (T(pb, "b") | T(pc, "c")) + plot_layout(widths = c(1, 1.1)), T(pd, "d"), ncol = 1, heights = c(64, 48, 40))
out <- file.path(here, "out"); pdf_path <- file.path(out, "Fig1_draft.pdf"); ggsave(pdf_path, fig, width = 170, height = 155, units = "mm", device = cairo_pdf)
png::writePNG(pdftools::pdf_render_page(pdf_path, page = 1, dpi = 300, numeric = TRUE), file.path(out, "Fig1_draft.png"), dpi = 300); cat("saved Fig1_draft\n")
