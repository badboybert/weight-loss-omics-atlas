# render_F3.R — Figure 3 (HEADLINE): determinant null + constructive predictive null.
# R/ggplot, LOCKED publication theme (theme_publication_ckm.R).
# v2: equal 2x3 grid (column alignment), tag/title separation, abbreviated labels, decluttered panels.
# 2026-10-06 (Stage 4f): column 1 widened to 1.15 (see wrap_plots), so the grid is no longer equal.
suppressMessages({library(ggplot2); library(patchwork); library(scales)})
source("theme_publication_ckm.R")  # bundled alongside this script
source("figure_style.R")           # house style: U+2212 minus (lab_minus, fmt_signed), fmt_n, DET_LABEL, CONTEXT_LABEL
set_publication_defaults_ckm()
RES <- "../../results"
rd  <- function(p) read.delim(file.path(RES, p), stringsAsFactors = FALSE)
TXN<-"#009E73"; PRO<-"#0072B2"; NEU<-"#333333"; UP<-"#D55E00"; DN<-"#56B4E9"; BAND<-"#E4E4E4"

dm <- rd("determinant_meta.tsv"); dt <- subset(dm, layer=="transcriptome"); dp <- subset(dm, layer=="proteome")
pn <- rd("predictive_null.tsv");  ab <- rd("predictive_null_ablation.tsv")
# Code deposit: results/orphan is not bundled, so fall back to the frozen panel source data (same table).
tau <- if (file.exists(file.path(RES, "orphan", "tau_dissociation.tsv"))) rd("orphan/tau_dissociation.tsv") else
  read.csv(file.path("source_data", "F3f_tau.csv"), stringsAsFactors = FALSE)
# Context display names (CONTEXT_LABEL is keyed "adipose_CR"; the tables say "adipose-CR"). The pooled "muscle"
# context has no CONTEXT_LABEL entry and is printed as is; any other unmapped name stops the render.
ctx_lab <- function(x) {
  r <- unname(CONTEXT_LABEL[gsub("-", "_", x)]); r[x == "muscle"] <- "muscle"
  if (anyNA(r)) stop("ctx_lab: no CONTEXT_LABEL for ", paste(unique(x[is.na(r)]), collapse=", "))
  r
}
mde <- median(dt$mde)   # median 80%-power MDE across the transcriptome determinants (0.0183 SD on 2026-10-06)
ebh <- function(...) geom_errorbar(..., orientation="y", width=0)   # horizontal error bar (ggplot2 4.0)

# a) determinant forest. The RARE-BINARY genetic causal status
#    be visually separated from the continuous features: its standardized coefficient is compressed
#    ~50x by SD_x ~ 0.020 (9 of ~18,600 transcripts), so it is not on the same footing as the others
#    and must not read as "another equivalent-to-zero feature". It is therefore sorted to the bottom,
#    drawn as an OPEN point, separated by a rule, and labelled with its n. Panel b gives its raw scale.
dt$is_rare_binary <- dt$feature == "causal_nonEGFR"
dt2 <- dt[order(dt$is_rare_binary, dt$pooled_beta, decreasing=c(TRUE, FALSE), method="radix"),]
# One line: the two-line label crowded into the "cis-eQTL signals" row above (found 2026-10-03). "rare binary"
# is still printed beside this row by the "rare binary — see b" annotation.
dt2$lab <- ifelse(dt2$is_rare_binary, paste0(DET_LABEL[["causal_nonEGFR"]], " (", fmt_n(9), ")"),
                  unname(DET_LABEL[dt2$feature]))
dt2$lab <- factor(dt2$lab, levels=dt2$lab)
y_sep <- sum(dt2$is_rare_binary) + 0.5          # rule between the binary and the continuous block
pa <- ggplot(dt2, aes(pooled_beta, lab)) +
  # nested bands: outer light = ±0.05 SD SESOI (the equivalence bound, the headline test);
  # inner darker = ±(median 80%-power MDE), ±0.018 SD (detectability). Dashed guides at the SESOI edge.
  annotate("rect", xmin=-0.05, xmax=0.05, ymin=-Inf, ymax=Inf, fill="#F2F2F2") +
  annotate("rect", xmin=-mde, xmax=mde, ymin=-Inf, ymax=Inf, fill=BAND) +
  geom_vline(xintercept=c(-0.05, 0.05), linetype="dashed", linewidth=0.35, color="grey60") +
  geom_vline(xintercept=0, linewidth=0.4) +
  geom_hline(yintercept=y_sep, linetype="dotted", linewidth=0.4, color="grey45") +
  ebh(aes(xmin=pooled_beta-ci_halfwidth, xmax=pooled_beta+ci_halfwidth), color=NEU, linewidth=0.5) +
  geom_point(aes(shape=is_rare_binary), color=TXN, fill="white", size=1.6, stroke=0.6) +
  scale_shape_manual(values=c(`FALSE`=16, `TRUE`=21), guide="none") +
  scale_x_continuous(limits=c(-0.085,0.085), breaks=c(-0.05,0,0.05), labels=lab_minus) +
  # No in-panel band key. Panel a spans only 0.17 SD, so any key either clips at the axis or lands
  # on a data row -- it did both. The outer (+/-0.05 SD SESOI) and inner (+/-0.018 SD MDE) bands are
  # defined in the figure legend, which is itself "outside the data region".
  # The rare-binary note sat on the x-axis line, crossed by the band edges; it now rides in the axis title.
  labs(x="pooled standardized β\n(open circle = rare binary; see b)", y=NULL)

# b) causal status on the RAW / interpretable scale — the standardized coef in (a) is
#    compressed ~50x by this feature's rare-binary SD (9 of ~18,600 transcripts), so it is
#    not an effect size; show the raw group difference (Supplementary Table 14). Underpowered.
cse <- rd("causal_status_effect.tsv")
csr <- cse[match(c("raw_group_smd_unadjusted","multivariable_raw_coef","nominatable_universe_smd"), cse$estimate_name),]
csr$lab <- factor(c("unadjusted","adjusted","nominatable\nuniverse"),
                  levels=c("nominatable\nuniverse","adjusted","unadjusted"))
pb <- ggplot(csr, aes(pooled, lab)) +
  geom_vline(xintercept=0, linewidth=0.4) +
  ebh(aes(xmin=ci_lo, xmax=ci_hi), color=NEU, linewidth=0.6) +
  geom_point(color=TXN, size=2.4) +
  geom_text(aes(label=fmt_signed(pooled, 2, plus=TRUE)), vjust=-1.05, size=2.8) +
  scale_x_continuous(limits=c(-0.46,0.20), breaks=c(-0.4,-0.2,0), labels=lab_minus) +
  # (in-panel footnote REMOVED: the legend already states that the standardized coefficient is
  #  compressed, is not an effect size, and is reported on the raw scale in Supplementary Table 14.
  #  Any text long enough to say it ran across the x=0 reference line, which struck through it;
  #  a white label box would instead occlude that line. The legend carries it.)
  labs(x="raw group difference (SD)", y=NULL)

# c) layer power
# "k = 9" spaced per the house count style (figure_style.R header; style_lint "k= unspaced").
lp <- rbind(data.frame(layer="transcriptome\n(k = 9)", ci=dt$ci_halfwidth),
            data.frame(layer="proteome\n(k = 3)", ci=dp$ci_halfwidth))
lp$layer <- factor(lp$layer, levels=c("transcriptome\n(k = 9)","proteome\n(k = 3)"))
set.seed(11)   # geom_jitter below is stochastic; seed so the figure is reproducible
pc <- ggplot(lp, aes(layer, ci, color=layer)) +
  geom_jitter(width=0.16, height=0, size=1.4, alpha=0.9) +
  scale_color_manual(values=c("transcriptome\n(k = 9)"=TXN, "proteome\n(k = 3)"=PRO), guide="none") +
  scale_y_log10() +
  labs(x=NULL, y="95% CI half-width (SD)") +
  theme(axis.text.x=element_text(angle=45, hjust=1, lineheight=0.9))  # 45° = same tilt as d/e/f

# d) predictive null
pnl <- data.frame(ctx=factor(ctx_lab(pn$context), levels=ctx_lab(pn$context)), within=pn$within_spearman, loco=pn$loco_spearman)
pdn <- ggplot(pnl) +
  geom_segment(aes(x=ctx, xend=ctx, y=within, yend=loco), color="grey70", linewidth=0.5) +
  geom_hline(yintercept=0, linewidth=0.4) +
  geom_point(aes(ctx, loco, fill="leave-one-out (LOCO)"), shape=21, color=TXN, size=2, stroke=0.8) +
  geom_point(aes(ctx, within, fill="within-context"), shape=21, color=TXN, size=2.1, stroke=0.5) +
  scale_fill_manual(values=c("within-context"=TXN, "leave-one-out (LOCO)"="white"), name=NULL,
                    breaks=c("within-context","leave-one-out (LOCO)")) +
  scale_y_continuous(limits=c(-0.06,0.31), breaks=c(0,0.1,0.2,0.3)) +
  annotate("text", x=3, y=-0.048, label="LOCO mean +0.002", size=2.8, fontface="italic") +
  labs(x=NULL, y="Spearman (pred vs actual)") +
  # Legend above the panel: at the theme's 9 pt an inset legend would sit on the data.
  # 45° (was 35°): at 35° the parallel tilted labels "adipose (CR)" / "adipose (LCD)" sat 0.6 pt apart.
  theme(axis.text.x=element_text(angle=45, hjust=1), legend.position="top", legend.direction="vertical")

# e) ablation
abm <- rbind(data.frame(ctx=ab$context, set="all", auc=ab$loco_auc_full),
             data.frame(ctx=ab$context, set="intrinsic", auc=ab$loco_auc_intrinsic_only),
             data.frame(ctx=ab$context, set="measurability", auc=ab$loco_auc_measurability_only))
abm$ctx <- factor(ctx_lab(abm$ctx), levels=ctx_lab(ab$context)); abm$set <- factor(abm$set, levels=c("all","intrinsic","measurability"))
pe <- ggplot(abm, aes(ctx, auc, fill=set)) +
  geom_col(position=position_dodge(0.8), width=0.74, color="black", linewidth=0.2) +
  geom_hline(yintercept=0.5, linetype="dashed", linewidth=0.4) +
  # Neutral greys, not the layer colours: green/blue mean transcriptome/proteome elsewhere in the figure.
  scale_fill_manual(values=c("all"=NEU, "intrinsic"="grey60", "measurability"="white"), name=NULL) +
  coord_cartesian(ylim=c(0.45,0.85)) +
  labs(x=NULL, y="cross-context AUC") +
  # Legend above the panel (the inset's white box lightened the top of the muscle bar); vertical, because
  # one row, and even two, ran into column f.
  theme(axis.text.x=element_text(angle=45, hjust=1), legend.position="top", legend.direction="vertical")

# f) tau dissociation
tf <- data.frame(x=factor(c("magnitude","restoration","restoration (adj.)"),
                          levels=c("magnitude","restoration","restoration (adj.)")),
                 v=c(tau$tau_beta[tau$col=="y_mag"], tau$tau_beta[tau$col=="y_dir"], tau$tau_beta[tau$col=="y_dir_ca"]))
tf$lbl <- fmt_signed(tf$v, 3, plus=TRUE); tf$vj <- ifelse(tf$v>=0, -0.5, 1.3)
pf <- ggplot(tf, aes(x, v, fill=x)) +
  geom_col(width=0.62, color="black", linewidth=0.3) +
  geom_hline(yintercept=0, linewidth=0.4) +
  geom_text(aes(label=lbl), vjust=tf$vj, size=2.8) +
  scale_fill_manual(values=setNames(c(UP,DN,"#9ecae1"), levels(tf$x)), guide="none") +
  coord_cartesian(ylim=c(-0.08,0.13)) +
  scale_y_continuous(labels=lab_minus) +
  labs(x=NULL, y="τ → outcome (β)") +
  # panel.background blank: under free(pf, "panel", "t") the white panel background is drawn over the inner half
  # of f's axis lines (0.36 pt vs 0.84 pt elsewhere). plot.background is the same white, so nothing else changes.
  theme(axis.text.x=element_text(angle=45, hjust=1), panel.background=element_blank())

# free(pc, side="b"): panel c's tilted two-line x-labels are taller than a/b's, and patchwork
# aligns the shared bottom-space row, which pushed a/b's x-axis titles far below their axes.
# free(pe, "label"): e's y title was aligned to b's wide tick-label column, far from its own axis.
# free(pf, "panel", "t"): row 2's panel tops are aligned below d/e's top legends; f has no legend, so its tag
# floated ~16 mm above its panel. Freeing f's panel top lets it rise to its tag.
fig <- wrap_plots(pa, pb, free(pc, type="space", side="b"), free(pdn, type="space", side="l"),
                  free(pe, type="label", side="l"), free(pf, type="panel", side="t"), ncol=3,
                  # column 1 panels 15% wider: a's longer determinant labels narrowed its panel until the U+2212
                  # tick label "−0.05" ran into "0.00" (one word-space apart).
                  widths=c(1.15, 1, 1)) +
  plot_annotation(tag_levels="a") &
  theme(plot.tag = element_text(face="bold", size=11, hjust=0, vjust=1),
        plot.tag.position = c(0.01, 1.02),
        plot.margin = margin(11, 6, 10, 6, "pt"))
# 175 mm (was 170): the 45° x-labels of c-f drop further than at 35°; +5 mm restores the panel heights.
save_figure_ckm(fig, "Figure_3", width_mm=183, height_mm=175, output_dir=".")
cat("done\n")
