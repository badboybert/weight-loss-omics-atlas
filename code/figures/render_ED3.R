# render_ED3.R — Extended Data 3: the determinant null is POWERED, not under-powered.
# (a) per-panel coefficient forest (k=9) + pooled meta + MDE band; (b) τ sign-flips by panel (dynamic-range);
# (c) causal status NS in every panel. LOCKED theme; backs F3a/b/f.
suppressMessages({library(ggplot2); library(patchwork); library(scales)})
source("theme_publication_ckm.R")  # bundled alongside this script
source("figure_style.R")           # house text style + shared colour meanings (UP_COL/DN_COL, DET_LABEL, CONTEXT_LABEL)
set_publication_defaults_ckm()
SD <- "source_data"; rd <- function(p) read.csv(file.path(SD, p), stringsAsFactors=FALSE)
TXN<-"#009E73"; NEU<-"#333333"; BAND<-"#E6E6E6"
# Panel table -> CONTEXT_LABEL key (labels come from figure_style.R so they match every other figure).
PKEY <- c(liver_table="liver", adipose_table="adipose_CR", gse141221_adipose_table="adipose_LCD",
          gse273902_blood_table="blood", gse157585_muscle_table="muscle_metformin", gse43471_adipose_table="adipose_diet_exercise",
          gse83352_muscle_exercise_table="muscle_exercise", gse106737_liver_bariatric_table="liver_bariatric", gse77962_adipose_diet_table="adipose_diet")
PMAP <- setNames(unname(CONTEXT_LABEL[PKEY]), names(PKEY)); stopifnot(!anyNA(PMAP))
# b/c axis labels: the widest one, "adipose (diet+exercise)", is set on two lines so panels a and b get back the data
# width that the longer DET_LABELs in panel a took from them (2026-10-06); the words are unchanged.
stopifnot("adipose (diet+exercise)" %in% PMAP)
ctx_lab <- function(x) sub("adipose (diet+exercise)", "adipose\n(diet+exercise)", unname(PMAP[x]), fixed=TRUE)

# a) per-panel determinant forest
a <- rd("ED3a_perpanel.csv"); mt <- rd("ED3a_meta.csv")
# Determinant labels come from DET_LABEL (figure_style.R), keyed on the feature id ("tissue specificity (τ)",
# "genetic causal status", "genetic constraint (LOEUF)"); the csv's own feat column is not used (2026-10-06).
a$feat <- unname(DET_LABEL[a$feature]); mt$feat <- unname(DET_LABEL[mt$feature]); stopifnot(!anyNA(a$feat), !anyNA(mt$feat))
lev <- mt$feat[order(abs(mt$pooled_beta))]
a$feat <- factor(a$feat, levels=lev); mt$feat <- factor(mt$feat, levels=lev)
mde <- median(mt$mde)
pa <- ggplot() +
  annotate("rect", xmin=-mde, xmax=mde, ymin=0.4, ymax=length(lev)+0.6, fill=BAND) +
  geom_vline(xintercept=0, linewidth=0.4) +
  # Vertical jitter is seeded in position_jitter (re-applied at every build): unseeded geom_jitter drew new offsets
  # on each ggsave, so the PNG twin differed from the PDF and every re-render changed the PDF (2026-10-06).
  # Seed 4165 was picked from a search for few hidden grey points; some rows (causal status, enzyme) still hide
  # points under the diamond because their per-panel betas sit on the pooled value.
  geom_point(data=a, aes(beta, feat), position=position_jitter(width=0, height=0.16, seed=4165),
             size=0.7, alpha=0.5, color="grey45") +
  # The pooled marker gets a real legend key: the "◆" character in the axis title printed as an empty box in
  # the PDF (Arial has no U+25C6; found 2026-10-03), and a black glyph never matched the green marker anyway.
  geom_point(data=mt, aes(pooled_beta, feat, shape="pooled estimate"), size=2.1, fill=TXN, color="black", stroke=0.5) +
  scale_shape_manual(values=c("pooled estimate"=23), name=NULL) +
  # The longest DET_LABEL is set on two lines: on one line it widened panel a's axis enough to squeeze all three panels
  # and merge panel c's "−0.05" and "0.00" tick labels (2026-10-06).
  scale_y_discrete(labels=function(x) sub(" (LOEUF)", "\n(LOEUF)", x, fixed=TRUE)) +
  scale_x_continuous(limits=c(-0.12,0.12), breaks=c(-0.1,0,0.1), labels=lab_minus) +
  labs(x="standardized β (grey = 9 panels)", y=NULL) +
  theme(legend.position="bottom", legend.margin=margin(0,0,0,0))

# b) tau sign-flip by panel (dynamic-range, not a determinant)
tb <- rd("ED3b_tau.csv"); tb$panel <- factor(tb$panel, levels=tb$panel[order(tb$beta)])
pb <- ggplot(tb, aes(beta, panel, color=beta>0)) +
  geom_vline(xintercept=0, linewidth=0.4) +
  geom_point(size=2) +
  scale_color_manual(values=c(`TRUE`=UP_COL, `FALSE`=DN_COL), guide="none") +
  scale_y_discrete(labels=ctx_lab) +
  scale_x_continuous(limits=c(-0.12,0.12), breaks=c(-0.1,0,0.1), labels=lab_minus) +
  labs(x="τ β per panel", y=NULL)

# c) causal status NS in every panel
cc <- rd("ED3c_causal.csv"); cc$panel <- factor(cc$panel, levels=cc$panel[order(cc$beta)])
pc <- ggplot(cc, aes(beta, panel)) +
  annotate("rect", xmin=-mde, xmax=mde, ymin=0.4, ymax=nrow(cc)+0.6, fill=BAND) +
  geom_vline(xintercept=0, linewidth=0.4) +
  geom_errorbar(aes(xmin=beta-1.96*se, xmax=beta+1.96*se), orientation="y", width=0, color="grey45", linewidth=0.4) +
  geom_point(size=1.8, color=NEU) +
  scale_y_discrete(labels=ctx_lab) +
  scale_x_continuous(limits=c(-0.06,0.06), breaks=c(-0.05,0,0.05), labels=lab_minus) +
  labs(x="causal-status β", y=NULL)

fig <- wrap_plots(pa, pb, pc, ncol=3) +
  plot_annotation(tag_levels="a",
    theme=theme(plot.background=element_rect(fill="white", color=NA))) &
  theme(plot.tag=element_text(face="bold", size=11, hjust=0, vjust=1), plot.tag.position=c(0.01,1.04),
        plot.margin=margin(13,6,8,6,"pt"))
save_figure_ckm(fig, "Figure_ED3", width_mm=183, height_mm=88, output_dir=".")
cat("done\n")
