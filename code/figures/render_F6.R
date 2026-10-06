# render_F6.R — Figure 6: Reversibility is a property of context, not the molecule.
# (a) 4-context rev_beta correlation matrix (tissue block); (b) same- vs cross-tissue directional concordance;
# (c) exemplar molecules x contexts — the SAME molecule reverses differently by context. LOCKED theme.
suppressMessages({library(ggplot2); library(patchwork); library(scales)})
source("theme_publication_ckm.R")  # bundled alongside this script
source("figure_style.R")           # house text style (minus, contrast labels) + shared colour meanings
set_publication_defaults_ckm()
SD <- "source_data"; rd <- function(p) read.csv(file.path(SD, p), stringsAsFactors = FALSE, check.names = FALSE)
TXN<-"#009E73"; UP<-"#B2182B"; DN<-"#2166AC"; NEU<-"#333333"
CTXO <- c("liver","adipose-CR","adipose-diet","blood")
# Display names from figure_style.R: the source-data key "adipose-diet" is the adipose low-calorie-diet context,
# printed "adip. LCD". Single-line for the angled x-axes; the y-axis of a breaks each at its space.
CTXLABX <- c("liver"="liver","adipose-CR"=CONTEXT_SHORT[["adipose_CR"]],"adipose-diet"=CONTEXT_SHORT[["adipose_LCD"]],"blood"="blood")
CTXLAB <- sub(" ", "\n", CTXLABX, fixed=TRUE)
stopifnot(identical(names(CTXLAB), CTXO), identical(unname(CTXLAB[c("adipose-CR","adipose-diet")]), c("adip.\nCR","adip.\nLCD")))

# ---- a) context correlation matrix (rev_beta Spearman) ----
cm <- rd("F6a_context_corr.csv")
cm$ctx_a <- factor(cm$ctx_a, levels=CTXO); cm$ctx_b <- factor(cm$ctx_b, levels=rev(CTXO))
cm$show <- ifelse(as.integer(cm$ctx_a)==as.integer(factor(cm$ctx_b,levels=CTXO)), NA, cm$rho)  # blank diagonal
pa <- ggplot(cm, aes(ctx_a, ctx_b, fill=show)) +
  geom_tile(color="white", linewidth=0.6) +
  # Each label takes black or white, whichever contrasts more with its tile's mapped fill (after_scale reads it).
  geom_text(aes(label=ifelse(is.na(show),"",fmt_signed(show, 2, plus=TRUE)),
                colour=after_scale(contrast_text_col(fill))), size=2.65) +
  scale_fill_gradient2(low=DN, mid="white", high=TXN, midpoint=0, limits=c(-0.15,0.55), oob=scales::squish,
                       na.value="grey92", name="ρ", breaks=c(0,0.25,0.5)) +
  scale_x_discrete(labels=CTXLABX) + scale_y_discrete(labels=CTXLAB) +
  annotate("rect", xmin=1.5, xmax=3.5, ymin=1.5, ymax=3.5, fill=NA, color="black", linewidth=0.6) +
  labs(x=NULL, y=NULL) +
  # Legend below, horizontal: on the right it took ~35 pt of the column, and at 7.5 pt the "+0.52" cell values
  # filled their tiles edge to edge. (The colourbar's long side is 5 x its key size: 16 pt -> an 80 pt bar, wide
  # enough to separate the three 9 pt break labels.)
  theme(axis.text.x=element_text(angle=30, hjust=1),
        legend.position="bottom", legend.title.position="top",
        legend.key.width=unit(16,"pt"), legend.key.height=unit(5,"pt"))

# ---- b) directional concordance: same- vs cross-tissue ----
cc <- rd("F6b_concordance.csv")
cc$kind <- factor(cc$kind, levels=c("same tissue","cross tissue"))
# Printed values must match the data (the axis states the pair counts; "0.99" labels the same-tissue point).
cc_same <- cc$concordance[cc$kind=="same tissue"]
stopifnot(sum(cc$kind=="same tissue")==1, sum(cc$kind=="cross tissue")==5, sprintf("%.2f", cc_same)=="0.99")
# Jitter seeds live in position_jitter: set.seed() did not fix them, because ggsave builds the plot once per
# device (PDF, then PNG) and each build drew new offsets, and in the PDF one cross-tissue marker hid behind
# another in b, d and e. Seeds 3682 (b), 27178 (d) and 17214 (e) leave a visible gap between every pair of markers
# and keep each single same-/within-tissue point within 0.02 units of its category, under its labels.
pb <- ggplot(cc, aes(kind, concordance, color=kind)) +
  geom_hline(yintercept=0.5, linetype="dashed", linewidth=0.4, color="grey45") +
  geom_point(position=position_jitter(width=0.12, height=0, seed=3682), size=2, alpha=0.95) +
  scale_color_manual(values=c("same tissue"=TXN,"cross tissue"="grey55"), guide="none") +
  scale_y_continuous(limits=c(0.3,1.04), breaks=c(0.5,0.75,1.0)) +
  # Labels on two rows: side by side, the two 9 pt labels overlapped by ~8 pt (found 2026-10-03). The n stays on
  # the axis (round-6 guard: Figure 6b's axis states n = 1 pair / n = 5 pairs).
  scale_x_discrete(labels=c("same tissue"="same tissue\n(n = 1 pair)","cross tissue"="cross tissue\n(n = 5 pairs)"),
                   guide=guide_axis(n.dodge=2)) +
  # vjust lifts "chance" off the dashed 0.5 line, which struck through it.
  annotate("text", x=2.42, y=0.5, label="chance", size=2.8, color="grey35", fontface="italic", hjust=1, vjust=-0.5) +
  annotate("text", x=1, y=cc_same, label="0.99", size=2.8, hjust=-0.35) +
  labs(x=NULL, y="directional concordance")

# ---- c) exemplar molecules x contexts (the demonstration) ----
ex <- rd("F6c_exemplars.csv")
HOMEO <- c("liver","adipose","blood")
ex$home <- factor(ex$home, levels=HOMEO)
ord <- ex[order(ex$home, -abs(apply(ex[,CTXO],1,function(z) max(abs(z),na.rm=TRUE)))),]
glev <- ord$gene
long <- do.call(rbind, lapply(CTXO, function(c) data.frame(gene=ex$gene, context=c, rev_beta=ex[[c]], home=ex$home)))
long$gene <- factor(long$gene, levels=rev(glev)); long$context <- factor(long$context, levels=CTXO)
pc <- ggplot(long, aes(context, gene, fill=rev_beta)) +
  geom_tile(color="white", linewidth=0.6) +
  # As in a: black or white by contrast with the tile's mapped fill.
  geom_text(aes(label=ifelse(is.na(rev_beta),"·",fmt_signed(rev_beta, 1, plus=TRUE)),
                colour=after_scale(contrast_text_col(fill))), size=2.65) +
  scale_fill_gradient2(low=DN, mid="white", high=UP, midpoint=0, limits=c(-1.5,1.5), oob=scales::squish,
                       na.value="grey90", name="reversal β", breaks=c(-1.5,0,1.5), labels=c("down","0","up")) +
  scale_x_discrete(labels=CTXLABX) +
  labs(x=NULL, y=NULL) +
  theme(axis.text.x=element_text(angle=30, hjust=1), axis.text.y=element_text(face="italic"),
        legend.key.width=unit(5,"pt"), legend.key.height=unit(9,"pt"))

# ---- d) reversible sig-set overlap: shared within tissue, not across ----
od <- rd("F6d_reversible_overlap.csv"); od$kind <- factor(od$kind, levels=c("within tissue","cross tissue"))
od_w <- od$fold[od$kind=="within tissue"]
stopifnot(length(od_w)==1, sprintf("%.1f", od_w)=="1.6")
# Jitter width 0.2 in d and e (was 0.1): at 0.1 (+/-4.3 pt) e's three cross-tissue folds 1.030-1.041, within 2 pt
# of each other in height, cannot be drawn side by side without two 5.2 pt markers overlapping.
pd <- ggplot(od, aes(kind, fold, color=kind)) +
  geom_hline(yintercept=1, linetype="dashed", linewidth=0.4, color="grey45") +
  geom_point(position=position_jitter(width=0.2, height=0, seed=27178), size=1.9, alpha=0.95) +
  scale_color_manual(values=c("within tissue"=REV_COL,"cross tissue"="grey55"), guide="none") +
  scale_y_continuous(limits=c(0.9,1.7), breaks=c(1.0,1.3,1.6)) +
  annotate("text", x=1, y=od_w, label="1.6×", size=2.8, vjust=-0.8) +
  # "n = 1 pair" labels the single within-tissue point; "chance" moves left, off the cross-tissue point at 0.95.
  annotate("text", x=1, y=od_w, label="n = 1 pair", size=2.65, color="grey40", fontface="italic", vjust=1.9) +
  annotate("text", x=1, y=0.95, label="chance", size=2.8, color="grey35", fontface="italic") +
  scale_x_discrete(labels=c("within tissue"="within\ntissue","cross tissue"="cross\ntissue")) +
  labs(x=NULL, y="reversible overlap (fold)")

# ---- e) persistent pole: barely shares within tissue, never across (the specificity null) ----
oe <- rd("F6e_persistent_overlap.csv"); oe$kind <- factor(oe$kind, levels=c("within tissue","cross tissue"))
stopifnot(sum(oe$kind=="within tissue")==1)  # the panel prints "n = 1 pair"
pe <- ggplot(oe, aes(kind, fold, color=kind)) +
  geom_hline(yintercept=1, linetype="dashed", linewidth=0.4, color="grey45") +
  geom_point(position=position_jitter(width=0.2, height=0, seed=17214), size=1.9, alpha=0.95) +
  scale_color_manual(values=c("within tissue"=PER_COL,"cross tissue"="grey55"), guide="none") +
  scale_y_continuous(limits=c(0.9,1.7), breaks=c(1.0,1.3,1.6)) +
  # As in d: "n = 1 pair" under the single within-tissue point; "chance" off the cross-tissue point at 0.96.
  annotate("text", x=1, y=oe$fold[oe$kind=="within tissue"], label="n = 1 pair", size=2.65, color="grey40",
           fontface="italic", vjust=1.9) +
  annotate("text", x=1, y=0.95, label="chance", size=2.8, color="grey35", fontface="italic") +
  scale_x_discrete(labels=c("within tissue"="within\ntissue","cross tissue"="cross\ntissue")) +
  labs(x=NULL, y="persistent overlap (fold)")

# 3-column layout: (a matrix / b concordance) | c exemplar (prominent, tall) | (d / e overlap companions)
# Tags sit a FIXED 4 pt above each plot's top edge (negative top margin on the tag, y = 1 npc): at y = 1.02 npc
# the lift scaled with plot height, so c (full column) sat ~4 pt higher than a and d (half column).
fig <- ((pa / pb) | pc | (pd / pe)) + plot_layout(widths=c(0.95,1.0,0.9)) +
  plot_annotation(tag_levels="a") &
  theme(plot.tag = element_text(face="bold", size=11, hjust=0, vjust=1, margin=margin(t=-4, unit="pt")),
        plot.tag.position = c(0.01, 1),
        plot.margin = margin(11, 6, 8, 6, "pt"))
save_figure_ckm(fig, "Figure_6", width_mm=183, height_mm=150, output_dir=".")
cat("done\n")
