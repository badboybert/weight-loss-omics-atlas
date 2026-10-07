# render_F5.R — Figure 5: Reversibility tracks the physiological change, not the drug; uncoupled from clinical benefit.
# R/ggplot, LOCKED theme. Source: prep_F5_data.py -> source_data/F5*.
suppressMessages({library(ggplot2); library(patchwork); library(scales)})
source("theme_publication_ckm.R")  # bundled alongside this script
source("figure_style.R")           # house style: U+2212 minus, fmt_signed, contrast_text_col, COHORT_LABEL
set_publication_defaults_ckm()
SD <- "source_data"; rd <- function(p) read.csv(file.path(SD, p), stringsAsFactors = FALSE)
NEU<-"#333333"; UP<-"#B2182B"; DN<-"#2166AC"

# ---- a) Intervention acts through physiology: systemic vs tissue-specific ----
pa_d <- rd("F5a_intervention_systemic.csv")
pa_d <- pa_d[order(pa_d$n_systemic_consensus),]
pa_d$lab <- sprintf("%s (%dt)", pa_d$intervention, pa_d$n_tissues)
pa_d$lab <- factor(pa_d$lab, levels=pa_d$lab)
pa_d$fill <- ifelse(pa_d$n_systemic_consensus>0,"systemic","tissue-specific (0)")
pa <- ggplot(pa_d, aes(lab, n_systemic_consensus, fill=fill)) +
  geom_col(width=0.66, color="black", linewidth=0.25) +
  geom_text(aes(label=n_systemic_consensus), vjust=-0.5, size=2.8) +
  scale_fill_manual(values=c("systemic"="#1B7837","tissue-specific (0)"="grey75"), name=NULL) +
  scale_y_continuous(limits=c(0,72), breaks=c(0,20,40,60), labels=lab_minus) +
  labs(x=NULL, y="cross-tissue\nconsensus genes") +   # two lines: one line ran up under the panel tag "a"
  # legend above the panel, not inset: at the theme's 9 pt the inset ran over the diet bar and its "64" label.
  theme(axis.text.x=element_text(angle=30, hjust=1),
        legend.position="top", legend.direction="vertical", legend.justification="left",
        legend.key.size=unit(7,"pt"), legend.margin=margin(0, 0, 0, 0), legend.box.spacing=unit(3, "pt"))

# ---- b) Semaglutide tracks weight loss, not drug class ----
pb_d <- rd("F5b_semaglutide_corr.csv"); plc <- rd("F5b_platform_control.csv")
CLAB <- c("BBS"="BBS (surgery)","DiRECT"="DiRECT (diet)","metformin"="metformin (drug)",
          "MS bariatric"=paste(COHORT_LABEL[["MS"]], "(surgery)"),"empagliflozin"="empagliflozin (drug)")
pb_d$ylab <- CLAB[pb_d$comparator]
pb_d$ylab <- factor(pb_d$ylab, levels=pb_d$ylab[order(pb_d$rho)])
# One neutral colour for every comparator: the tissue hexes (liver brown, adipose gold, blood blue) no longer
# double as intervention-class colours. Empagliflozin, the comparator that stands apart, is drawn in black.
pb_d$mark_col <- ifelse(pb_d$comparator=="empagliflozin", "black", "grey45")
pb <- ggplot(pb_d, aes(rho, ylab)) +
  geom_vline(xintercept=0, linewidth=0.4, color="grey55") +
  geom_segment(aes(x=0, xend=rho, yend=ylab, color=mark_col), linewidth=0.6) +
  geom_point(aes(color=mark_col), size=2.4) +
  # left-align the "ns" and clear the marker: at nudge_x=0.024 with the default hjust=0.5 the label's
  # leading glyph sat on the point and was clipped by it (the same occlusion class as Fig 2a).
  geom_text(aes(label=ifelse(sig=="True"|sig==TRUE,"","ns")), nudge_x=0.030, hjust=0, size=2.8, color="grey45") +
  scale_color_identity() +
  # class tag on its own line: on one line "MS bariatric (surgery)" widened this column's axis by 20 pt, which
  # narrowed every column (panel c's cell pitch fell from 19.9 to 18.4 pt; panel d, holding the delta label, by 6 pt).
  scale_y_discrete(labels=function(x) sub(" (", "\n(", x, fixed=TRUE)) +
  scale_x_continuous(limits=c(-0.02,0.42), breaks=c(0,0.1,0.2,0.3,0.4), labels=lab_minus) +
  # No in-panel argument: the previous 3-line label was anchored inside the data region and
  # covered the MS bariatric (surgery) marker outright, and it stated "not a platform artifact" as an
  # absolute. The cross-platform control (+0.146, k = 11 vs +0.128, k = 8) is in the legend.
  labs(x="Spearman vs semaglutide", y=NULL)

# ---- c) Layered plasma core: shared IGF axis + mechanism-specific overlays ----
pc_d <- rd("F5c_layered_core.csv")
pc_d$marker <- factor(pc_d$marker, levels=rev(c("IGFBP1","IGFBP2","IL6","LEP","TFRC")))
ivl <- c("surgery\n(BBS)","diet\n(DiRECT)","sema-\nglutide","metformin","empagliflozin\n(EMPEROR)")
xlab <- c("surgery\n(BBS)"="surgery","diet\n(DiRECT)"="diet","sema-\nglutide"="semaglutide",
          "metformin"="metformin","empagliflozin\n(EMPEROR)"="empagliflozin")
pc_d$intervention <- factor(pc_d$intervention, levels=ivl)
# Fill = rev_beta / SD of that panel's rev_beta (prep_F5_data.py): the five panels are platform-native effects on
# different scales, so raw rev_beta on one colour scale overstated SD-unit panels against EMPEROR's log2 FC (2026-10-07).
pc <- ggplot(pc_d, aes(intervention, marker, fill=rev_scaled)) +
  geom_tile(color="white", linewidth=0.6) +
  scale_fill_gradient2(low=DN, mid="white", high=UP, midpoint=0, limits=c(-4,4), oob=scales::squish,
                       na.value="grey88", name="reversal\n(panel SD)", breaks=c(-4,0,4), labels=c(paste0("≤", fmt_signed(-4, 0)), "0", "≥+4")) +  # colour is capped at ±4; cells print exact values
  scale_x_discrete(labels=xlab) +
  labs(x=NULL, y=NULL) +
  theme(axis.text.x=element_text(angle=35, hjust=1), axis.text.y=element_text(face="italic"),
        legend.position="right", legend.key.width=unit(6,"pt"), legend.key.height=unit(10,"pt"))
# In-cell label colour: black or white, whichever contrasts more with the fill the scale gives that cell
# (same after_scale form as Figure 6c).
pc <- pc +
  geom_text(data=pc_d, aes(label=ifelse(is.na(rev_scaled),"·",fmt_signed(rev_scaled, 1, plus=TRUE)),
                           colour=after_scale(contrast_text_col(fill))), size=2.65)

# ---- d) Molecular reversal != clinical benefit: difference estimate with uncertainty (not bars) ----
ds <- rd("F5d_dissociation_stats.csv"); lo <- rd("F5d_loso.csv")
pdd <- ggplot() +
  # zero line stops below the two annotations: at 7.5 pt the full-height line struck through "crosses" and the "[".
  annotate("segment", x=0, xend=0, y=-Inf, yend=1.2, linetype="dashed", linewidth=0.4, color="grey55") +
  # leave-one-subject-out difference estimates (each drops one patient) — leverage spread, all positive.
  # Vertical jitter is seeded in position_jitter (re-applied at every build): unseeded, ggplot2 4.x drew a new
  # jitter on each ggsave, so the PNG twin differed from the PDF and every re-render changed the PDF (2026-10-06).
  geom_point(data=lo, aes(diff_nor_minus_rem, 1), position=position_jitter(width=0, height=0.11, seed=1),
             size=1.3, alpha=0.45, color="#5AAE61") +
  # bootstrap 95% CI (crosses 0) + the point difference
  geom_errorbarh(aes(y=1, xmin=ds$boot_ci_lo, xmax=ds$boot_ci_hi), height=0.14, linewidth=0.7, color="grey30") +
  geom_point(aes(ds$point_diff, 1), size=3.1, shape=18, color="grey15") +
  scale_x_continuous(limits=c(-0.62,0.82), breaks=c(-0.4,0,0.4), labels=lab_minus) +
  scale_y_continuous(limits=c(0.5,1.7)) +
  annotate("text", x=0.1, y=1.46, size=2.7, label=sprintf("Δ %s  [%s, %s]", fmt_signed(ds$point_diff, 2, plus=TRUE),
                                                          fmt_signed(ds$boot_ci_lo, 2), fmt_signed(ds$boot_ci_hi, 2, plus=TRUE))) +
  annotate("text", x=-0.58, y=1.28, hjust=0, size=2.65, fontface="italic", color="grey35",
           label="CI crosses 0 → ns") +
  # The "green: leave-one-subject-out" note is gone: the Figure 5 legend already defines the green points,
  # and the note was clipped at the panel edge once panel a's two-line y title narrowed this column (2026-10-05).
  labs(x="Δ median |reversal|\n(non-remitter − remitter)", y=NULL) +   # two lines: one line overran the column
  theme(axis.text.y=element_blank(), axis.ticks.y=element_blank(), axis.line.y=element_blank())
# ---- e) intervention-pair reversal-correlation matrix (no drug-class signature) ----
pe_d <- rd("F5e_intervention_matrix.csv")
ivord <- c("BBS (surg)","DiRECT (diet)","MS (surg)","sema","metformin","empagliflozin")
pe_d$ra <- match(pe_d$a, ivord); pe_d$rb <- match(pe_d$b, ivord)
# lower triangle only (one cell per unordered pair) — frees the other half for larger labels
pe_d$show <- ifelse(pe_d$ra > pe_d$rb, pe_d$rho, NA)
pe_d$a <- factor(pe_d$a, levels=ivord); pe_d$b <- factor(pe_d$b, levels=rev(ivord))
DLAB <- c("BBS (surg)"=COHORT_LABEL[["BBS"]],"DiRECT (diet)"="DiRECT","MS (surg)"="MS bariatric",
          "sema"="semaglutide","metformin"="metformin","empagliflozin"="empagliflozin")
pe <- ggplot(pe_d, aes(a, b, fill=show)) +
  geom_tile(aes(alpha=is.na(show)), color="white", linewidth=0.6) +
  scale_fill_gradient2(low=DN, mid="white", high=UP, midpoint=0, limits=c(-0.35,0.35), oob=scales::squish,
                       na.value="grey96", name="ρ", breaks=c(-0.3,0,0.3), labels=lab_minus) +
  scale_alpha_manual(values=c(`FALSE`=1,`TRUE`=0), guide="none") +
  scale_x_discrete(labels=DLAB) + scale_y_discrete(labels=DLAB) +
  annotate("text", x=1.35, y=2.5, hjust=0, size=2.65, fontface="italic", color="grey35", lineheight=0.95,
           label="the four weight-loss\npanels cohere;\nempagliflozin\nstands apart") +
  labs(x=NULL, y=NULL) +
  theme(axis.text.x=element_text(angle=35, hjust=1),
        legend.key.width=unit(5,"pt"), legend.key.height=unit(9,"pt"))
# In-cell label colour from the fill the scale gives that cell (empty upper-triangle cells carry no label).
pe <- pe +
  geom_text(data=pe_d, aes(label=ifelse(is.na(show),"",fmt_signed(show, 2, plus=TRUE)),
                           colour=after_scale(contrast_text_col(fill))), size=2.75)

# 2x3 grid (a,b,c / d,e-wide): a..e reading order = RESULTS callouts; panel e spans 2 cols so the 6x6 matrix is legible.
# Column widths: panel c's 5 x 5 in-cell values need wider cells at 7.5 pt; column 2 (panel b) gives up the width
# (column 1 cannot: panel d's one-line delta label already spans its full x range).
# free(type="space", side="b"): panel b's and d's x axes stop taking part in the row's bottom alignment, so their
# titles sit under their own ticks instead of below the tall rotated tick labels of panels c and e (their ticks +
# title fit inside the depth those rotated labels already take).
fig <- wrap_plots(pa, free(pb, type="space", side="b"), pc, free(pdd, type="space", side="b"), pe,
                  design="ABC\nDEE", widths=c(1, 0.88, 1.12)) +
  plot_annotation(tag_levels="a") &
  theme(plot.tag = element_text(face="bold", size=11, hjust=0, vjust=1),
        plot.tag.position = c(0.01, 1.02),
        plot.margin = margin(11, 6, 8, 6, "pt"))
save_figure_ckm(fig, "Figure_5", width_mm=183, height_mm=150, output_dir=".")
cat("done\n")
