# render_F4.R — Figure 4: Weight loss restores the molecular landscape toward lean, scaled by intensity;
# where reversal occurs it is durable. R/ggplot, LOCKED theme. Source: prep_F4_data.py -> source_data/F4*.
suppressMessages({library(ggplot2); library(patchwork); library(scales)})
source("theme_publication_ckm.R")  # bundled alongside this script
source("figure_style.R")           # house style: U+2212 minus (lab_minus, fmt_signed), fmt_n
set_publication_defaults_ckm()
SD <- "source_data"; rd <- function(p) read.csv(file.path(SD, p), stringsAsFactors = FALSE)
PRO<-"#0072B2"; METAB<-"#CC79A7"; METH<-"#D55E00"; NEU<-"#333333"
TIS <- c(plasma="#4D4D4D", liver="#8C6D31", adipose="#E1A100", muscle="#B2182B", blood="#2166AC")

# ---- a) Restoration toward lean: distribution of R (proteome + metabolome) ----
dist <- rd("F4a_restoration_dist.csv"); summ <- rd("F4a_summary.csv")
dist$layer <- factor(dist$layer, levels=c("metabolome","proteome"))
summ$layer <- factor(summ$layer, levels=c("metabolome","proteome"))
summ$lab <- sprintf("median %+.2f · %.0f%% CI>0", summ$median_R, summ$pct_restorative)
pa <- ggplot(dist, aes(R_restoration, layer, fill=layer)) +
  geom_vline(xintercept=0, linewidth=0.4, color="grey55") +
  geom_violin(scale="width", color=NA, alpha=0.55, width=0.8) +
  geom_point(data=summ, aes(median_R, layer), shape=23, size=2.4, fill="white", color="black", stroke=0.6) +
  # Kept ON each violin above its diamond (2026-10-06): a below-violin placement left the proteome label midway
  # between the two violins, so it could be read as either one's median.
  geom_text(data=summ, aes(x=median_R, y=layer, label=lab), vjust=-1.6, size=2.8, color=NEU) +
  scale_fill_manual(values=c(proteome=PRO, metabolome=METAB), guide="none") +
  scale_x_continuous(limits=c(-5,6), breaks=c(-4,-2,0,2,4,6), labels=lab_minus) +
  annotate("text", x=-4.6, y=2.5, label="toward lean →", hjust=0, size=2.8, fontface="italic", color="grey35") +
  labs(x="restoration toward lean (R)", y=NULL)

# ---- b) % toward lean, scaled by weight-loss intensity ----
pb_d <- rd("F4b_pct_toward_lean.csv")
pb_d$tissue <- factor(pb_d$tissue, levels=names(TIS))
pb_d$lab <- sprintf("%s (%s)", pb_d$context, pb_d$tissue)
pb_d <- pb_d[order(pb_d$pct_toward_lean),]; pb_d$lab <- factor(pb_d$lab, levels=pb_d$lab)
# open circles = NOT distinguishable from the 50% chance line (exact binomial P >= 0.05) — the
# near-chance contexts are marked.
pb_d$ns <- as.logical(pb_d$ns_vs_chance)
pb <- ggplot(pb_d, aes(pct_toward_lean, lab, color=tissue)) +
  geom_vline(xintercept=50, linetype="dashed", linewidth=0.4, color="grey40") +
  geom_segment(aes(x=50, xend=pct_toward_lean, yend=lab), linewidth=0.5) +
  geom_point(aes(shape=ns, fill=ns), size=2, stroke=0.7) +
  scale_color_manual(values=TIS, name=NULL) +
  scale_shape_manual(values=c(`FALSE`=16, `TRUE`=21), guide="none") +
  scale_fill_manual(values=c(`FALSE`=NA, `TRUE`="white"), guide="none") +
  scale_x_continuous(limits=c(48,70), breaks=c(50,55,60,65,70), labels=lab_minus) +
  scale_y_discrete(expand=expansion(add=c(1.2, 0.6))) +
  # extra bottom band (add 1.2 vs default 0.6) gives "chance" its own row below the last context, set just
  # right of the dashed line, so it no longer sits on the x-axis line, the dashed line or the blood marker.
  annotate("text", x=50.25, y=0.05, label="chance", size=2.8, color="grey35", fontface="italic", hjust=0, vjust=0) +
  # placed mid-right: rows 5-8 all end below 55%, and the tissue legend occupies the bottom-right
  # (inside, right-aligned to the panel edge) — anchoring here keeps the note clear of both the data and the legend.
  annotate("text", x=69.6, y=6.9, label="open = not distinguishable\nfrom chance (P ≥ 0.05)",
           size=2.8, color="grey35", fontface="italic", hjust=1, vjust=0.5, lineheight=0.95) +
  labs(x="% of marks moving toward lean", y=NULL) +
  theme(legend.position="inside", legend.position.inside=c(1,0.04), legend.justification=c(1,0),
        legend.key.size=unit(7,"pt"), legend.key.spacing.y=unit(3,"pt"),
        legend.background=element_rect(fill=alpha("white",0.7), color=NA))

# ---- c) Durability: adipose 2yr vs 5yr (RYGB) ----
pc_d <- rd("F4c_durability_adipose_points.csv"); ds <- rd("F4c_durability_summary.csv")
lim <- 2.2
# clamp PER COLUMN so out-of-window genes are drawn at the +/-2.2 edge. The former pmin(pmax()) over the two-column
# data.frame returned NA for those cells, and ggplot silently dropped 56 of the 4,000 points (2026-10-06).
pc_d$rev2 <- pmin(pmax(pc_d$rev2, -lim), lim); pc_d$rev5 <- pmin(pmax(pc_d$rev5, -lim), lim)
# Stats label: every value read from F4c_durability_summary.csv, each with the subset it uses. rho = all canonical genes
# (n_all); sign retention = genes with a 2-year P < 0.05 (n_sig; threshold from prep_F4_data.py `d.p2<0.05`).
pc_lab <- paste0("ρ = ", fmt_signed(ds$spearman_all, 2, plus=TRUE), " (", fmt_n(ds$n_all), ")<br>",
                 "2-year <i>P</i> &lt; 0.05, ", fmt_n(ds$n_sig), ":<br>",
                 sprintf("%.0f%%", ds$sign_retained_sig), " sign-retained")
# The three-line label no longer fits a quadrant without covering points, so c gets the same stats band above its
# data window as d. BAND = band height as a fraction of the data range, shared by c and d so their windows align.
BAND <- 0.40
# ggplot centres a y-axis title on the whole panel, band included, which left the c/d titles ~21 pt above their data
# windows. y = 0 (the window centre) sits at fraction YT_F of the panel height H; hjust both places and justifies the
# rotated title, so centring a title of length L there needs hjust = (YT_F - r/2) / (1 - r), r = L/H. H = 178.3 pt and
# L (below) were measured in the 158 mm PDF (2026-10-06); re-measure if the page height, BAND or a title changes.
YT_F <- (0.05 + 0.5) / (0.05 + 1 + BAND)
yt_hj <- function(L_pt, H_pt = 178.3) (YT_F - L_pt / H_pt / 2) / (1 - L_pt / H_pt)
# ggtext spaces lines at lineheight x font size, so 0.95 printed the PNG twin's lines ~7.6 pt apart (cramped) while the
# cairo PDF used ~9.4 pt (set by its font metrics, unchanged by this value); 1.14 gives the PNG ~9.1 pt, the former
# geom_label(lineheight = 0.95) step (measured 2026-10-06).
RT_LH <- 1.14
pc <- ggplot(pc_d, aes(rev2, rev5)) +
  annotate("rect", xmin=0, xmax=lim, ymin=0, ymax=lim, fill="#E8F0E8") +
  annotate("rect", xmin=-lim, xmax=0, ymin=-lim, ymax=0, fill="#E8F0E8") +
  # x = 0 reference stops at the top of the data window so it does not cross the stats band above it
  geom_hline(yintercept=0, linewidth=0.3, color="grey70") +
  annotate("segment", x=0, xend=0, y=-Inf, yend=lim, linewidth=0.3, color="grey70") +
  geom_abline(slope=1, intercept=0, linetype="dashed", linewidth=0.4, color="grey45") +
  geom_point(size=0.35, alpha=0.25, color="#1B7837") +
  scale_x_continuous(limits=c(-lim,lim), breaks=c(-2,-1,0,1,2), labels=lab_minus) +
  scale_y_continuous(limits=c(-lim,lim), breaks=c(-2,-1,0,1,2), labels=lab_minus,
                     expand=expansion(add=c(0.05*2*lim, BAND*2*lim))) +
  ggtext::geom_richtext(data=data.frame(x=-2.1, y=lim, label=pc_lab), aes(x, y, label=label), inherit.aes=FALSE,
                        hjust=0, vjust=0, size=2.8, fill="white", label.colour=NA, lineheight=RT_LH, family=BASE_FONT,
                        label.margin=unit(c(0, 0, 2, 0), "pt")) +   # lifts the box clear of points clamped to the top edge
  labs(x="2-year reversal", y="5-year reversal") +
  theme(axis.title.y=element_text(hjust=yt_hj(60.0)))   # L of "5-year reversal"

# ---- e) proteome 2yr->12yr durability (Yousri RYGB SomaLogic) ----
pe_d <- rd("F4d_yousri_points.csv"); lim2 <- 4   # panel d (proteome durability)
# heavy-tailed robust-z: points beyond +/-4 are clamped PER COLUMN to the window edge, so all 1,200 plotted proteins are
# drawn (dropping them by the scale limits hid 302 of 1,200; 2026-10-06). Limits and breaks are unchanged.
pe_d$z2 <- pmin(pmax(pe_d$z2, -lim2), lim2); pe_d$z12 <- pmin(pmax(pe_d$z12, -lim2), lim2)
# Stats label: every value read from F4c_durability_summary.csv, each with the subset it uses. rho = all overlapping
# proteins (prot_n_all); same-direction % and the median |12y|/|2y| magnitude ratio = proteins with a 2-year q < 0.10
# (prot_n_sig; threshold from prep_F4_data.py `rev_q<0.10`).
pe_lab <- paste0("ρ = ", fmt_signed(ds$prot_spearman_2_12yr, 2, plus=TRUE), " (", fmt_n(ds$prot_n_all), ")<br>",
                 "2-year <i>q</i> &lt; 0.10, ", fmt_n(ds$prot_n_sig), ":<br>",
                 sprintf("%.0f%%", ds$prot_sign_retained), " same direction<br>",
                 "magnitude ", sprintf("%.2f", ds$prot_mag_ratio), "×")
pe <- ggplot(pe_d, aes(z2, z12)) +
  annotate("rect", xmin=0, xmax=lim2, ymin=0, ymax=lim2, fill="#E8EEF6") +
  annotate("rect", xmin=-lim2, xmax=0, ymin=-lim2, ymax=0, fill="#E8EEF6") +
  # x = 0 reference stops at the top of the data window so it does not cross the stats band above it
  geom_hline(yintercept=0, linewidth=0.3, color="grey70") +
  annotate("segment", x=0, xend=0, y=-Inf, yend=lim2, linewidth=0.3, color="grey70") +
  geom_abline(slope=1, intercept=0, linetype="dashed", linewidth=0.4, color="grey45") +
  geom_point(size=0.35, alpha=0.28, color="#0072B2") +
  scale_x_continuous(limits=c(-lim2,lim2), breaks=c(-3,0,3), labels=lab_minus) +
  scale_y_continuous(limits=c(-lim2,lim2), breaks=c(-3,0,3), labels=lab_minus,
                     expand=expansion(add=c(0.05*2*lim2, BAND*2*lim2))) +
  # top padding (BAND x the data range) is an empty band above the +/-4 data window that holds the stats box,
  # which previously sat over ~22 plotted proteins; limits and breaks are unchanged.
  # anchor must stay inside the +/-4 limits (an annotation beyond them is dropped), so it sits at y = 4 and grows up.
  ggtext::geom_richtext(data=data.frame(x=-3.9, y=lim2, label=pe_lab), aes(x, y, label=label), inherit.aes=FALSE,
                        hjust=0, vjust=0, size=2.8, fill="white", label.colour=NA, lineheight=RT_LH, family=BASE_FONT,
                        label.margin=unit(c(0, 0, 2, 0), "pt")) +   # lifts the box clear of points clamped to the top edge
  labs(x="2-year reversal (z)", y="12-year reversal (z)") +
  theme(axis.title.y=element_text(hjust=yt_hj(78.0)))   # L of "12-year reversal (z)"

# ---- d) Methylation restoration = age-drift confounded (caution) ----
pd_d <- rd("F4e_methyl_age_drift.csv")   # panel e (methylome caution)
# two INDEPENDENT cohorts at two intervals — no connecting line (it would imply a within-cohort time course).
pdd <- ggplot(pd_d, aes(interval_mo, spearman_delta_bmi)) +
  geom_point(size=2.6, color=METH) +
  geom_text(aes(label=cohort), vjust=-1.1, size=2.8) +
  scale_x_continuous(limits=c(0,24), breaks=c(3,18), labels=lab_minus) +
  scale_y_continuous(limits=c(0,0.7), breaks=c(0,0.2,0.4,0.6), labels=lab_minus) +
  annotate("text", x=12, y=0.10, label="two cohorts, two intervals —\nnot a time course", size=2.8, fontface="italic", color="grey35", lineheight=0.95) +
  labs(x="sampling interval (months)", y="Δ vs BMI-axis (Spearman)")

# layout: top row = restoration (a wide dist, b wide gradient); bottom row = durability pair (c,d) + methylome (e).
# tag order a..e = restoration-dist / %toward-lean / adipose-durability / proteome-durability / methylome-caution.
# free(pc, "label", "l"): the shared grid gives the bottom row panel a's wide y-label gutter ("metabolome"),
# which stranded c's y-axis title ~16 mm from its ticks; freeing only c's left label keeps panels aligned.
# heights c(1, 1.15) at 158 mm (was c(1,1) at 150 mm, 2026-10-06): the extra 8 mm goes to the bottom row; the top row
# keeps its former size. It does NOT fully pay for the bands: d's data window grew ~7% (its band was already there), but
# c's new band cost c ~13% of its window height (~141 -> ~123 pt tall at an unchanged ~104 pt width; y = x now ~50 deg,
# was ~54). With BAND shared, c and d now have identical data windows.
fig <- (pa + pb) / (free(pc, type="label", side="l") + pe + pdd) +
  plot_layout(heights=c(1,1.15)) +
  plot_annotation(tag_levels="a") &
  theme(plot.tag = element_text(face="bold", size=11, hjust=0, vjust=1),
        plot.tag.position = c(0.01, 1.02),
        plot.margin = margin(11, 6, 8, 6, "pt"))
save_figure_ckm(fig, "Figure_4", width_mm=183, height_mm=158, output_dir=".")
cat("done\n")
