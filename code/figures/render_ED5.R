# render_ED5.R — Extended Data 5: methylation-expression reversal shows limited concordance in two
# cohort-level tissue comparisons.
# (a) muscle meth-Δ vs expr-Δ (weak negative); (b) blood (no coupling); (c) what the comparison can
# and cannot support. Panels a/b carry their tissue in the panel title (and the ρ lines in the subtitle):
# without it a reader cannot tell which scatter is which.
suppressMessages({library(ggplot2); library(patchwork); library(scales)})
source("theme_publication_ckm.R")  # bundled alongside this script
source("figure_style.R")           # house style: U+2212 minus (lab_minus, fmt_signed), fmt_n
set_publication_defaults_ckm()
SD <- "source_data"; rd <- function(p) read.csv(file.path(SD, p), stringsAsFactors=FALSE)
SIGc<-"#B2182B"; NSc<-"grey65"; NEU<-"#333333"
sm <- rd("ED5_summary.csv")

mkscatter <- function(file, pair) {
  d <- rd(file); d$expr_sig <- d$expr_sig %in% c("True", TRUE, "TRUE")
  qx <- quantile(d$meth_delta, c(.01,.99), na.rm=TRUE); qy <- quantile(d$expr_delta, c(.01,.99), na.rm=TRUE)
  s <- sm[sm$pair==pair,]
  ggplot(d, aes(meth_delta, expr_delta)) +
    geom_hline(yintercept=0, linewidth=0.3, color="grey80") + geom_vline(xintercept=0, linewidth=0.3, color="grey80") +
    geom_point(data=subset(d,!expr_sig), size=0.4, alpha=0.18, color=NSc) +
    geom_point(data=subset(d, expr_sig), size=0.5, alpha=0.5, color=SIGc) +
    geom_smooth(method="lm", se=FALSE, color="black", linewidth=0.5, formula=y~x) +
    scale_x_continuous(labels=lab_minus) + scale_y_continuous(labels=lab_minus) +
    coord_cartesian(xlim=qx, ylim=qy) +
    labs(x="methylation Δβ (post−pre)", y="expression Δ (post−pre)",
         title=sprintf("%s (cohort-level)", pair),
         # Stage 4f (D8): U+2212 minus via fmt_signed (same %+.2f rounding, so the values match panel c) and the
         # house count style "n = 9,564" via fmt_n.
         subtitle=sprintf("ρ(all) = %s  (%s)\nρ(expr-sig) = %s  (%s)", fmt_signed(s$rho_all, 2, plus=TRUE), fmt_n(s$n_all),
                          fmt_signed(s$rho_sig, 2, plus=TRUE), fmt_n(s$n_sig))) +
    theme(plot.title=element_text(size=8, color="grey30"),
          plot.subtitle=element_text(color="black", lineheight=0.95))
}
# Stage 4d (2026-10-06): the rho lines were an in-panel label drawn over dense points; they now sit above the panel as
# the subtitle (same string, black, theme 8 pt), and the tissue line moved to the title slot styled as the old subtitle
# (8 pt grey30). Clip stays on: coord_cartesian only zooms, so clip="off" would spill out-of-window points and the fit.
pa <- mkscatter("ED5_muscle_scatter.csv","muscle")
pb <- mkscatter("ED5_blood_scatter.csv","blood")

# c) scope of the cross-layer comparison — neutral result summary (round 7: replaced a rebuttal-style slide)
# w=30 made the block taller than the panel and the last line was clipped (found 2026-10-03).
wrapc <- function(s, w=38) paste(strwrap(s, width=w), collapse="\n")
# Stage 4 (2026-10-06): text raised to the 7.5 pt floor (title kept ~1.2x the body). At that size the longest wrapped
# line is ~130 pt against a 133 pt panel, so the canvas has no expansion, the text starts at the panel's left edge and
# the title sits at the panel top (level with a/b); clip="off" so any overflow shows as ink instead of being cut.
pc <- ggplot() + scale_x_continuous(limits=c(0,10), expand=c(0,0)) + scale_y_continuous(limits=c(0,10), expand=c(0,0)) +
  coord_cartesian(clip="off") +
  annotate("text", x=0, y=10, hjust=0, vjust=1, size=3.16, fontface="bold", label="Cross-layer concordance") +
  annotate("text", x=0, y=9.1, hjust=0, vjust=1, size=2.65, lineheight=1.2, label=paste0(
    wrapc("Gene-level methylation and expression reversal are weakly to non-concordant: muscle ρ = −0.19 / −0.35, blood ρ = −0.01 (ns)."), "\n\n",
    wrapc("Correlations are cohort-level and gene-level (UCSC RefGene), not within-person or promoter-resolved."), "\n\n",
    wrapc("A within-person, promoter-resolved test needs same-subject, multi-layer cohorts."))) +
  theme_void(base_family=BASE_FONT) +
  theme(plot.background=element_rect(fill="white", color=NA),
        panel.background=element_rect(fill="white", color=NA))

fig <- wrap_plots(pa, pb, pc, ncol=3) +
  plot_annotation(tag_levels="a",
    theme=theme(plot.background=element_rect(fill="white", color=NA))) &
  theme(plot.tag=element_text(face="bold", size=11, hjust=0, vjust=1), plot.tag.position=c(0.01,1.04),
        plot.margin=margin(13,6,8,6,"pt"))
# height 82 -> 90 mm (Stage 4d): the +8 mm is the rho block now above the a/b panels; the data areas keep their height.
save_figure_ckm(fig, "Figure_ED5", width_mm=183, height_mm=90, output_dir=".")
cat("done\n")
