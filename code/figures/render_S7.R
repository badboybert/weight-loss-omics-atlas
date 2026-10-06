# render_S7.R — Supplementary Fig. S7 (provisional; final number reconciled at repackage)
# DRUG-CLASS RECONCILIATION.
# Two complementary metrics per powered intervention pair, side by side:
#   left  = effect-size Spearman rho over jointly-measured proteins (ref 0)
#   right = power-normalised significant-reverser overlap fold (ref 1.0)
# Colour = metric-agreement class; filled / open = within-metric significant / ns; orange ring = the
# empagliflozin-specific decoupling cases. Source: results/drug_class_fig5_panel.tsv.
suppressMessages({library(ggplot2); library(patchwork); library(scales)})
source("theme_publication_ckm.R")  # bundled alongside this script
source("figure_style.R")
set_publication_defaults_ckm()
FIGDIR <- "."
RES    <- "../../results"
SD     <- file.path(FIGDIR, "source_data")

d <- read.delim(file.path(RES, "drug_class_fig5_panel.tsv"), stringsAsFactors = FALSE)
d$sig  <- d$significant %in% c("True","TRUE",TRUE)
d$pair <- gsub("MS_bariatric","MS", d$pair_label); d$pair <- gsub(" x "," × ", d$pair)

# class ordering (facet rows, top -> bottom) and within-class order by descending rho
clev  <- c("DIET x SURGERY","within-SURGERY","DRUG x SURGERY","DIET x DRUG","within-DRUG")
# Stage 4f T3: class-pair names in Figure S6a's word order ("surgery × diet", "drug × diet"); row order unchanged.
cdisp <- c("DIET x SURGERY"="surgery ×\ndiet","within-SURGERY"="within\nsurgery",
           "DRUG x SURGERY"="drug ×\nsurgery","DIET x DRUG"="drug ×\ndiet","within-DRUG"="within\ndrug")
d$classf <- factor(cdisp[d$class_pair], levels = cdisp[clev])
rho_by_pair <- setNames(d$value[d$metric=="effect_size_rho"], d$pair[d$metric=="effect_size_rho"])
ord <- unique(d[,c("pair","class_pair")]); ord$rho <- rho_by_pair[ord$pair]
ord$crank <- as.integer(factor(ord$class_pair, levels=clev))
ord <- ord[order(ord$crank, ord$rho),]           # asc rho within class => highest at top
d$pair <- factor(d$pair, levels = ord$pair)

# empagliflozin-specific decoupling set (task): metformin x empa + empa x {sema,BBS,DiRECT}
flagset <- c("metformin × empagliflozin","empagliflozin × semaglutide",
             "empagliflozin × BBS","empagliflozin × DiRECT")
d$flag  <- as.character(d$pair) %in% flagset

d$agreef <- factor(d$agree, levels=c("concordant-positive","concordant-null","discordant"))
# Stage 4f T1: class = hue, significance = filled vs open (both legends used grey lightness before). Blue kept;
# discordant = wine #882255 (Tol muted); concordant-null = teal #009988 (Tol vibrant; the first pick, olive #999933, was
# CIEDE2000 5 from the orange ring under deutan simulation). Pairs that must be told apart (blue/teal/wine/orange ring,
# all six): CIEDE2000 >= 19 under normal, deutan and protan vision, >= 10 under tritan (colorspace, Machado 2009 sev. 1);
# every hue >= 3:1 against white.
agcol <- c("concordant-positive"="#0072B2","concordant-null"="#009988","discordant"="#882255")
d$sigf <- factor(ifelse(d$sig,"significant","ns"), levels=c("significant","ns"))

A  <- subset(d, metric=="effect_size_rho")
Bd <- subset(d, metric=="overlap_fold")

# ---- write source CSV ----
src <- d[order(d$classf, d$pair, d$metric),
         c("pair","class_pair","metric","value","p","sig","samedir_frac","agree","flag")]
names(src)[names(src)=="sig"] <- "within_metric_significant"
write.csv(src, file.path(SD,"S7_drug_class_reconciliation.csv"), row.names=FALSE)

# Filled (shape 19) = significant, open (shape 21, white fill so the stem does not show through) = ns; the rim
# carries the class colour. size 2.5 + stroke 0.8 keeps the old outer size (2.7 + 0.5) with a rim visible when open.
# Significance keys are black, not grey25: under deutan simulation wine renders as a grey25-like dark grey.
base_pt <- function(p) p +
  geom_point(aes(colour=agreef, shape=sigf), fill="white", size=2.5, stroke=0.8) +
  geom_point(data=function(x) x[x$flag,], shape=21, size=4.4, color="#D55E00", fill=NA, stroke=0.85) +
  scale_colour_manual(values=agcol, name="metric agreement", drop=FALSE) +
  scale_shape_manual(values=c(significant=19, ns=21), name="within-metric test", drop=FALSE) +
  guides(colour=guide_legend(order=1, override.aes=list(shape=19)),
         shape=guide_legend(order=2, override.aes=list(colour="black")))

# ---- Panel A: effect-size rho ----
pa <- ggplot(A, aes(value, pair)) +
  geom_vline(xintercept=0, linewidth=0.4, color="grey50", linetype="22") +
  geom_segment(aes(x=0, xend=value, yend=pair), linewidth=0.45, color="grey78")
pa <- base_pt(pa) +
  facet_grid(classf ~ ., scales="free_y", space="free_y") +
  scale_x_continuous(limits=c(-0.10,0.40), breaks=c(0,0.1,0.2,0.3), labels=lab_minus) +
  # Stage 4f T3: display "MS" as "MS bariatric" (COHORT_LABEL); the pair keys and the source CSV keep "MS".
  scale_y_discrete(labels=function(x) gsub("\\bMS\\b", COHORT_LABEL[["MS"]], x, perl=TRUE)) +
  geom_label(data=data.frame(classf=factor(cdisp["within-DRUG"],levels=cdisp[clev]),
                             value=0.385, pair=factor("empagliflozin × semaglutide",levels=ord$pair)),
             aes(x=value,y=pair), inherit.aes=FALSE, hjust=1, vjust=0.5, size=2.8,
             label="empagliflozin ≈ 0 vs\nweight-loss panels", fill="white", linewidth=0,
             lineheight=0.92, color="grey20") +
  labs(x="effect-size Spearman ρ", y=NULL) +
  theme(strip.text.y=element_blank(), strip.background=element_blank(),
        legend.position="none")

# ---- Panel B: significant-reverser overlap fold ----
pb <- ggplot(Bd, aes(value, pair)) +
  geom_vline(xintercept=1, linewidth=0.4, color="grey50", linetype="22") +
  geom_segment(aes(x=1, xend=value, yend=pair), linewidth=0.45, color="grey78")
Bd$dircol <- ifelse(Bd$flag, "#B2182B", "grey40")   # red = empagliflozin decoupling (chance-level same-dir)
pb <- base_pt(pb) +
  facet_grid(classf ~ ., scales="free_y", space="free_y") +
  scale_x_continuous(limits=c(0.62,2.02), breaks=c(0.8,1.0,1.2,1.4,1.6,1.8), labels=lab_minus) +
  labs(x="sig-reverser overlap (fold)", y=NULL) +
  theme(axis.text.y=element_blank(), axis.ticks.y=element_blank(),
        strip.text.y=element_blank(), strip.background=element_blank(),
        legend.position="bottom", legend.box="vertical", legend.box.just="left",
        legend.margin=margin(1,4,1,4))

# Same-direction % column, in its own narrow panel (was geom_text at x=2.0 inside b, where "67%" sat on
# the 1.84-fold marker). Same values, format, size and colours; the class strips move here (rightmost).
# Stage 4f T2: column header above the top row (right-aligned like the values; clip off so it can sit above the panel).
hdr <- data.frame(classf=factor(cdisp[clev[1]], levels=cdisp[clev]))
pc <- ggplot(Bd, aes(x=0.8, y=pair)) +
  geom_text(aes(label=sprintf("%.0f%%",100*samedir_frac)), hjust=1, size=2.8, color=Bd$dircol) +
  geom_text(data=hdr, aes(x=0.8, y=Inf), label="same dir.", inherit.aes=FALSE, hjust=1, vjust=-0.6,
            size=2.8) +
  facet_grid(classf ~ ., scales="free_y", space="free_y") +
  scale_x_continuous(limits=c(0,1), expand=c(0,0)) +
  coord_cartesian(clip="off") +
  labs(x=NULL, y=NULL) +
  theme(axis.line=element_blank(), axis.ticks=element_blank(), axis.text=element_blank(),
        strip.text.y=element_text(angle=0, lineheight=0.9), legend.position="none")

fig <- (pa | pb | pc) + plot_layout(widths=c(1,1.06,0.19), guides="collect") +
  plot_annotation(
    # title removed (duplicates the Additional file 9 legend headline). Subtitle KEPT: it is the
    # panel's only colour key (orange ring / blue) and the legend does not carry that encoding.
    subtitle="15 adequately powered pairs (underpowered excluded by design).\nOrange ring and red % mark the empagliflozin-specific decoupling; blue = concordant on both metrics.",
    tag_levels=list(c("a","b","")),
    theme=theme(legend.position="bottom", legend.box="vertical", legend.box.just="left",
                legend.spacing.y=unit(3,"pt"))) &
  theme(plot.tag=element_text(face="bold", size=11, hjust=0, vjust=1), plot.tag.position=c(0.005,1.045),
        plot.title=element_text(size=8.8, hjust=0, margin=margin(t=2,b=2)),
        plot.subtitle=element_text(color="grey30", margin=margin(b=4)),
        plot.margin=margin(16,6,7,6,"pt"))
save_figure_ckm(fig, "Figure_S7", width_mm=183, height_mm=170, output_dir=FIGDIR)
cat("done S7\n")
