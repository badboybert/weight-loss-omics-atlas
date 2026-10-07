# render_F1.R — Figure 1 (SPINE): the question, the data landscape, a reproducible score.
# R/ggplot, locked publication theme. Panel a redrawn 2026-07-21 as a horizontal 3-stage
# routing schematic (atlas -> harmonized per-mark effect -> the four planned analyses); the
# declarative "context, not the molecule" endpoint is removed (it pre-announced the conclusion)
# and "40 cohorts" is corrected to "40 analysis panels". NO "prespecified" (nothing was preregistered).
suppressMessages({library(ggplot2); library(patchwork); library(scales)})
source("theme_publication_ckm.R")  # bundled alongside this script
source("figure_style.R")           # house style: U+2212 minus (lab_minus, fmt_signed), fmt_p_md (ggtext), contrast_text_col
set_publication_defaults_ckm()
RES <- "../../results"
SD <- "source_data"
PRO<-"#0072B2"; TXN<-"#009E73"; MET<-"#CC79A7"; MEY<-"#D55E00"; NEU<-"#333333"
LAYERCOL <- c(proteome=PRO, transcriptome=TXN, metabolome=MET, methylation=MEY)
arr <- arrow(length=unit(4.5,"pt"), type="closed")
BOXG<-"#F2F7F5"; BOXO<-"#FBEEE4"   # green/orange soft panel fills

# a) study-design schematic — horizontal 3-stage flow (full-width banner)
rectb <- function(xmin,xmax,ymin,ymax,fill,col,lw=0.4)
  annotate("rect", xmin=xmin,xmax=xmax, ymin=ymin,ymax=ymax, fill=fill, color=col, linewidth=lw)
txt <- function(x,y,label,size=2.9,hjust=0.5,fontface="plain",color="black",lineheight=0.95)
  annotate("text", x=x,y=y, label=label, size=size, hjust=hjust, fontface=fontface, color=color, lineheight=lineheight)

# Analysed-panel count read from the manifest, not typed (a typed "40" went stale when MTBLS218 was excluded, 2026-10-07).
N_AN <- sum(read.delim(file.path(RES,"panel_manifest_full.tsv"), stringsAsFactors=FALSE)$status == "ANALYZED")
pa <- ggplot() + xlim(0,31.2) + ylim(0,10) +
  # ---- stage 1: intervention atlas ----
  rectb(0.3,9.6,0.4,9.6,BOXG,TXN) +
  txt(4.95,8.95,"INTERVENTION ATLAS",size=2.95,fontface="bold") +
  txt(1.5,7.5,as.character(N_AN),size=5.0,fontface="bold",color=TXN) +
  txt(3.1,7.85,"analysis",size=2.9,hjust=0) + txt(3.1,7.1,"panels",size=2.9,hjust=0) +
  txt(0.8,6.0,"within-person & randomized",size=2.7,hjust=0,fontface="italic",color="grey30") +
  txt(0.8,5.1,"Intervention families",size=2.85,hjust=0,fontface="bold") +
  txt(0.8,4.35,"diet · surgery · drugs · exercise",size=2.7,hjust=0) +
  txt(0.8,3.35,"Molecular layers",size=2.85,hjust=0,fontface="bold") +
  annotate("point",x=1.05,y=2.55,size=2.0,color=PRO)+txt(1.4,2.55,"proteome",size=2.7,hjust=0)+
  annotate("point",x=4.9,y=2.55,size=2.0,color=TXN)+txt(5.25,2.55,"transcriptome",size=2.7,hjust=0)+
  annotate("point",x=1.05,y=1.75,size=2.0,color=MEY)+txt(1.4,1.75,"methylome",size=2.7,hjust=0)+
  annotate("point",x=4.9,y=1.75,size=2.0,color=MET)+txt(5.25,1.75,"metabolome",size=2.7,hjust=0)+
  txt(0.8,1.05,"adipose·liver·muscle·blood·plasma",size=2.65,hjust=0,fontface="italic",color="grey35") +
  annotate("segment",x=9.7,xend=10.8,y=5.0,yend=5.0,arrow=arr,linewidth=0.5) +
  # ---- stage 2: harmonized per-mark effect ----
  rectb(10.9,20.1,0.4,9.6,BOXG,TXN) +
  txt(15.5,8.95,"PER-MARK EFFECT",size=2.95,fontface="bold") +
  # Time-point labels sit under smaller circles at 7.5 pt: inside the circles they overran at 5.8-6.3 pt.
  # Neutral circles: blue/orange/green here mean the molecular layers keyed in stage 1, so time points get no colour.
  annotate("point",x=12.6,y=7.45,size=4.6,shape=21,fill="grey92",color="grey40")+txt(12.6,6.5,"baseline",size=2.65)+
  annotate("point",x=15.5,y=7.45,size=4.6,shape=21,fill="grey92",color="grey40")+txt(15.5,6.5,"intervention",size=2.65)+
  annotate("point",x=18.4,y=7.45,size=4.6,shape=21,fill="grey92",color="grey40")+txt(18.4,6.5,"follow-up",size=2.65)+
  annotate("segment",x=13.5,xend=14.6,y=7.45,yend=7.45,arrow=arr,linewidth=0.4)+
  annotate("segment",x=16.4,xend=17.5,y=7.45,yend=7.45,arrow=arr,linewidth=0.4)+
  rectb(11.5,19.5,4.15,6.0,"white",TXN,lw=0.35)+  # ymin 4.3 -> 4.15: descenders sat 0.12 pt above the rule (2026-10-07)
  txt(15.5,5.4,"signed reversal effect",size=2.85,fontface="bold",color=TXN)+
  txt(15.5,4.7,"platform-native change",size=2.7)+  # not "(post − pre)": several panels are treatment-vs-control or crossover (2026-10-07)
  txt(15.5,3.2,"rank-standardized within panel,",size=2.65,fontface="italic",color="grey30")+
  txt(15.5,2.45,"synthesized across panels",size=2.65,fontface="italic",color="grey30")+
  txt(15.5,1.5,"→ direction, magnitude, uncertainty",size=2.65)+
  annotate("segment",x=20.2,xend=21.3,y=5.0,yend=5.0,arrow=arr,linewidth=0.5) +
  # ---- stage 3: the four planned analyses ----
  rectb(21.4,30.9,0.4,9.6,BOXO,MEY) +
  txt(26.15,9.15,"ANALYSIS FRAMEWORK",size=2.95,fontface="bold") +
  # Boxes resized so every line fits at 7.5 pt (the determinant list was 6.7 pt on two lines).
  rectb(21.75,30.55,7.95,8.70,"white",MEY,lw=0.3)+txt(22.1,8.32,"1  Reproducibility",size=2.65,hjust=0)+
  rectb(21.75,30.55,4.35,7.83,"#F6E2CE",MEY,lw=0.5)+
  txt(22.1,7.47,"2  Determinants (PRIMARY)",size=2.65,hjust=0,fontface="bold")+
  txt(22.1,6.80,"constraint · druggability ·",size=2.65,hjust=0)+
  txt(22.1,6.13,"GWAS burden · cis-architecture ·",size=2.65,hjust=0)+
  txt(22.1,5.46,"τ · causal status",size=2.65,hjust=0)+
  txt(22.1,4.75,"transcriptome-powered (k = 9)",size=2.65,hjust=0,fontface="italic",color="grey35")+
  rectb(21.75,30.55,2.55,4.23,"white",MEY,lw=0.3)+
  txt(22.1,3.87,"3  Shared context",size=2.65,hjust=0)+
  txt(22.1,3.20,"tissue × intervention family",size=2.65,hjust=0,color="grey35")+
  rectb(21.75,30.55,0.75,2.43,"white",MEY,lw=0.3)+
  txt(22.1,2.07,"4  Restoration & durability",size=2.65,hjust=0)+
  txt(22.1,1.40,"BMI-aligned lean ref · multi-year",size=2.65,hjust=0,color="grey35")+
  theme_void(base_family=BASE_FONT) +
  theme(plot.margin=margin(2,3,2,3,"pt"))

# b) data landscape (layer x tissue, bubble = panel n)
m <- read.delim(file.path(RES,"panel_manifest_full.tsv"), stringsAsFactors=FALSE)
# Analysed panels only (same rule as N_AN in panel a; 1b had also drawn the corroboration-only and comparator panels),
# and the Yousri 12-year arm re-measures the 2-year cohort, so its participants are counted once (2026-10-07).
m <- m[m$status == "ANALYZED",]
stopifnot(sum(m$panel %in% c("yousri_rygb_2yr","yousri_rygb_12yr")) == 2)
m <- m[m$panel != "yousri_rygb_12yr",]
tmap <- c(plasma="plasma/serum", serum="plasma/serum", whole_blood="blood", PBMC="blood",
          SAT_adipose="adipose", skeletal_muscle="muscle", liver="liver", blood="blood",
          blood_neutrophil="blood")
m$tis <- tmap[m$tissue]; m$np <- pmax(suppressWarnings(as.numeric(m$n_pairs)),0,na.rm=FALSE)
# An unmapped tissue silently becomes NA and drops the panel from the bubble grid.
stopifnot(!any(is.na(m$tis)))
ag <- aggregate(np~layer+tis, m, function(x) sum(x,na.rm=TRUE))
ag$layer <- factor(ag$layer, levels=c("metabolome","methylation","proteome","transcriptome"))
ag$tis   <- factor(ag$tis,   levels=c("plasma/serum","blood","adipose","liver","muscle"))
# Panel source data (the Availability statement promises one file per plotted panel; 1b had none, 2026-10-06).
write.csv(data.frame(layer=ag$layer, tissue=ag$tis, total_pairs=ag$np), file.path(SD, "F1b_panel_sizes.csv"), row.names=FALSE)
pb <- ggplot(ag, aes(tis, layer, size=np, color=layer)) +
  geom_point(alpha=0.85) +
  scale_size_area(max_size=9, breaks=c(100,1000,3000), name="panel n") +
  scale_color_manual(values=LAYERCOL, guide="none") +
  scale_x_discrete(labels=c("plasma/serum"="plasma/serum","blood"="blood","adipose"="adipose","liver"="liver","muscle"="muscle"),
                   expand=expansion(add=c(0.9,0.3))) +  # the largest bubble was cut flat by the y axis; total span kept at the default 1.2 so label spacing is unchanged
  scale_y_discrete(labels=c("metabolome"="metabolome","methylation"="methylome","proteome"="proteome","transcriptome"="transcriptome")) +
  labs(x=NULL, y=NULL) +
  theme(axis.text.x=element_text(angle=30, hjust=1), legend.position="right")

# c) score is not a sample-size proxy
# Pearson r read from source data (prep_F1c_data.py), not typed: the typed values were labelled "Spearman" and
# the methylome one was double-rounded (-0.235 -> "-0.24"; correct "-0.23"), found 2026-10-06.
qc <- read.csv(file.path(SD,"F1c_power_corr.csv"), stringsAsFactors=FALSE)
stopifnot(nrow(qc) == 4, all(abs(qc$r_pearson) < 0.3))
qc$layer <- factor(qc$layer, levels=c("proteome","transcriptome","methylome","metabolome")); qc$r <- qc$r_pearson
stopifnot(!anyNA(qc$layer))
pc <- ggplot(qc, aes(layer, r, fill=layer)) +
  geom_col(width=0.66, color="black", linewidth=0.2) +
  geom_hline(yintercept=0, linewidth=0.4) +
  geom_hline(yintercept=-0.3, linetype="dashed", color="grey45") +
  annotate("text", x=2.5, y=-0.335, label="|r| = 0.3 bound", size=2.65, color="grey35") +
  scale_fill_manual(values=c(proteome=PRO,transcriptome=TXN,methylome=MEY,metabolome=MET), guide="none") +
  scale_y_continuous(labels=lab_minus) +
  coord_cartesian(ylim=c(-0.36,0.04)) +
  labs(x=NULL, y="Pearson r\nwith log N") +   # two lines: one line ran up under the panel tag "c"
  theme(axis.text.x=element_text(angle=35, hjust=1))

# d) replication across INDEPENDENT cohorts (CENTRAL x DIRECT-PLUS methylome)
# Values read from the canonical result, not typed: the typed 0.245 printed "0.24" while the result is 0.2453
# ("0.25"), found 2026-10-06. The q < 0.10 row is written by src/methylation/cross_cohort_central_directplus.py.
rp <- data.frame(test=factor(c("genome-wide","q < 0.10","sign\nconcord."), levels=c("genome-wide","q < 0.10","sign\nconcord.")))
ccf <- file.path(RES,"orphan","cross_cohort_central_directplus.tsv")
if (file.exists(ccf)) {
  cc <- read.delim(ccf, stringsAsFactors=FALSE)
  cdp <- cc[cc$pair=="CENTRAL_vs_DIRECTPLUS",]; q10 <- cc$spearman[cc$pair=="CENTRAL_vs_DIRECTPLUS_q10both"]
  stopifnot(nrow(cdp) == 1, length(q10) == 1)
  rp$val <- c(cdp$spearman, q10, cdp$sign_conc_topdecile)
  # Panel source data (1d had none; 2026-10-06).
  write.csv(data.frame(statistic=c("genome-wide Spearman", "Spearman among CpGs with q < 0.10 in both cohorts",
                                   "sign concordance, top decile of change in both"),
                       value=rp$val, n=c(cdp$n_shared, cc$n_shared[cc$pair=="CENTRAL_vs_DIRECTPLUS_q10both"], cdp$n_topboth)),
            file.path(SD, "F1d_cross_cohort.csv"), row.names=FALSE)
} else {
  # Code deposit: results/orphan is not bundled, so read the frozen panel source data instead.
  rp$val <- read.csv(file.path(SD, "F1d_cross_cohort.csv"))$value
}
stopifnot(length(rp$val) == 3, all(is.finite(rp$val)), all(rp$val > 0 & rp$val < 1))
pd <- ggplot(rp, aes(test, val)) +
  # methylome data: methylome orange (MEY), as in panels b, c, e and the panel a key (was transcriptome green)
  geom_col(width=0.62, fill=MEY, color="black", linewidth=0.2) +
  geom_text(aes(label=sprintf("%.2f", val)), vjust=-0.4, size=2.85) +
  coord_cartesian(ylim=c(0,1.04)) +
  labs(x=NULL, y="Spearman /\nconcordance") +   # two lines: one line ran up under the panel tag "d"
  theme(axis.text.x=element_text(angle=25, hjust=1))

# e) within-cohort split-half reproducibility (internal stability; distinct from d's cross-cohort transfer)
sh <- read.csv(file.path(SD,"F1e_split_half.csv")); sh$layer <- factor(sh$layer, levels=c("transcriptome","methylome"))
efill <- c(transcriptome=TXN, methylome=MEY)
# The enrichment label sits ON the bar: its colour is the higher-contrast of black/white against that bar's fill.
sh$lab_col <- contrast_text_col(efill[as.character(sh$layer)])
stopifnot(!anyNA(sh$lab_col))
pe <- ggplot(sh, aes(layer, sp_signed, fill=layer)) +
  geom_col(width=0.6, color="black", linewidth=0.2) +
  geom_errorbar(aes(ymin=sp_signed-sd, ymax=sp_signed+sd), width=0.14, linewidth=0.4) +
  geom_text(aes(label=sprintf("%.2f", sp_signed)), vjust=-1.3, size=2.85) +
  geom_text(aes(label=sprintf("%.1f×", rev_enr), color=lab_col), y=0.06, size=2.85) +
  scale_color_identity() +
  scale_fill_manual(values=efill, guide="none") +
  coord_cartesian(ylim=c(0,0.95)) +
  labs(x=NULL, y="split-half Spearman") +
  theme(axis.text.x=element_text(angle=18, hjust=1))

# f) cross-ancestry generalizability + its limits (directional-only, n=12 underpowered)
an <- read.csv(file.path(SD,"F1f_ancestry.csv")); anr <- an[an$panel=="rho",]
anr$metric <- factor(anr$metric, levels=c("Black cohort vs European","EUR vs EUR (ceiling)"))
# An unmatched key silently became an "NA" bar after the CSV was relabelled (found 2026-10-03): fail closed.
stopifnot(nrow(anr) == 2, !anyNA(anr$metric))
conc <- an$value[an$panel=="concordance"][1]
# p is read from ED2_summary.csv (the statistic Figure S2b prints), not typed; the same-statistic check is that
# both files carry the same concordance.
sm <- read.csv(file.path(SD,"ED2_summary.csv"))
stopifnot(nrow(sm) == 1, is.finite(sm$p), abs(sm$concordance - conc) < 1e-9)
f_note <- function(lab, top_pt)   # one annotation line, its top top_pt below y = 0.44
  ggtext::geom_richtext(data=data.frame(x=1, y=0.44, lab=lab), aes(x=x, y=y, label=lab), inherit.aes=FALSE,
                        size=2.65, vjust=1, fill=NA, label.colour=NA, label.padding=unit(0,"pt"),
                        label.margin=unit(c(top_pt,0,0,0),"pt"))
pf <- ggplot(anr, aes(metric, value, fill=metric)) +
  geom_col(width=0.58, color="black", linewidth=0.2) +
  geom_hline(yintercept=0, linewidth=0.4) +
  geom_text(aes(label=fmt_signed(value, 2, plus=TRUE)), vjust=ifelse(anr$value>=0,-0.5,1.4), size=2.85) +
  scale_fill_manual(values=c("Black cohort vs European"="grey62","EUR vs EUR (ceiling)"=TXN), guide="none") +
  scale_x_discrete(labels=c("Black cohort vs European"="Black cohort\nvs EUR","EUR vs EUR (ceiling)"="EUR vs EUR\n(ceiling)")) +
  scale_y_continuous(labels=lab_minus) +
  coord_cartesian(ylim=c(-0.16,0.46)) +
  # Plain text over the (negative) Black-cohort bar, not a filled box: the white box painted over the
  # plus of "+0.30" in the PDF, so the ceiling printed as "-0.30" (found 2026-10-03). ggtext for the italic P,
  # with no fill, outline or padding so it stays plain text. One layer per line, the second pushed down by a
  # fixed 0.95 x 1.2 x 7.5 pt top margin (the spacing of the plain two-line text it replaced): a single
  # two-line richtext took its line spacing from device font metrics, 9.0 pt in the PDF but 7.2 pt in the PNG.
  f_note(sprintf("directional %.0f%% (%s)", conc*100, fmt_p_md(sm$p, digits=1)), 0) +
  f_note("n = 12 · underpowered", 0.95*1.2*2.65*.pt) +
  labs(x=NULL, y="genome-wide ρ")

layout <- "AAA\nBCD\nEFF"
# free(pa): aligned with the panels below, the schematic used only ~70% of the width and its 7.5 pt text
# spilled out of the boxes (2026-10-05); the taller first row gives its lines ~9 pt spacing.
# free(pe/pf, "label"): their y titles were aligned to wider title columns above, 6-15 mm from their own ticks.
fig <- wrap_plots(a=free(pa), b=pb, c=pc, d=pd, e=free(pe, type="label", side="l"), f=free(pf, type="label", side="l"),
                  design=layout, heights=c(1.5,1,1)) +
  plot_annotation(title="Is molecular reversibility a portable property of the mark, or a property of biological context?",
                  tag_levels="a",
                  theme=theme(plot.title=element_text(size=9, face="italic", color="grey25", hjust=0, margin=margin(b=3)))) &
  theme(plot.tag=element_text(face="bold", size=11, hjust=0, vjust=1),
        plot.tag.position=c(0.01,1.02),
        plot.margin=margin(9,8,7,6,"pt"))
save_figure_ckm(fig, "Figure_1", width_mm=183, height_mm=176, output_dir=".")
cat("done\n")
