source("<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_p12/00_common.R")
res <- readRDS(file.path(OUT, "genes_all.rds")); tn <- readRDS(file.path(OUT, "gencode_types.rds"))
pc <- unique(tn$name[tn$type == "protein_coding"])
coh <- c("GSE84046", "GSE141221", "GSE43471", "GSE77962", "GSE199063")
pairs <- lapply(setNames(coh, coh), function(g) readRDS(file.path(OUT, paste0("pairs_", g, ".rds"))))
# GSE43471: map participant -> GSM (first array per participant x visit; participant 1 (control) not in the diet arms)
dmat <- function(g, variant = "mean", pr = pairs[[g]]) { E <- res[[g]][[variant]]; D <- E[, pr$post] - E[, pr$pre]; colnames(D) <- pr$participant; D }
st <- function(g, variant = "mean", pr = pairs[[g]]) paired_stats(dmat(g, variant, pr))
S <- lapply(setNames(coh, coh), st)

cat("\n== per-cohort: n, genes, FDR<0.05, share up among FDR, LEP / SCD / FASN / ADIPOQ standardized change\n")
for (g in coh) { s <- S[[g]]; mk <- function(x) { i <- match(x, s$gene); if (is.na(i)) "NA" else sprintf("%+.2f(q=%.2g)", s$d[i], s$q[i]) }
  cat(sprintf("%-10s n=%3d genes=%5d fdr05=%5d up_share=%.2f  LEP %s  SCD %s  FASN %s  ADIPOQ %s  SAA1 %s\n", g, s$n[1], nrow(s), sum(s$q < .05), mean(s$d[s$q < .05] > 0), mk("LEP"), mk("SCD"), mk("FASN"), mk("ADIPOQ"), mk("SAA1"))) }

cat("\n== my effects vs claimed effects files (same genes): Spearman of d, sign agreement, claimed n\n")
pn <- c(GSE84046 = "gse84046_adipose", GSE141221 = "gse141221_adipose", GSE43471 = "gse43471_adipose", GSE77962 = "gse77962_adipose", GSE199063 = "gse199063_adipose")
CL <- list()
for (g in coh) { cl <- read.delim(file.path(A04, "effects", paste0(pn[[g]], "__baseline_to_end.tsv")), stringsAsFactors = FALSE); cl$d <- ifelse(cl$sd_change > 0, cl$mean_change / cl$sd_change, 0); CL[[g]] <- cl
  s <- S[[g]]; k <- intersect(s$gene, cl$gene); a <- s$d[match(k, s$gene)]; b <- cl$d[match(k, cl$gene)]
  cat(sprintf("%-10s claimed genes=%5d n=%d shared=%5d rho=%.4f sign_agree=%.4f  claimed fdr05=%d  claimed LEP d=%+.2f SCD d=%+.2f\n", g, nrow(cl), cl$n[1], length(k), cor(a, b, method = "spearman"), mean(sign(a) == sign(b)), sum(cl$q < .05), cl$d[match("LEP", cl$gene)], cl$d[match("SCD", cl$gene)])) }

pm <- function(a, b, genes = NULL) {    # a discovery, b replication stat tables; FDR recomputed inside the gene set
  k <- intersect(a$gene, b$gene); if (!is.null(genes)) k <- intersect(k, genes)
  a <- a[match(k, a$gene), ]; b <- b[match(k, b$gene), ]; qa <- p.adjust(a$p, "BH"); dsc <- qa < .05
  c(n_genes = length(k), rho = cor(a$d, b$d, method = "spearman"), k = sum(dsc), same_sign = mean(sign(a$d[dsc]) == sign(b$d[dsc])),
    same_sig = mean(sign(a$d[dsc]) == sign(b$d[dsc]) & b$p[dsc] < .05))
}
claim <- read.delim(file.path(A04, "p12_replication.tsv"), stringsAsFactors = FALSE)
uni5 <- Reduce(intersect, lapply(S, `[[`, "gene")); cat("\nmy five-cohort universe:", length(uni5), " claimed universe:", length(readLines(file.path(A04, "p12_universe.txt"))) - 1, "\n")
cat("\n== all ordered pairs: mine (pairwise-shared genes) | mine (my 5-cohort universe) | claimed\n")
tab <- NULL
for (a in coh) for (b in coh) if (a != b) {
  m1 <- pm(S[[a]], S[[b]]); m2 <- pm(S[[a]], S[[b]], uni5); cr <- claim[claim$discovery == pn[[a]] & claim$replication == pn[[b]], ]
  tab <- rbind(tab, data.frame(disc = a, rep = b, g_pw = m1[["n_genes"]], rho_pw = m1[["rho"]], k_pw = m1[["k"]], ss_pw = m1[["same_sign"]], sg_pw = m1[["same_sig"]],
                               rho_u5 = m2[["rho"]], k_u5 = m2[["k"]], ss_u5 = m2[["same_sign"]], rho_cl = cr$rho, k_cl = cr$n_disc_fdr05, ss_cl = cr$same_sign, sg_cl = cr$same_sig)) }
print(format(tab, digits = 3), row.names = FALSE)
write.table(tab, file.path(OUT, "verify_pairs_table.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("max |rho_pw - rho_cl|:", max(abs(tab$rho_pw - tab$rho_cl)), " max |ss_pw - ss_cl|:", max(abs(tab$ss_pw - tab$ss_cl)), "\n")
cat("max |rho_u5 - rho_cl|:", max(abs(tab$rho_u5 - tab$rho_cl)), " max |ss_u5 - ss_cl|:", max(abs(tab$ss_u5 - tab$ss_cl)), "\n")

cat("\n== claimed effects files, recomputed pair metrics on the claimed universe (checks p12 arithmetic from the effects files)\n")
cu <- readLines(file.path(A04, "p12_universe.txt"))[-1]
for (pp in list(c("GSE77962", "GSE141221"), c("GSE141221", "GSE199063"), c("GSE199063", "GSE141221"), c("GSE84046", "GSE43471"))) {
  m <- pm(CL[[pp[1]]], CL[[pp[2]]], cu); cr <- claim[claim$discovery == pn[[pp[1]]] & claim$replication == pn[[pp[2]]], ]
  cat(sprintf("%s -> %s: recomputed rho=%.4f k=%d ss=%.4f sg=%.4f | file rho=%.4f k=%d ss=%.4f sg=%.4f\n", pp[1], pp[2], m[["rho"]], m[["k"]], m[["same_sign"]], m[["same_sig"]], cr$rho, cr$n_disc_fdr05, cr$same_sign, cr$same_sig)) }

cat("\n== Q3 sensitivity: GSE199063 handling. rows = variant; cols = rho & same_sign with 141221 as discovery / 77962 as discovery / 199063 as discovery -> 141221\n")
V <- list(strict_mean = st("GSE199063", "mean"), first_top = st("GSE199063", "top_first"), coding_locus = st("GSE199063", "mean_coding"))
base_mean <- function(variant) { E <- res$GSE199063[[variant]]; rowMeans(E[, pairs$GSE199063$pre]) }
bm <- base_mean("mean"); s0 <- V$strict_mean
gsets <- list(all = NULL, protein_coding = pc, pc_top_half_baseline = intersect(pc, names(bm)[bm >= median(bm[names(bm) %in% pc])]),
              pc_top_quarter_baseline = intersect(pc, names(bm)[bm >= quantile(bm[names(bm) %in% pc], .75)]))
rowf <- function(lab, s199, gs) { x <- pm(S$GSE141221, s199, gs); y <- pm(S$GSE77962, s199, gs); z <- pm(s199, S$GSE141221, gs); w <- pm(S$GSE84046, s199, gs)
  cat(sprintf("%-34s genes=%5d | 141221->199063 rho=%.3f ss=%.3f (k=%d) | 77962->199063 rho=%.3f ss=%.3f | 84046->199063 rho=%.3f ss=%.3f | 199063->141221 rho=%.3f ss=%.3f (k=%d)\n",
              lab, x[["n_genes"]], x[["rho"]], x[["same_sign"]], x[["k"]], y[["rho"]], y[["same_sign"]], w[["rho"]], w[["same_sign"]], z[["rho"]], z[["same_sign"]], z[["k"]])) }
for (v in names(V)) rowf(paste0("variant=", v), V[[v]], NULL)
for (gsn in names(gsets)) rowf(paste0("strict_mean, set=", gsn), s0, gsets[[gsn]])
cat("reference: same gene sets, 77962 -> 141221\n")
for (gsn in names(gsets)) { x <- pm(S$GSE77962, S$GSE141221, gsets[[gsn]]); cat(sprintf("  set=%-26s genes=%5d rho=%.3f ss=%.3f k=%d\n", gsn, x[["n_genes"]], x[["rho"]], x[["same_sign"]], x[["k"]])) }

cat("\n== Q3 sensitivity: other cohorts' handling\n")
x <- pm(st("GSE141221", "cpm1"), S$GSE199063); cat(sprintf("141221 with cpm>=1-in-20%% filter, log2(cpm+1) -> 199063: genes=%d rho=%.3f ss=%.3f\n", x[["n_genes"]], x[["rho"]], x[["same_sign"]]))
x <- pm(S$GSE77962, st("GSE141221", "cpm1")); cat(sprintf("77962 -> 141221(cpm1 filter): genes=%d rho=%.3f ss=%.3f\n", x[["n_genes"]], x[["rho"]], x[["same_sign"]]))
x <- pm(S$GSE77962, st("GSE141221", "loose")); cat(sprintf("77962 -> 141221(loose filter mean count>=2): genes=%d rho=%.3f ss=%.3f\n", x[["n_genes"]], x[["rho"]], x[["same_sign"]]))
x <- pm(st("GSE77962", "top"), st("GSE141221", "mean")); cat(sprintf("77962(top-mean probe) -> 141221: genes=%d rho=%.3f ss=%.3f\n", x[["n_genes"]], x[["rho"]], x[["same_sign"]]))
x <- pm(S$GSE141221, st("GSE43471", "mean_started")); y <- pm(S$GSE141221, S$GSE43471); cat(sprintf("141221 -> 43471: floor-at-1 rho=%.3f ss=%.3f | started-log(+16) rho=%.3f ss=%.3f\n", y[["rho"]], y[["same_sign"]], x[["rho"]], x[["same_sign"]]))
s43 <- S$GSE43471; cat("43471 (floor at 1): genes with sd of change == 0:", sum(s43$sd == 0), "of", nrow(s43), "\n")

cat("\n== Q3 biology vs artifact inside GSE199063 and against weight-stable diet phases\n")
m199 <- read.delim(file.path(OUT, "meta_GSE199063.tsv"), stringsAsFactors = FALSE, colClasses = "character"); E <- res$GSE199063$mean
ctl <- m199$gsm[m199$time_point == "Control"]; bl <- pairs$GSE199063$pre; y2 <- pairs$GSE199063$post
tt <- function(A, B) { ma <- rowMeans(A); mb <- rowMeans(B); va <- apply(A, 1, var); vb <- apply(B, 1, var); (ma - mb) / sqrt(va / ncol(A) + vb / ncol(B)) }
lean_vs_obese <- tt(E[, ctl], E[, bl])           # control (non-operated) minus obese baseline, Welch t
y2_vs_ctl <- tt(E[, y2], E[, ctl])
d199 <- setNames(s0$d, s0$gene)
cat(sprintf("within 199063: rho(2y-baseline d, control-baseline t)=%.3f ; rho(2y-baseline d, 2y-control t)=%.3f\n", cor(d199, lean_vs_obese[names(d199)], method = "spearman"), cor(d199, y2_vs_ctl[names(d199)], method = "spearman")))
for (g in c("GSE141221", "GSE77962", "GSE84046", "GSE43471")) { s <- S[[g]]; k <- intersect(s$gene, names(d199)); dd <- s$d[match(k, s$gene)]
  cat(sprintf("%-10s d vs 199063: rho with 2y-baseline=%.3f ; with control-minus-baseline=%.3f ; with 2y-minus-control=%.3f\n", g, cor(dd, d199[k], method = "spearman"), cor(dd, lean_vs_obese[k], method = "spearman"), cor(dd, y2_vs_ctl[k], method = "spearman"))) }
# weight-stable phase of the diet cohorts
m77 <- read.delim(file.path(OUT, "meta_GSE77962.tsv"), stringsAsFactors = FALSE, colClasses = "character", check.names = FALSE)
a <- m77[m77[["time point"]] == "at study start", ]; b <- m77[m77[["time point"]] == "after weight stable period", ]; e <- m77[m77[["time point"]] == "after weight loss period", ]
ids <- Reduce(intersect, list(a$subject_id, b$subject_id, e$subject_id))
p_bs <- data.frame(participant = ids, pre = a$gsm[match(ids, a$subject_id)], post = b$gsm[match(ids, b$subject_id)])
p_be <- data.frame(participant = ids, pre = a$gsm[match(ids, a$subject_id)], post = e$gsm[match(ids, e$subject_id)])
s77s <- st("GSE77962", "mean", p_bs); s77e <- st("GSE77962", "mean", p_be); cat("77962 all-3 participants:", length(ids), "\n")
u <- readRDS(file.path(OUT, "meta141221_cols.rds")); a <- u[u$cid == "CID1", ]; b <- u[u$cid == "CID3", ]; e <- u[u$cid == "CID2", ]
ids <- Reduce(intersect, list(a$individual, b$individual, e$individual))
q_bs <- data.frame(participant = ids, pre = a$col[match(ids, a$individual)], post = b$col[match(ids, b$individual)])
q_be <- data.frame(participant = ids, pre = a$col[match(ids, a$individual)], post = e$col[match(ids, e$individual)])
s141s <- st("GSE141221", "mean", q_bs); s141e <- st("GSE141221", "mean", q_be); cat("141221 all-3 participants:", length(ids), "\n")
f <- function(lab, a, b) { x <- pm(a, b); cat(sprintf("%-52s genes=%5d rho=%.3f k=%5d ss=%.3f sg=%.3f\n", lab, x[["n_genes"]], x[["rho"]], x[["k"]], x[["same_sign"]], x[["same_sig"]])) }
f("141221 baseline->END (all3)   -> 199063 2y", s141e, s0); f("141221 baseline->STABLE (all3) -> 199063 2y", s141s, s0)
f("77962  baseline->END (all3)   -> 199063 2y", s77e, s0);  f("77962  baseline->STABLE (all3) -> 199063 2y", s77s, s0)
f("77962 baseline->STABLE -> 141221 baseline->STABLE", s77s, s141s); f("77962 baseline->END -> 141221 baseline->END (all3)", s77e, s141e)
f("77962 baseline->END -> 141221 baseline->STABLE", s77e, s141s)
E5 <- res$GSE199063$mean; y5 <- m199[m199$time_point == "5_year", ]; b0 <- m199[m199$time_point == "Baseline", ]; i5 <- intersect(y5$subject_id, b0$subject_id)
s5 <- st("GSE199063", "mean", data.frame(participant = i5, pre = b0$gsm[match(i5, b0$subject_id)], post = y5$gsm[match(i5, y5$subject_id)]))
f("199063 2y -> 199063 5y (same people, overlapping)", s0, s5); f("141221 baseline->STABLE -> 199063 5y", s141s, s5)

cat("\n== Q3: is 199063's change a global intensity/batch shift? per-sample medians and mean paired shift\n")
md <- apply(res$GSE199063$mean, 2, median); cat("median gene-level log2: baseline", mean(md[bl]), " 2y", mean(md[y2]), " control", mean(md[ctl]), "\n")
cat("share of genes with positive change in 199063:", mean(s0$d > 0), "; among FDR<0.05:", mean(s0$d[s0$q < .05] > 0), "; FDR<0.05 n:", sum(s0$q < .05), "of", nrow(s0), "\n")
bmq <- cut(rank(bm[s0$gene]) / nrow(s0), seq(0, 1, .2)); cat("199063 mean d by baseline-intensity quintile:", round(tapply(s0$d, bmq, mean), 3), "\n")
cat("199063 share FDR<0.05 by baseline-intensity quintile:", round(tapply(s0$q < .05, bmq, mean), 3), "\n")
s1 <- S$GSE141221; bm1 <- rowMeans(res$GSE141221$mean[, pairs$GSE141221$pre]); q1 <- cut(rank(bm1[s1$gene]) / nrow(s1), seq(0, 1, .2))
cat("141221 mean d by baseline-expression quintile:", round(tapply(s1$d, q1, mean), 3), " share d>0:", mean(s1$d > 0), "\n")
saveRDS(S, file.path(OUT, "stats_mine.rds"))
