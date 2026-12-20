suppressMessages({library(data.table); library(readxl)})
PR <- "../../../data/proteome"; rd <- function(f) fread(f, sep = "\t", quote = "")
oneper <- function(d) { # d: UniProt, z, p
  d <- d[!is.na(UniProt) & !is.na(z) & !is.na(p)]
  d <- d[, .(UniProt = unlist(strsplit(as.character(UniProt), "[|;, ]+"))), by = .(rid = seq_len(nrow(d)), z, p)]
  d <- d[grepl("^[A-Z][A-Z0-9]{5,9}$", UniProt)][order(p)]; d <- d[!duplicated(UniProt)]; d[, q := p.adjust(p, "BH")]; d }
pub <- function(f) { t <- rd(file.path(PR, f)); oneper(data.table(UniProt = t$UniProt, z = t$rev_beta / t$rev_se, p = t$rev_p)) }
x <- suppressMessages(read_excel(file.path(PR, "raw/yousri_tables_s003.xlsx"), "Supplementary_Table1", col_names = FALSE, .name_repair = "minimal"))
cat("Yousri header rows:\n"); print(as.data.frame(x[1:3, 1:18]))
x <- as.data.frame(x[-(1:3), 1:18]); x <- x[!is.na(x[[1]]) & !is.na(suppressWarnings(as.numeric(x[[11]]))), ]; stopifnot(nrow(x) == 1297)
ann <- suppressMessages(read_excel(file.path(PR, "raw/yousri_tables_s003.xlsx"), "Annotation", skip = 1))
yo <- function(c0) oneper(data.table(UniProt = ann$UniProt[match(as.character(x[[1]]), ann$Protein)], z = as.numeric(x[[c0 + 2]]), p = as.numeric(x[[c0 + 3]])))
PAN <- list(bbs = pub("reversal_olink_bbs.tsv"), yousri_2y = yo(12), yousri_12y = yo(9), ms = pub("bariatric_ms_proteome_reversal.tsv"), direct = pub("reversal_somascan_direct.tsv"), step1 = pub("step_semaglutide_proteome_reversal.tsv"))
ax <- rd("../../results/bmi_axis_proteome.tsv"); axall <- ax; ax <- ax[bmi_p < 0.05]
cat("\nproteome reference: rows", nrow(axall), " p<0.05:", nrow(ax), " positive share (p_B):", mean(ax$bmi_beta > 0), "\n")
ch <- function(pa, pb) pa * (1 - pb) + (1 - pa) * pb
res <- list()
for (k in names(PAN)) { t <- PAN[[k]]; s <- t[q < 0.05 & UniProt %in% ax$UniProt]; rb <- ax$bmi_beta[match(s$UniProt, ax$UniProt)]
  pa <- mean(s$z > 0); pb <- mean(ax$bmi_beta > 0)
  inpanel <- ax[UniProt %in% t$UniProt]; pb_panel <- mean(inpanel$bmi_beta > 0); pb_set <- mean(rb > 0)
  res[[k]] <- data.table(set = paste0("plasma, ", k), n = nrow(s), opposite = sum(sign(s$z) != sign(rb)), share_opp = mean(sign(s$z) != sign(rb)), pA = pa, pB_all_ref = pb, chance_code = ch(pa, pb),
    n_ref_in_panel = nrow(inpanel), pB_ref_in_panel = pb_panel, chance_panelref = ch(pa, pb_panel), pB_within_set = pb_set, chance_within_set = ch(pa, pb_set),
    pA_all_measured_with_ref = mean(t[UniProt %in% ax$UniProt]$z > 0)) }
# adipose
g <- rd("../../data/features/bmi_axis_transcriptome.tsv"); g <- g[complete.cases(g)][!duplicated(gene)]; g[, q := p.adjust(bmi_p, "BH")]; gall <- g; g <- g[q < 0.05]
core <- rd("p13_core_genes.tsv"); uni <- fread("p12_universe.txt")$gene
by <- rd("effects/gse199063_adipose__baseline_to_end.tsv"); by <- by[gene %in% uni]; by[, q2 := p.adjust(p, "BH")]; by <- by[q2 < 0.05]
cat("METSIM old table FDR<0.05 genes:", nrow(g), " positive share:", mean(g$bmi_beta > 0), " | core genes", nrow(core), " bypass changed in universe", nrow(by), "\n")
for (lab in c("adipose core genes", "adipose, changed 2 y after bypass")) {
  s <- if (lab == "adipose core genes") data.table(gene = core$gene, sgn = ifelse(core$direction == "up", 1, -1)) else data.table(gene = by$gene, sgn = sign(by$mean_change))
  s <- s[gene %in% g$gene]; rb <- g$bmi_beta[match(s$gene, g$gene)]; pa <- mean(s$sgn > 0); pb <- mean(g$bmi_beta > 0)
  inu <- g[gene %in% uni]; res[[lab]] <- data.table(set = lab, n = nrow(s), opposite = sum(s$sgn != sign(rb)), share_opp = mean(s$sgn != sign(rb)), pA = pa, pB_all_ref = pb, chance_code = ch(pa, pb),
    n_ref_in_panel = nrow(inu), pB_ref_in_panel = mean(inu$bmi_beta > 0), chance_panelref = ch(pa, mean(inu$bmi_beta > 0)), pB_within_set = mean(rb > 0), chance_within_set = ch(pa, mean(rb > 0)), pA_all_measured_with_ref = NA_real_) }
R <- rbindlist(res); options(width = 250); print(R[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 4) else v)]); fwrite(R, "verify_k09rows/out_c13b_chance.tsv", sep = "\t")
# fatty acid genes
gl <- readLines("gene_sets/Reactome_Pathways_2024.gmt", encoding = "UTF-8"); fl <- gl[startsWith(gl, "Fatty Acid Metabolism\t")]; cat("\nGMT lines starting 'Fatty Acid Metabolism<TAB>':", length(fl), "; lines containing 'Fatty Acid Metabolism':", sum(grepl("Fatty Acid Metabolism", gl)), "\n")
fa <- setdiff(strsplit(fl[1], "\t")[[1]][-(1:2)], ""); cf <- core[gene %in% fa]
cat("FA set size", length(fa), "| core FA genes", nrow(cf), "fell", sum(cf$direction == "down"), "rose", sum(cf$direction == "up"), "\n")
fell <- cf[direction == "down" & gene %in% g$gene]; rb <- g$bmi_beta[match(fell$gene, g$gene)]
cat("fell with reference", nrow(fell), ": opposite to BMI (ref beta > 0)", sum(rb > 0), " with BMI (ref beta < 0)", sum(rb < 0), "\n")
cat(" opposite:", fell$gene[rb > 0], "\n with:", fell$gene[rb < 0], "\n rose:", cf[direction == "up"]$gene, " fell without ref:", setdiff(cf[direction == "down"]$gene, fell$gene), "\n")

# ---- panels
ld <- function(p) { e <- fread(sprintf("verify_k09rows/pq/%s.expr.tsv", p)); m <- as.matrix(e[, -1]); rownames(m) <- e$gene; m }
dstat <- function(D) { m <- rowMeans(D); s <- apply(D, 1, sd); ifelse(s > 0, m / s, 0) }
E1 <- ld("gse141221_adipose"); s1 <- fread("panels/gse141221_adipose.samples.tsv", colClasses = "character")
cat("\nGSE141221 samples", nrow(s1), "participants", uniqueN(s1$participant), "; visit x cid:\n"); print(table(s1$visit, s1$cid))
cat("duplicate participant-visit rows:", sum(duplicated(s1[, .(participant, visit)])), "\n")
w <- dcast(s1, participant ~ visit, value.var = "sample", fun.aggregate = function(v) v[1]); nv <- dcast(s1, participant ~ visit, value.var = "sample", fun.aggregate = length)
both <- w[!is.na(baseline) & !is.na(end_wl)]; cat("participants with baseline and end:", nrow(both), "; of these with a weight_stable sample:", sum(!is.na(both$weight_stable)), "; without:", sum(is.na(both$weight_stable)), "\n")
cat("weight_stable samples whose participant lacks baseline or end:", sum(!is.na(w$weight_stable) & (is.na(w$baseline) | is.na(w$end_wl))), "\n")
pf <- fread("effects/gse141221_adipose__baseline_to_end.pairs.tsv", colClasses = "character"); p3 <- fread("effects/gse141221_adipose__baseline_to_end_all3.pairs.tsv", colClasses = "character")
cat("project pairs: full", nrow(pf), "all3", nrow(p3), "| my baseline+end set equals project full set:", setequal(both$participant, pf$participant), "| my three-visit set equals project all3:", setequal(both[!is.na(weight_stable)]$participant, p3$participant), "\n")
cat("pairs agree with samples table (pre is baseline, post is end_wl of same participant):", all(s1$visit[match(pf$pre, s1$sample)] == "baseline" & s1$visit[match(pf$post, s1$sample)] == "end_wl" & s1$participant[match(pf$pre, s1$sample)] == pf$participant & s1$participant[match(pf$post, s1$sample)] == pf$participant), "\n")
D1 <- E1[, both$end_wl] - E1[, both$baseline]; colnames(D1) <- both$participant
three <- both[!is.na(weight_stable)]$participant; rest <- setdiff(both$participant, three)
inp <- rd("p17_input_genes.tsv"); print(table(inp$set))
m <- rowMeans(D1[, rest])
for (s in c("down_after_diet", "up_after_diet", "opposite")) { gs <- inp[set == s & gene %in% rownames(D1)]$gene; want <- if (grepl("up", s)) -1 else 1
  cat(sprintf("independent (n=%d without third visit) %s: genes %d, share with sign %+d during diet %.4f (zeros %d)\n", length(rest), s, length(gs), want, mean(sign(m[gs]) == want), sum(m[gs] == 0))) }
# was the gene set defined only from three-visit participants? check d_gse141221 in p17 input = end->stable d in the 107
D1s <- E1[, w[match(three, participant)]$weight_stable] - E1[, w[match(three, participant)]$end_wl]; dd <- dstat(D1s)
cat("p17 d_gse141221 equals my end->later d over the", length(three), "three-visit participants: max abs diff", max(abs(dd[inp$gene] - inp$d_gse141221)), "\n")
cat("set labels vs signs of d_gse141221/d_gse77962:\n"); print(table(inp$set, paste(sign(inp$d_gse141221), sign(inp$d_gse77962))))
# ---- attrition
E2 <- ld("gse77962_adipose"); s2 <- fread("panels/gse77962_adipose.samples.tsv", colClasses = "character"); w2 <- dcast(s2, participant ~ visit, value.var = "sample", fun.aggregate = function(v) v[1])
b2 <- w2[!is.na(baseline) & !is.na(end_wl)]; D2 <- E2[, b2$end_wl] - E2[, b2$baseline]; colnames(D2) <- b2$participant; three2 <- b2[!is.na(weight_stable)]$participant
cat("\nGSE77962 participants", nrow(w2), "baseline+end", nrow(b2), "three visits", length(three2), "\n")
E3 <- ld("gse199063_adipose"); s3 <- fread("panels/gse199063_adipose.samples.tsv", colClasses = "character"); s3 <- s3[visit %in% c("baseline", "year2")]
cat("GSE199063 dup participant-visit:", sum(duplicated(s3[, .(participant, visit)])), "\n")
w3 <- dcast(s3, participant ~ visit, value.var = "sample", fun.aggregate = function(v) v[1]); b3 <- w3[!is.na(baseline) & !is.na(year2)]; DB <- E3[, b3$year2] - E3[, b3$baseline]
cat("bypass pairs", nrow(b3), "; universe", length(uni), "all in three panels:", all(uni %in% rownames(D1)), all(uni %in% rownames(D2)), all(uni %in% rownames(DB)), "\n")
db <- dstat(DB[uni, ]); rho <- function(D) cor(dstat(D[uni, , drop = FALSE]), db, method = "spearman")
cat(sprintf("GSE141221: full %.4f (n %d); three-visit %.4f (n %d); without third visit %.4f (n %d)\n", rho(D1), ncol(D1), rho(D1[, three]), length(three), rho(D1[, rest]), length(rest)))
cat(sprintf("GSE77962: full %.4f (n %d); three-visit %.4f (n %d); rest n %d\n", rho(D2), ncol(D2), rho(D2[, three2]), length(three2), ncol(D2) - length(three2)))
# sampling noise of the rho difference: random 107/104 splits of the DiOGenes cohort
set.seed(1); dr <- replicate(200, { i <- sample(ncol(D1), length(three)); rho(D1[, i]) - rho(D1[, -i]) })
cat(sprintf("random 107/104 splits: SD of rho(107)-rho(104) = %.4f; observed three-visit minus rest = %.4f; share of |random| >= |observed| = %.3f\n", sd(dr), rho(D1[, three]) - rho(D1[, rest]), mean(abs(dr) >= abs(rho(D1[, three]) - rho(D1[, rest])))))
