suppressMessages({library(data.table); library(readxl)})
PR <- "../../../data/proteome"
cat("===== ITEM 2\n")
ref <- fread("metsim_bmi_reference.tsv", sep = "\t", quote = "", na.strings = "")
my <- fread("verify_k18rerun/my_metsim.tsv", sep = "\t", quote = "", na.strings = "")
g <- my[gene != "---"]; g[, q := p.adjust(bmi_p, "BH")]; gs <- g[q < 0.05]; cat("ref genes FDR<.05:", nrow(gs), "of", nrow(g), "\n")
core <- fread("p13_core_genes.tsv"); cat("core genes:", nrow(core), "dups:", sum(duplicated(core$gene)), "directions:"); print(table(core$direction))
cs <- core[gene %in% gs$gene]; sg <- ifelse(cs$direction == "up", 1, -1); rb <- sign(gs$bmi_beta[match(cs$gene, gs$gene)])
cat("CORE: with ref", nrow(cs), "opposite", sum(sg != rb), "share", mean(sg != rb), " binom p", binom.test(sum(sg != rb), nrow(cs))$p.value, "\n")
# check core direction against sign of the d columns
dc <- grep("^d_gse", names(core), value = TRUE); cat("core direction consistent with sign of mean of diet d cols:", mean((rowMeans(core[, ..dc]) > 0) == (core$direction == "up")), "\n")
gm <- readLines("gene_sets/Reactome_Pathways_2024.gmt", encoding = "UTF-8"); fl <- gm[startsWith(gm, "Fatty Acid Metabolism\t")]; cat("FA lines:", length(fl), "\n")
fa <- strsplit(fl[1], "\t")[[1]][-(1:2)]; fa <- fa[fa != ""]; cat("FA set size:", length(unique(fa)), "\n")
f <- cs$gene %in% fa; cat("FA: with ref", sum(f), "opposite", sum((sg != rb)[f]), " binom p", binom.test(sum((sg != rb)[f]), sum(f))$p.value, "\n"); print(data.table(gene = cs$gene, dir = cs$direction, bmi = rb)[f])
by <- fread("effects/gse199063_adipose__baseline_to_end.tsv"); uni <- fread("p12_universe.txt")$gene
cat("bypass rows:", nrow(by), "dup genes:", sum(duplicated(by$gene)), "universe:", length(uni), "dup:", sum(duplicated(uni)), "\n")
by <- by[gene %in% uni]; cat("in universe:", nrow(by), " NA p:", sum(is.na(by$p)), "\n"); by[, qq := p.adjust(p, "BH")]; bs <- by[qq < 0.05]
cat("bypass changed FDR<.05:", nrow(bs), " zero mean_change:", sum(bs$mean_change == 0), "\n")
bs <- bs[gene %in% gs$gene]; rb2 <- sign(gs$bmi_beta[match(bs$gene, gs$gene)]); o <- sign(bs$mean_change) != rb2
cat("BYPASS: with ref", nrow(bs), "opposite", sum(o), "share", mean(o), "\n")
cat("  using the file's own q column instead:", {b2 <- fread("effects/gse199063_adipose__baseline_to_end.tsv")[gene %in% uni & q < 0.05 & gene %in% gs$gene]; nrow(b2)}, "\n")
# plasma rows too
ax <- fread("../../results/bmi_axis_proteome.tsv"); cat("axis rows", nrow(ax), "dup UniProt", sum(duplicated(ax$UniProt)), "\n"); ax <- ax[bmi_p < 0.05]

cat("===== ITEM 3\n")
bh <- function(p) p.adjust(p, "BH")
one_per <- function(df, lab) {
  df <- df[!is.na(UniProt) & !is.na(z) & !is.na(p)]; df[, row := .I]
  multi <- grepl("[|;, ]", df$UniProt)
  e <- df[, .(acc = unlist(strsplit(UniProt, "[|;, ]+"))), by = .(row, UniProt, gene, z, p)]
  e <- e[grepl("^[A-Z][A-Z0-9]{5,9}$", acc)]
  nd <- e[, .N, by = acc][N > 1]
  # among duplicated accessions: does the choice differ between first-listed and smallest-p?  is the first one a multi-accession row?
  ed <- e[acc %in% nd$acc]; first <- ed[, .SD[1], by = acc]; minp <- ed[order(p), .SD[1], by = acc]; mm <- merge(first, minp, by = "acc")
  cat(sprintf("[%s] rows %d, rows naming several accessions %d, exploded %d, accessions with >1 assay %d; first-listed != smallest-p for %d (sign of z differs in %d); first-listed is a multi-accession row for %d; file sorted by p: %s\n",
      lab, nrow(df), sum(multi), nrow(e), nrow(nd), sum(mm$row.x != mm$row.y), sum(sign(mm$z.x) != sign(mm$z.y)), sum(grepl("[|;, ]", first$UniProt)), !is.unsorted(df$p)))
  o <- e[!duplicated(acc)]; o[, q := bh(p)]
  cat(sprintf("   proteins %d  changed %d (up %d, down %d); distinct assays behind them %d\n", nrow(o), sum(o$q < .05), sum(o$q < .05 & o$z > 0), sum(o$q < .05 & o$z < 0), uniqueN(o$row)))
  o2 <- e[order(p)][!duplicated(acc)]; o2[, q := bh(p)]; cat(sprintf("   (smallest-p rule would give changed %d)\n", sum(o2$q < .05)))
  o }
x <- as.data.table(read_excel(file.path(PR, "raw/yousri_tables_s003.xlsx"), sheet = "Supplementary_Table1", col_names = FALSE, col_types = "text", .name_repair = "minimal")[, 1:18])
setnames(x, paste0("c", 0:17)); print(x[1:4]); x <- x[-(1:3)]
x <- x[!is.na(c0) & !is.na(suppressWarnings(as.numeric(c10)))]; cat("yousri rows:", nrow(x), "dup names:", sum(duplicated(x$c0)), "\n")
ann <- as.data.table(read_excel(file.path(PR, "raw/yousri_tables_s003.xlsx"), sheet = "Annotation", skip = 1)); cat("ann rows", nrow(ann), "dup Protein", sum(duplicated(ann$Protein)), " not matched:", sum(!x$c0 %in% ann$Protein), "\n")
# is the source order related to the effect?
for (cc in c(9, 12)) { zc <- as.numeric(x[[paste0("c", cc + 1)]]); pc <- as.numeric(x[[paste0("c", cc + 2)]]); cat("col", cc, ": spearman(row order, p) =", cor(seq_along(pc), pc, method = "spearman", use = "c"), " (row order, |z|) =", cor(seq_along(zc), abs(zc), method = "spearman", use = "c"), " alphabetical by name:", !is.unsorted(x$c0), "\n") }
yo <- function(cc, lab) one_per(data.table(UniProt = ann$UniProt[match(x$c0, ann$Protein)], gene = ann$EntrezGeneSymbol[match(x$c0, ann$Protein)], z = as.numeric(x[[paste0("c", cc + 1)]]), p = as.numeric(x[[paste0("c", cc + 2)]])), lab)
y2 <- yo(12, "yousri_2y"); y12 <- yo(9, "yousri_12y")
pub <- function(f) { t <- fread(file.path(PR, f)); t[, z := rev_beta / rev_se]; one_per(t[, .(UniProt, gene, z, p = rev_p)], f) }
bbs <- pub("reversal_olink_bbs.tsv"); ms <- pub("bariatric_ms_proteome_reversal.tsv"); di <- pub("reversal_somascan_direct.tsv"); st <- pub("step_semaglutide_proteome_reversal.tsv")
pair <- function(a, b, lab) { sh <- intersect(a$acc, b$acc); A <- a[match(sh, acc)]; B <- b[match(sh, acc)]; d <- A$q < .05
  cat(sprintf("%s: shared %d rho %.6f k %d same_sign %.6f same_sign_p05 %.6f\n", lab, length(sh), cor(A$z, B$z, method = "spearman"), sum(d), mean((sign(A$z) == sign(B$z))[d]), mean((sign(A$z) == sign(B$z) & B$p < .05)[d]))) }
pair(bbs, y2, "bbs->yousri_2y"); pair(y2, bbs, "yousri_2y->bbs")
for (nm in c("bbs", "y2", "y12", "ms", "di", "st")) { t <- get(nm); s <- t[q < .05 & acc %in% ax$UniProt]; o <- sign(s$z) != sign(ax$bmi_beta[match(s$acc, ax$UniProt)]); cat("P15 plasma", nm, ":", sum(o), "of", nrow(s), "\n") }

cat("===== ITEM 4\n")
G <- list(adipose_diet_4 = c("adipose_table__baseline_to_end", "gse141221_adipose_table__baseline_to_end", "gse43471_adipose_table__baseline_to_end", "gse77962_adipose_diet_table__baseline_to_end"),
          blood_methylome_3 = c("directplus__baseline_to_post", "central_emtab8956__baseline_to_post", "drift2__baseline_to_post"))
for (lab in names(G)) {
  T <- lapply(G[[lab]], function(f) fread(file.path("verify_k18rerun", paste0(f, ".tsv")), select = c("feature", "effect", "p", "d"), na.strings = c("", "NA", "nan", "NaN")))
  for (i in seq_along(T)) cat(sprintf("  %s: rows %d dup features %d NA feature %d; d non-finite %d; d==0 %d; sign(d)!=sign(effect) %d; effect==0 %d\n", G[[lab]][i], nrow(T[[i]]), sum(duplicated(T[[i]]$feature)), sum(is.na(T[[i]]$feature)), sum(!is.finite(T[[i]]$d)), sum(T[[i]]$d == 0, na.rm = TRUE), sum(sign(T[[i]]$d) != sign(T[[i]]$effect), na.rm = TRUE), sum(T[[i]]$effect == 0, na.rm = TRUE)))
  sh <- Reduce(intersect, lapply(T, `[[`, "feature")); cat("  shared features:", length(sh), "\n")
  D <- sapply(T, function(t) t$d[match(sh, t$feature)]); okr <- rowSums(!is.finite(D)) == 0; D <- D[okr, , drop = FALSE]
  s <- sign(D); pk <- colMeans(s > 0); zk <- colMeans(s == 0); obs <- mean(rowSums(s > 0) == ncol(s) | rowSums(s < 0) == ncol(s))
  cat(sprintf("  %s: features %d; p_k %s; observed %.6f (up %.6f, down %.6f); prod(p)+prod(1-p) %.6f; with zeros handled %.6f\n", lab, nrow(D), paste(sprintf("%.4f", pk), collapse = ", "), obs, mean(rowSums(s > 0) == ncol(s)), mean(rowSums(s < 0) == ncol(s)), prod(pk) + prod(1 - pk), prod(pk) + prod(1 - pk - zk)))
  E <- sapply(T, function(t) t$effect[match(sh, t$feature)])[okr, , drop = FALSE]; se <- sign(E); cat(sprintf("  same using sign(effect): observed %.6f\n", mean(rowSums(se > 0) == ncol(se) | rowSums(se < 0) == ncol(se))))
  Dm <- sweep(D, 2, apply(D, 2, median)); sm <- sign(Dm); pm <- colMeans(sm > 0); cat(sprintf("  median removed: observed %.6f chance %.6f\n", mean(rowSums(sm > 0) == ncol(sm) | rowSums(sm < 0) == ncol(sm)), prod(pm) + prod(1 - pm - colMeans(sm == 0))))
  # P5 definition: sign(d) == sign(mean d) for all
  pooled <- rowMeans(D); cons <- rowMeans(s == sign(pooled)); cat(sprintf("  P5-style share (cons==1) %.10f\n", mean(cons == 1)))
}
print(fread("p5_groups.tsv")[, 1:5])
