library(data.table); options(width=220)
W <- "<PROJECT>"; R1 <- file.path(W,"signature-pivot/revision_R1"); D <- file.path(R1,"06_atlas/site/data"); F <- file.path(W,"signature-pivot/data/features"); RAW <- file.path(F,"raw")
a <- fread(text=readLines(gzfile(file.path(D,"gene_annotations.tsv.gz"))), sep="\t", quote="", na.strings=NULL, colClasses="character")
lo <- fread(file.path(F,"loeuf.tsv"), sep="\t", colClasses=list(character="gene"), na.strings=NULL); ta <- fread(file.path(F,"tissue_tau.tsv"), sep="\t", colClasses=list(character="gene"), na.strings=NULL); dg <- fread(file.path(F,"druggability.tsv"), sep="\t", na.strings=NULL, colClasses=list(character="gene"))
g <- fread(text=readLines(gzfile(file.path(RAW,"gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz"))), sep="\t", na.strings=c("","NA")); g[, G:=toupper(gene)]
dupG <- g[G %in% g[duplicated(G)]$G]; m <- merge(lo, g[!G %in% dupG$G, .(gene=G, oe_lof_upper)], by="gene")
cat("LOEUF: lo genes", nrow(lo), " matched to non-duplicated gnomAD genes", nrow(m), " equal", sum(m$loeuf==m$oe_lof_upper, na.rm=TRUE), " bothNA", sum(is.na(m$loeuf)&is.na(m$oe_lof_upper)), " differ", sum(m$loeuf!=m$oe_lof_upper | xor(is.na(m$loeuf),is.na(m$oe_lof_upper)), na.rm=TRUE), "\n")
dd <- merge(lo, dupG[, .(gene=G, oe_lof_upper, transcript)], by="gene"); cat(" duplicated gnomAD symbols:", uniqueN(dupG$G), " lo value equals one of the rows in:", dd[, any(loeuf==oe_lof_upper, na.rm=TRUE) | all(is.na(oe_lof_upper)), by=gene][, sum(V1)], " equals FIRST row:", dd[, isTRUE(loeuf[1]==oe_lof_upper[1]) | (is.na(loeuf[1])&is.na(oe_lof_upper[1])), by=gene][, sum(V1)], "\n")
x <- fread(file.path(RAW,"gtex_median_tpm.gct"), skip=2, sep="\t"); T <- as.matrix(x[, -(1:2)]); gn <- toupper(x$Description)
tauf <- function(M) { mx <- apply(M,1,max); ifelse(mx>0, rowSums(1-M/mx)/(ncol(M)-1), NA) }
V <- list(log2p1=tauf(log2(T+1)), raw=tauf(T), log10p1=tauf(log10(T+1)), ln1=tauf(log1p(T)))
tn <- ta[!is.na(tau)]; first <- !duplicated(gn); cat("tau rows with value", nrow(tn), "\n")
for (k in names(V)) { tt <- data.table(gene=gn[first], t=V[[k]][first]); mm <- merge(tn, tt, by="gene"); cat(sprintf("  %-8s first-occurrence: within 5e-5: %d of %d ; max diff %.4f\n", k, sum(abs(mm$tau-mm$t)<=5.0001e-5, na.rm=TRUE), nrow(mm), max(abs(mm$tau-mm$t), na.rm=TRUE))) }
# is it a duplicate-symbol effect only? restrict to unique symbols
uq <- !(gn %in% gn[duplicated(gn)]); tt <- data.table(gene=gn[uq], t=V$log2p1[uq], mx=apply(T[uq,],1,max)); mm <- merge(tn, tt, by="gene"); mm[, ok:=abs(tau-t)<=5.0001e-5]
cat("unique symbols only: ok", sum(mm$ok), "of", nrow(mm), "\n"); print(mm[, .N, by=.(ok, category)][order(category, ok)]); print(head(mm[ok==FALSE][order(-abs(tau-t))], 6)); print(summary(mm[ok==FALSE]$mx)); print(summary(mm[ok==TRUE]$mx))
for (gname in c("SCD","LEP","PCSK9","FASN")) cat(gname, "tau file", ta[gene==gname]$tau, " mine log2p1", round(V$log2p1[gn==gname],4), " raw", round(V$raw[gn==gname],4), "\n")
# druggable: DGIdb entries under prefixed ids that HGNC resolves to an approved symbol shown blank on the site
hg <- fread(file.path(W,"data/annotation/hgnc_2026-12-11/hgnc_complete_set.txt"), sep="\t", quote="", colClasses="character")[status=="Approved"]
up <- hg[uniprot_ids!="", .(u=unlist(strsplit(uniprot_ids,"|",fixed=TRUE))), by=symbol]; pre <- dg[grepl(":", gene)]; pre[, c("ns","idv"):=tstrsplit(gene, ":", fixed=TRUE, keep=1:2)]; print(pre[, .N, by=.(ns, druggable)])
pre[ns=="UNIPROT", sym:=up$symbol[match(idv, up$u)]]; pre[ns=="NCBIGENE", sym:=hg$symbol[match(idv, hg$entrez_id)]]; pre[ns=="ENSEMBL", sym:=hg$symbol[match(idv, hg$ensembl_gene_id)]]
pre[, S:=toupper(sym)]; r <- pre[!is.na(S)]; cat("prefixed DGIdb entries resolvable by HGNC:", nrow(r), "of", nrow(pre), "; unique symbols", uniqueN(r$S), "\n")
r <- merge(r[, .(dg_flag=max(druggable)), by=S], a[, .(S=gene, site=druggable_dgidb)], by="S", all.x=TRUE); print(table(dgidb_flag=r$dg_flag, site=ifelse(is.na(r$site),"absent from site",ifelse(r$site=="","blank",r$site))))
print(head(r[dg_flag==1 & site==""], 12))
