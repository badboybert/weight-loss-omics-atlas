library(data.table); options(width=220); set.seed(11)
W <- "<PROJECT>"; R1 <- file.path(W,"signature-pivot/revision_R1"); D <- file.path(R1,"06_atlas/site/data"); F <- file.path(W,"signature-pivot/data/features"); RAW <- file.path(F,"raw")
a <- fread(text=readLines(gzfile(file.path(D,"gene_annotations.tsv.gz"))), sep="\t", quote="", na.strings=NULL, colClasses="character")
fc <- fread(file.path(R1,"04_analysis/functional_class_rebuilt.tsv"), sep="\t", na.strings=NULL, colClasses=list(character="gene")); dg <- fread(file.path(F,"druggability.tsv"), sep="\t", na.strings=NULL, colClasses=list(character="gene"))
lo <- fread(file.path(F,"loeuf.tsv"), sep="\t", colClasses=list(character="gene"), na.strings=NULL); ta <- fread(file.path(F,"tissue_tau.tsv"), sep="\t", colClasses=list(character="gene"), na.strings=NULL)
hg <- fread(file.path(W,"data/annotation/hgnc_2026-12-11/hgnc_complete_set.txt"), sep="\t", quote="", colClasses="character"); SYM <- toupper(hg[status=="Approved"]$symbol)
ta1 <- ta[!is.na(tau)][!duplicated(gene)]; mine <- unique(c(fc$gene, lo$gene, intersect(dg$gene, SYM), intersect(ta1$gene, SYM)))
cat("universe: mine", length(mine), "site", nrow(a), " in mine not site:", head(setdiff(mine, a$gene),15), " | in site not mine:", head(setdiff(a$gene, mine),15), "\n")
cat("loeuf NA rows:", sum(is.na(lo$loeuf)), " tau NA rows:", sum(is.na(ta$tau)), " ta dup genes with tau:", sum(duplicated(ta[!is.na(tau)]$gene)), "\n")
cat("site genes not approved (case-insens):", sum(!a$gene %in% SYM), " by source: fc", sum(!a$gene %in% SYM & a$gene %in% fc$gene), " loeuf", sum(!a$gene %in% SYM & a$gene %in% lo$gene), " ; these with druggable non-blank:", sum(!a$gene %in% SYM & a$druggable_dgidb!=""), " with tau:", sum(!a$gene %in% SYM & a$tissue_specificity_tau_gtex!=""), "\n")
nd <- dg[!gene %in% SYM]; cat("dg genes not approved:", nrow(nd), " druggable among them:", sum(nd$druggable), " accession-like:", sum(grepl("^[A-Z][0-9][A-Z0-9]{3}[0-9]$|^A0A", nd$gene)), " sample:", head(sample(nd$gene), 25), "\n")
cat("dg approved:", sum(dg$gene %in% SYM), " druggable:", sum(dg[gene %in% SYM]$druggable), "\n")
# DGIdb raw
it <- fread(file.path(RAW,"interactions.tsv"), sep="\t", quote="", na.strings=NULL); ct <- fread(file.path(RAW,"categories.tsv"), sep="\t", quote="", na.strings=NULL)
cat("interactions rows", nrow(it), "genes", uniqueN(toupper(it$gene_name)), " categories rows", nrow(ct), "genes", uniqueN(toupper(ct$name)), " versions:", head(unique(it$interaction_source_db_version),6), "\n")
ig <- unique(toupper(it$gene_name)); cg <- unique(toupper(ct$name)); iga <- unique(toupper(it[approved %in% c("TRUE","True","true")]$gene_name))
nI <- it[, .(nd=uniqueN(drug_name), nr=.N), by=.(gene=toupper(gene_name))]; dg <- merge(dg, nI, by="gene", all.x=TRUE); dg[is.na(nd), `:=`(nd=0L, nr=0L)]
cat("dg: n_drug_interactions == distinct drugs:", mean(dg$n_drug_interactions==dg$nd), " == rows:", mean(dg$n_drug_interactions==dg$nr), "\n")
dg[, `:=`(inI=gene %in% ig, inC=gene %in% cg, inIA=gene %in% iga)]; print(dg[, .N, by=.(drug_tier, druggable, inI, inIA, inC)][order(drug_tier, -N)])
cat("site blank druggable but gene in DGIdb interactions:", sum(a$druggable_dgidb=="" & a$gene %in% ig), " in categories:", sum(a$druggable_dgidb=="" & a$gene %in% cg), " ; site 'no' but in interactions:", sum(a$druggable_dgidb=="no" & a$gene %in% ig), " in categories:", sum(a$druggable_dgidb=="no" & a$gene %in% cg), "\n")
print(head(a[druggable_dgidb=="" & gene %in% ig & gene %in% SYM], 8))
# gnomAD
g <- fread(text=readLines(gzfile(file.path(RAW,"gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz"))), sep="\t", na.strings=c("","NA")); cat("gnomad rows", nrow(g), "dup genes", sum(duplicated(g$gene)), "\n")
m <- merge(lo, g[, .(gene, oe_lof_upper, pLI)], by="gene"); cat("loeuf vs oe_lof_upper: matched", nrow(m), "of", nrow(lo), " equal:", sum(m$loeuf==m$oe_lof_upper, na.rm=TRUE), " both NA:", sum(is.na(m$loeuf)&is.na(m$oe_lof_upper)), " differ:", sum(m$loeuf!=m$oe_lof_upper, na.rm=TRUE), "\n")
# GTEx tau
x <- fread(file.path(RAW,"gtex_median_tpm.gct"), skip=2, sep="\t"); cat("gct genes", nrow(x), "tissues", ncol(x)-2, "\n"); M <- log2(as.matrix(x[, -(1:2)])+1); mx <- apply(M,1,max); tau <- ifelse(mx>0, rowSums(1-M/mx)/(ncol(M)-1), NA)
tt <- data.table(gene=toupper(x$Description), tau=tau)[!duplicated(gene)]; mm <- merge(ta[!is.na(tau)], tt, by="gene"); cat("tau: matched", nrow(mm), "of", sum(!is.na(ta$tau)), " |diff|<=5e-5:", sum(abs(mm$tau.x-mm$tau.y)<=5.0001e-5, na.rm=TRUE), " max diff", max(abs(mm$tau.x-mm$tau.y), na.rm=TRUE), "\n")
tt2 <- data.table(gene=toupper(x$Description), tau=tau); d2 <- tt2[gene %in% tt2[duplicated(gene)]$gene]; cat("gct duplicated symbols:", uniqueN(d2$gene), " of which in site with tau:", sum(unique(d2$gene) %in% a[tissue_specificity_tau_gtex!=""]$gene), "\n")
# UniProt class rebuild
u <- fread(text=readLines(gzfile(file.path(RAW,"uniprot_human.tsv.gz"))), sep="\t", quote="", na.strings=NULL, colClasses="character"); setnames(u, c("gene","kw","go","loc")); cat("uniprot rows", nrow(u), " blank gene", sum(u$gene==""), "\n"); u <- u[gene!=""][, gene:=toupper(gene)]
G <- u[, .(kw=paste(kw,collapse=";"), go=paste(go,collapse="; "), loc=paste(loc,collapse=" ")), by=gene]; has <- function(k, s) sapply(strsplit(s,";",fixed=TRUE), function(v) any(v %in% k))
G[, `:=`(is_secreted=as.integer(has("Secreted",kw)|grepl("secreted",loc,ignore.case=TRUE)), is_membrane=as.integer(has("Membrane",kw)|grepl("membrane",loc,ignore.case=TRUE)), is_enzyme=as.integer(has(c("Oxidoreductase","Transferase","Hydrolase","Lyase","Isomerase","Ligase","Translocase"),kw)),
  is_tf=as.integer((has("DNA-binding",kw)&has(c("Transcription","Transcription regulation"),kw))|grepl("DNA-binding transcription factor activity",go,fixed=TRUE)), is_kinase=as.integer(has("Kinase",kw)))]
mf <- merge(fc, G, by="gene", suffixes=c("",".r")); cat("class rebuild: genes", nrow(G), "vs fc", nrow(fc), " matched", nrow(mf), " rows identical on all five:", sum(mf$is_secreted==mf$is_secreted.r & mf$is_membrane==mf$is_membrane.r & mf$is_enzyme==mf$is_enzyme.r & mf$is_tf==mf$is_tf.r & mf$is_kinase==mf$is_kinase.r), "\n")
cat("site class non-blank:", sum(a$protein_class_uniprot!=""), " fc any class:", sum(rowSums(fc[,2:6])>0), "\n")
