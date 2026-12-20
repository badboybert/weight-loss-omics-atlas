library(data.table); library(jsonlite); options(width=220)
W <- "<PROJECT>"; R1 <- file.path(W,"signature-pivot/revision_R1"); D <- file.path(R1,"06_atlas/site/data"); F <- file.path(W,"signature-pivot/data/features")
a <- fread(text=readLines(gzfile(file.path(D,"gene_annotations.tsv.gz"))), sep="\t", quote="", na.strings=NULL, colClasses="character"); dg <- fread(file.path(F,"druggability.tsv"), sep="\t", na.strings=NULL, colClasses=list(character="gene"))
hg <- fread(file.path(W,"data/annotation/hgnc_2026-12-11/hgnc_complete_set.txt"), sep="\t", quote="", colClasses="character")[status=="Approved"]; SYM <- toupper(hg$symbol)
up <- hg[uniprot_ids!="", .(u=unlist(strsplit(uniprot_ids,"|",fixed=TRUE))), by=symbol]; pre <- dg[grepl(":", gene)]; pre[, c("ns","idv"):=tstrsplit(gene, ":", fixed=TRUE, keep=1:2)]
pre[ns=="UNIPROT", sym:=up$symbol[match(idv, up$u)]]; pre[ns=="NCBIGENE", sym:=hg$symbol[match(idv, hg$entrez_id)]]; pre[ns=="ENSEMBL", sym:=hg$symbol[match(idv, hg$ensembl_gene_id)]]; pre[, S:=toupper(sym)]
r <- merge(pre[!is.na(S)], a[, .(S=gene, site=druggable_dgidb)], by="S"); print(head(r[druggable==1 & site=="no", .(S, dgidb_entry=gene, drug_tier, n_drug_interactions, site)], 6)); print(head(r[druggable==1 & site=="", .(S, dgidb_entry=gene, drug_tier, site)], 4)); print(r[S %in% c("HCRTR1","SCD","LEP","PCSK9","FASN"), .(S, gene, druggable, site)])
cat("distinct genes: flag1 under prefixed id & site 'no':", uniqueN(r[druggable==1 & site=="no"]$S), " & site blank:", uniqueN(r[druggable==1 & site==""]$S), "\n")
# old-symbol keys
na <- a[!gene %in% SYM]; prev <- hg[prev_symbol!="", .(p=toupper(unlist(strsplit(prev_symbol,"|",fixed=TRUE)))), by=symbol]; prev <- prev[!p %in% prev[duplicated(p)]$p]
na[, cur:=toupper(prev$symbol[match(gene, prev$p)])]; x <- merge(na[!is.na(cur)], a, by.x="cur", by.y="gene", all.x=TRUE, suffixes=c(".old",".cur"))
cat("non-approved annotation keys:", nrow(na), " that are a unique previous symbol of an approved gene:", sum(!is.na(na$cur)), " ; current symbol has its own row:", sum(!is.na(x$loeuf_gnomad.cur)), " ; LOEUF present under old name but blank/absent under current:", sum(x$loeuf_gnomad.old!="" & (is.na(x$loeuf_gnomad.cur) | x$loeuf_gnomad.cur=="")), "\n"); print(head(x[loeuf_gnomad.old!="" & (is.na(loeuf_gnomad.cur) | loeuf_gnomad.cur==""), .(old=gene, cur, loeuf_gnomad.old, loeuf_gnomad.cur, protein_class_uniprot.cur, druggable_dgidb.cur)], 6))
cat("approved genes with loeuf blank:", sum(a$gene %in% SYM & a$loeuf_gnomad==""), " class blank & gene absent from UniProt table vs present with no class: see s8\n")
# genes in atlas tables: coverage of annotation for genes actually shown
reg <- fromJSON(file.path(D,"registry.json")); C <- as.data.table(reg$comparisons); cat("names:\n"); print(C[, .N, by=.(atlas_id, name)][grepl("yousri|bybandsleeve|direct_|lindholm", atlas_id)])
s <- fread(text=readLines(gzfile(file.path(D, C[atlas_id=="kerr_adipose_rna"]$file[1]))), sep="\t", quote="", na.strings="", select=c("feature","gene")); gg <- unique(s[!is.na(gene)]$gene)
cat("Kerr table mapped genes", length(gg), " with annotation row (upper key):", sum(toupper(gg) %in% a$gene), " exact-case join:", sum(gg %in% a$gene), "\n")
# licence evidence on disk
sd <- file.path(W,"data/metabolome/sunderland2026_supp/files"); for (f in list.files(sd, "docx$", full.names=TRUE)) { td <- tempfile(); unzip(f, "word/document.xml", exdir=td); t <- gsub("<[^>]+>", " ", paste(readLines(file.path(td,"word/document.xml"), warn=FALSE), collapse=" ")); cat(basename(f), nchar(t), " 'Creative Commons':", grepl("Creative Commons|CC BY|CC-BY", t), " start:", substr(gsub(" +"," ",t),1,160), "\n") }
e <- fread(file.path(R1,"03_ledger/COHORT_TABLE_evidence_long.tsv"), sep="\t", quote="", na.strings=NULL); cat("evidence rows mentioning licence:", sum(grepl("licen[cs]e|CC BY|Creative Commons", paste(e$value_extracted, e$evidence_quote, e$field), ignore.case=TRUE)), "\n")
