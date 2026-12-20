library(data.table); library(jsonlite); options(width=220); set.seed(20261211)
W <- "<PROJECT>"; R1 <- file.path(W,"signature-pivot/revision_R1"); D <- file.path(R1,"06_atlas/site/data"); F <- file.path(W,"signature-pivot/data/features")
a <- fread(text=readLines(gzfile(file.path(D,"gene_annotations.tsv.gz"))), sep="\t", quote="", na.strings=NULL, colClasses="character")
cat("annot rows", nrow(a), "cols", names(a), " dup gene", anyDuplicated(a$gene), "\n")
fc <- fread(file.path(R1,"04_analysis/functional_class_rebuilt.tsv"), sep="\t", na.strings=NULL, colClasses=list(character="gene")); dg <- fread(file.path(F,"druggability.tsv"), sep="\t", na.strings=NULL, colClasses=list(character="gene"))
lo <- fread(file.path(F,"loeuf.tsv"), sep="\t", colClasses=list(character="gene"), na.strings=""); ta <- fread(file.path(F,"tissue_tau.tsv"), sep="\t", colClasses=list(character="gene"), na.strings="")
cat("inputs rows fc/dg/lo/ta:", nrow(fc), nrow(dg), nrow(lo), nrow(ta), " dup genes:", anyDuplicated(fc$gene)>0, anyDuplicated(dg$gene)>0, sum(duplicated(lo$gene)), sum(duplicated(ta$gene)), " NA gene:", sum(is.na(lo$gene)), sum(is.na(ta$gene)), "\n")
hg <- fread(file.path(W,"data/annotation/hgnc_2026-12-11/hgnc_complete_set.txt"), sep="\t", quote="", colClasses="character"); sym <- hg[status=="Approved"]$symbol
# expected values, independently
cls <- c(is_secreted="secreted", is_membrane="membrane", is_enzyme="enzyme", is_tf="transcription factor", is_kinase="kinase")
fc[, exp_cl := apply(.SD, 1, function(r) paste(cls[r==1], collapse="; ")), .SDcols=names(cls)]
ta1 <- ta[!is.na(tau)][!duplicated(gene)]; lo1 <- lo[!duplicated(gene)]
a[, e_cl := fc$exp_cl[match(gene, fc$gene)]][is.na(e_cl), e_cl := ""]
a[, e_dg := ifelse(gene %in% dg$gene, ifelse(dg$druggable[match(gene, dg$gene)]==1, "yes", "no"), "")]
a[, e_lo := lo1$loeuf[match(gene, lo1$gene)]]; a[, e_ta := ta1$tau[match(gene, ta1$gene)]]
num <- function(x) suppressWarnings(as.numeric(x)); eqn <- function(x, e) (x=="" & is.na(e)) | (!is.na(e) & x!="" & num(x)==suppressWarnings(as.numeric(sprintf("%.3g", e))))
a[, ok := protein_class_uniprot==e_cl & druggable_dgidb==e_dg & eqn(loeuf_gnomad, e_lo) & eqn(tissue_specificity_tau_gtex, e_ta)]
S <- a[sample(.N, 600)]; cat("random 600: all four fields equal inputs in", sum(S$ok), "\n"); cat("ALL", nrow(a), "genes: equal", sum(a$ok), " mismatches by field: class", sum(a$protein_class_uniprot!=a$e_cl), " drug", sum(a$druggable_dgidb!=a$e_dg), " loeuf", sum(!eqn(a$loeuf_gnomad,a$e_lo)), " tau", sum(!eqn(a$tissue_specificity_tau_gtex,a$e_ta)), "\n")
print(head(a[ok==FALSE], 10))
print(a[gene %in% c("SCD","LEP","PCSK9","FASN"), 1:5]); print(fc[gene %in% c("SCD","LEP","PCSK9","FASN")]); print(dg[gene %in% c("SCD","LEP","PCSK9","FASN")]); print(lo[gene %in% c("SCD","LEP","PCSK9","FASN")]); print(ta[gene %in% c("SCD","LEP","PCSK9","FASN")])
# coverage / universe
exp_genes <- unique(c(fc$gene, lo$gene[!is.na(lo$gene)], intersect(dg$gene, sym), intersect(ta1$gene, sym))); cat("universe equal:", setequal(exp_genes, a$gene), length(exp_genes), "\n")
cat("genes not approved HGNC symbols:", sum(!a$gene %in% sym), " of which from fc:", sum(!a$gene %in% sym & a$gene %in% fc$gene), " from loeuf:", sum(!a$gene %in% sym & a$gene %in% lo$gene), "\n")
# case collisions
a[, U := toupper(gene)]; cc <- a[U %in% a[duplicated(U)]$U][order(U)]; cat("upper-case collisions: groups", uniqueN(cc$U), "rows", nrow(cc), "\n"); print(head(cc[,1:5], 12))
cat("fc genes all upper:", all(fc$gene==toupper(fc$gene)), " approved symbols with lower-case letters:", sum(sym!=toupper(sym)), " of those present in annot as exact symbol:", sum(sym[sym!=toupper(sym)] %in% a$gene), " present only as upper:", sum(!(sym[sym!=toupper(sym)] %in% a$gene) & toupper(sym[sym!=toupper(sym)]) %in% a$gene), "\n")
# blank vs no
cat("druggable table:"); print(table(a$druggable_dgidb)); cat("dg input druggable:"); print(table(dg$druggable)); print(table(dg$drug_tier, dg$druggable))
cat("dg genes not approved symbols (dropped unless in fc/lo):", sum(!dg$gene %in% sym), " approved symbols absent from dg -> blank:", sum(a$gene %in% sym & a$druggable_dgidb==""), " of annot approved", sum(a$gene %in% sym), "\n")
cat("blank druggable by class presence: has class row in fc:", sum(a$druggable_dgidb=="" & a$gene %in% fc$gene), " has loeuf:", sum(a$druggable_dgidb=="" & a$loeuf_gnomad!=""), "\n")
cat("case-collision groups where one row 'no/yes' and other blank:", cc[, uniqueN(druggable_dgidb)>1, by=U][, sum(V1)], "\n")
cat("dg gene case: all upper?", all(dg$gene==toupper(dg$gene)), " lo:", all(lo$gene==toupper(lo$gene),na.rm=TRUE), " ta:", all(ta$gene==toupper(ta$gene)), "\n")
# shards
fs <- list.files(file.path(D,"annot"), full.names=TRUE); sh <- lapply(fs, function(f) fromJSON(f, simplifyVector=FALSE)); names(sh) <- sub("\\.json$","",basename(fs))
nk <- sum(lengths(sh)); cat("shards", length(sh), "keys", nk, " unique upper genes", uniqueN(a$U), "\n")
jsshard <- function(k) { s <- gsub("[^A-Z0-9]", "_", substr(k,1,2)); if (nchar(s)<2) s <- paste0(s, strrep("_", 2-nchar(s))); s }
bad <- 0; badv <- 0; miss <- character(0); ex <- list()
v2 <- function(x) if (is.null(x)) "" else as.character(x)
for (i in seq_len(nrow(a))) { k <- a$U[i]; s <- sh[[jsshard(k)]]; r <- s[[k]]; if (is.null(r)) { bad <- bad+1; miss <- c(miss,k); next }
  got <- c(v2(r[[1]]), v2(r[[2]]), v2(r[[3]]), v2(r[[4]])); want <- c(a$protein_class_uniprot[i], a$druggable_dgidb[i], a$loeuf_gnomad[i], a$tissue_specificity_tau_gtex[i])
  if (!(got[1]==want[1] && got[2]==want[2] && identical(num(got[3]), num(want[3])) && identical(num(got[4]), num(want[4])))) { badv <- badv+1; if (length(ex)<8) ex[[length(ex)+1]] <- c(gene=a$gene[i], got=paste(got,collapse="|"), want=paste(want,collapse="|")) } }
cat("genes whose JS-style lookup (upper key, 2-char shard) finds no entry:", bad, head(miss), "\n rows whose shard value differs from the tsv row:", badv, "\n"); print(do.call(rbind, ex))
cat("shard file names not matching [A-Z0-9_]{2}:", sum(!grepl("^[A-Z0-9_]{2}$", names(sh))), " keys in wrong shard:", sum(unlist(lapply(names(sh), function(n) sum(sapply(names(sh[[n]]), jsshard)!=n)))), "\n")
cat("non-ASCII / odd gene names:", sum(grepl("[^A-Za-z0-9._@-]", a$gene)), head(a$gene[grepl("[^A-Za-z0-9._@-]", a$gene)]), "\n"); cat("date-like gene names:", head(grep("^[0-9]+-(Mar|Sep|Dec|Oct)|^(MAR|SEP|DEC|OCT)-[0-9]|^[0-9]+-(MAR|SEP)", a$gene, value=TRUE, ignore.case=TRUE), 10), "\n")
fwrite(a[ok==FALSE | U %in% cc$U], file.path(R1,"04_analysis/verify_atlas3/s7_flags.tsv"), sep="\t")
