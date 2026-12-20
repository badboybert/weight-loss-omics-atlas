R1 <- "<PROJECT>/signature-pivot/revision_R1"
rd <- function(p) read.delim(p, sep="\t", quote="", check.names=FALSE, stringsAsFactors=FALSE, comment.char="")
cat("== Q2\n")
cg <- rd(file.path(R1,"04_analysis/p13_core_genes.tsv")); p17 <- rd(file.path(R1,"04_analysis/p17_input_genes.tsv"))
cat("core", nrow(cg), "dup", sum(duplicated(cg$gene)), " p17", nrow(p17), "\n"); print(table(p17$set)); print(table(cg$direction))
m <- merge(cg[,c("gene","direction")], p17[,c("gene","set","q_gse141221","q_gse77962","d_gse141221","d_gse77962")], by="gene", all.x=TRUE)
print(table(m$direction, m$set, useNA="ifany"))
cat("max q in p17:", max(p17$q_gse141221), max(p17$q_gse77962), " sign agree:", all(sign(p17$d_gse141221)==sign(p17$d_gse77962) | p17$set=="opposite"), "\n")
cat("== Q3\n")
mem <- rd(file.path(R1,"03_ledger/MEMBERSHIP_44_panels.tsv")); print(table(mem$set)); 
x <- mem[nzchar(mem$b_scope), c("panel","set","b","b_scope")]; print(x, right=FALSE)
print(mem[grepl("e", mem$rules_failed) | mem$e!="P", c("panel","set","e","rules_failed")], right=FALSE)
cat("== Q4 atlas\n")
library(jsonlite)
reg <- fromJSON(file.path(R1,"06_atlas/site/data/registry.json"), simplifyVector=FALSE); cs <- reg$comparisons
g <- function(k) sapply(cs, function(c) if (is.null(c[[k]])) NA else as.character(c[[k]]))
df <- data.frame(i=g("i"), id=g("id"), atlas_id=g("atlas_id"), name=g("name"), layer=g("layer"), cmp=g("comparison"), set=g("set"), unit=g("effect_unit"), file=g("file"), n=g("n"), features=g("features"), lic=g("license"), src=g("source"), stringsAsFactors=FALSE)
cat("comparisons", nrow(df), "panels", length(unique(df$atlas_id)), "with file", sum(!is.na(df$file)), "\n")
print(table(df$layer, df$unit)); print(df[is.na(df$file), c("i","id","unit")])
tf <- list.files(file.path(R1,"06_atlas/site/data/tables")); cat("table files", length(tf), "yousri files:", grep("ousri", list.files(file.path(R1,"06_atlas/site"), recursive=TRUE), value=TRUE), "\n")
ff <- basename(df$file[!is.na(df$file)]); cat("files missing:", setdiff(ff, tf), " extra:", setdiff(tf, ff), "\n")
print(df[grepl("chutte", df$name), c("id","cmp","n")]); 
print(df[df$layer=="transcriptome", c("id","cmp","unit","src")], right=FALSE)
print(df[, c("id","features","set","lic")][grepl("agheri|asood|liu_|mperor|ousri", df$id),], right=FALSE)
pubs <- g("citation"); cat("distinct citations", length(unique(pubs)), "\n")
cat("== proteome idx\n")
pf <- list.files(file.path(R1,"06_atlas/site/data/idx/proteome"), full.names=TRUE); cnt <- integer(0)
for (f in pf) { j <- fromJSON(f, simplifyVector=FALSE); ids <- unlist(lapply(j, function(v) sapply(v, function(r) r[[1]]))); cnt <- c(cnt, ids) }
print(table(cnt)); cat("any 47/48:", any(cnt %in% c(47,48)), "\n")
# other idx layers too
for (L in c("transcriptome","metabolome","methylome")) { pf <- list.files(file.path(R1,"06_atlas/site/data/idx",L), full.names=TRUE); cat(L, length(pf), "shards\n") }
