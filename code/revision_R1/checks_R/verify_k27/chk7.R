R1 <- "<PROJECT>/signature-pivot/revision_R1"
a <- read.delim(file.path(R1,"02_drafts_in/2026-12-12_C41_D69-applied/ADDITIONAL_FILE_all_panels_draft19.tsv"), sep="\t", quote="", check.names=FALSE, stringsAsFactors=FALSE, comment.char="")
cat("DiOGenes attrition:", a[a$Panel=="DiOGenes","Attrition"], "\n"); cat("BBS prot phase:", a[grepl("By-Band-Sleeve, proteome",a$Panel), c("Post-intervention sample","Sampling phase")][1,1], "|", a[grepl("By-Band-Sleeve, proteome",a$Panel),"Sampling phase"], "\n")
cat("Schutte attrition:", a[a$Panel=="Schutte et al.","Attrition"], "\n"); cat("Altmae attrition:", a[a$Panel=="Altmae et al.","Attrition"], "\n"); cat("Landen:", a[a$Panel=="Landen et al.","Attrition"], "\n"); cat("Castaner:", a[a$Panel=="Castaner et al.","Attrition"], "\n"); cat("Vink:", a[a$Panel=="Vink et al.","Attrition"], "\n"); cat("Women DiOGenes:", a[a$Panel=="DiOGenes","Women, %"], "\n")
tab <- read.delim("<PROJECT>/data/transcriptome/gse273902_blood_reversal_table.tsv"); cat("Roux table median beta", median(tab$rev_beta), "mean", mean(tab$rev_beta), "\n")
library(jsonlite); fp <- fromJSON(file.path(R1,"06_atlas/site/data/features/proteome.json")); cat("proteome features", length(fp), "\n")
pf <- list.files(file.path(R1,"06_atlas/site/data/idx/proteome"), full.names=TRUE); keys <- unlist(lapply(pf, function(f) names(fromJSON(f, simplifyVector=FALSE))))
cat("idx keys", length(keys), " features not in idx keys (upper):", sum(!toupper(fp) %in% toupper(keys)), head(fp[!toupper(fp) %in% toupper(keys)], 8), "\n")
nd <- file.path(R1,"06_atlas/site/data/names/proteome"); cat("names/proteome files", length(list.files(nd)), "newest", format(max(file.mtime(list.files(nd, full.names=TRUE)))), "\n")
