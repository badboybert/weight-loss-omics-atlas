suppressMessages(library(data.table))
A <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
d <- fread(file=file.path(A,"verify_p19/gse197285_adipose.expr.tsv")); e <- as.matrix(d[,-1]); rownames(e) <- d[[1]]
mt <- c("COX1","COX2","CYTB","ND1","ND2","ND3","ND5","ND6")
ln <- grep("^Respiratory Electron Transport\t", readLines(file.path(A,"gene_sets/Reactome_Pathways_2024.gmt")), value=TRUE); g <- strsplit(ln,"\t")[[1]][-(1:2)]
for (con in c("baseline_to_end","baseline_to_end_control")) { p <- fread(file=file.path(A,"effects",paste0("gse197285_adipose__",con,".pairs.tsv")), colClasses="character"); D <- e[,p$post]-e[,p$pre]
 a <- colMeans(D[rownames(D)%in%g,])-colMeans(D); b <- colMeans(D[rownames(D)%in%c(g,mt),])-colMeans(D); m <- colMeans(D[mt,])-colMeans(D)
 cat(con, "set", mean(a), t.test(a)$p.value, "| set+8 legacy-symbol mt", mean(b), t.test(b)$p.value, "| mt only", mean(m), t.test(m)$p.value, "baseline mean expr mt", mean(e[mt,p$pre]), "\n") }
