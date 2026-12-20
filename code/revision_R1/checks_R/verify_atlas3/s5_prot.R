library(data.table); library(jsonlite); options(width=220)
R1 <- "<PROJECT>/signature-pivot/revision_R1"; V <- file.path(R1,"04_analysis/verify_atlas3")
reg <- fromJSON(file.path(R1,"06_atlas/site/data/registry.json")); C <- as.data.table(reg$comparisons); rg <- fread(file.path(R1,"03_ledger/REGISTRY.tsv")); C[, atlas_file:=rg$atlas_file]
for (i in which(C$layer=="proteome")) { s <- fread(text=readLines(gzfile(file.path(R1,"06_atlas/site/data",C$file[i]))), sep="\t", quote="", na.strings="")
  s[, row:=.I]; g <- s[!is.na(gene), .(rows=.N, nfeat=uniqueN(feature), marked=sum(!is.na(assay_row))), by=gene][rows>1]
  cat("\n==", C$id[i], "rows", nrow(s), "| genes with >1 row:", nrow(g), "| of which via different feature names (unmarked rows):", sum(g$nfeat>1), "rows unmarked:", sum(g$rows-g$marked), "\n")
  if (sum(g$nfeat>1)) print(head(s[gene %in% g[nfeat>1]$gene][order(gene), .(row, feature, gene, assay_row, effect, p)], 8))
  d <- s[!is.na(assay_row)]; if (nrow(d)) { d[, c("k","m"):=tstrsplit(assay_row," of ", type.convert=TRUE)]
    cat("  dup groups:", uniqueN(d$feature), " p ascending within group in all:", all(d[, !is.unsorted(p), by=feature]$V1), " k increasing with row:", all(d[, all(diff(row)>0) && all(k==seq_len(.N)), by=feature]$V1), " same sign within group:", mean(d[, uniqueN(sign(effect))==1, by=feature]$V1), "\n"); print(head(d[order(feature,k), .(row, feature, gene, assay_row, effect, se, p)], 12)) }
  p <- fread(file.path(V,"pq_dump",sub("\\.parquet$",".csv",C$atlas_file[i])), na.strings=""); cat("  parquet sorted by p:", !is.unsorted(p$p, na.rm=TRUE), " by |effect| desc:", !is.unsorted(-abs(p$effect), na.rm=TRUE), " inf:", sum(sapply(p[,.(effect,se,p,q,d)], function(v) sum(is.infinite(v)))), "\n") }
# where is the one inf, and are transcriptome parquets p-sorted too
for (f in list.files(file.path(V,"pq_dump"), full.names=TRUE)) { if (file.size(f) > 5e6) next; p <- fread(f, na.strings=""); k <- sapply(p[,.(effect,se,p,q,d)], function(v) sum(is.infinite(v))); if (sum(k)) { cat(basename(f), "\n"); print(k); print(p[is.infinite(d)|is.infinite(effect)|is.infinite(se)]) }; cat(sprintf("%-55s psorted=%s dupfeat=%d\n", basename(f), !is.unsorted(p$p, na.rm=TRUE), sum(duplicated(p$feature)))) }
