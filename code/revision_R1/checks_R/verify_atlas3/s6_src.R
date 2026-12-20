library(readxl); library(data.table); options(width=200)
P <- "<PROJECT>/data/proteome"; V <- "<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_atlas3/pq_dump"
f <- file.path(P,"goudswaard2023_supp.xlsx")
chk <- function(sheet, ucol, idcol, bcol, pq) { x <- as.data.table(suppressMessages(read_excel(f, sheet=sheet, skip=2, guess_max=10000))); cat("\n", sheet, nrow(x), "rows; cols:", paste(names(x)[1:9], collapse=" | "), "\n")
  pc <- grep("^P.?value|P value", names(x), value=TRUE, ignore.case=TRUE); cat(" p cols:", pc, "\n"); pv <- as.numeric(x[[pc[1]]]); cat(" source sorted by first p col:", !is.unsorted(pv, na.rm=TRUE), "\n")
  p <- fread(file.path(V,pq), na.strings=""); u <- as.character(x[[ucol]]); b <- as.numeric(x[[bcol]])
  # match each parquet row to a source row by UniProt + beta
  x[, key:=paste(u, signif(b,6))]; p[, key:=paste(feature, signif(effect,6))]; x[, srow:=.I]; cat(" parquet rows", nrow(p), " keys unique in source:", !anyDuplicated(x$key), " parquet keys found:", sum(p$key %in% x$key), "\n")
  m <- merge(p[, .(key, prow=.I, feature)], x[, .(key, srow, id=get(idcol))], by="key"); setorder(m, prow); cat(" source row order increasing along parquet order (all rows):", !is.unsorted(m$srow), "\n")
  d <- m[feature %in% m[, .N, by=feature][N>1]$feature]; cat(" dup groups", uniqueN(d$feature), " within-group source order == parquet order in:", sum(d[, !is.unsorted(srow), by=feature]$V1), " distinct assay ids within group in:", sum(d[, uniqueN(id)==.N, by=feature]$V1), "\n"); print(head(d[order(feature, prow)], 8)) }
chk("ST2", "UniProt", "SomaId", grep("beta", names(suppressMessages(read_excel(f, sheet="ST2", skip=2, n_max=2))), value=TRUE)[1], "reversal_somascan_direct__baseline_to_post.csv")
chk("ST3", "UniProt", "OlinkID", "Intervention beta coefficient", "reversal_olink_bbs__baseline_to_post.csv")
