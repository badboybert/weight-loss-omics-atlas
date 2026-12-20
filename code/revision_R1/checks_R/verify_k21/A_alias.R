r <- readRDS("gse65540_e0.rds"); e <- r$e; ids <- r$ids
root <- "<PROJECT>/signature-pivot"
gl <- strsplit(readLines(file.path(root, "revision_R1/04_analysis/gene_sets/Reactome_Pathways_2024.gmt")), "\t"); nm <- sapply(gl, `[`, 1)
RET <- setdiff(unique(gl[[which(nm == "Respiratory Electron Transport")]][-(1:2)]), "")
al <- c(COA1="C7orf44", COA3="CCDC56", NDUFAF5="C20orf7", NDUFAF6="C8orf38", NDUFAF7="C2orf56", NDUFAF8="C17orf89", PET100="C19orf79", PYURF="PREY", RAB5IF="C20orf24", SMIM20="C4orf52", TMEM261="C9orf123", UQCC1="UQCC", UQCC2="MNF1", UQCC3="C11orf83", UQCC5="SMIM4", UQCC6="C12orf73")
cat("aliases present after filter:", al[al %in% rownames(e)], "\n"); cat("MT- rows in panel:", sum(grepl("^MT-|^MT[A-Z]", rownames(e))), head(grep("^MT", rownames(e), value = TRUE), 30), "\n")
D <- e[, paste0(ids, "_T3")] - e[, paste0(ids, "_T0")]
for (set in list(intersect(RET, rownames(D)), c(intersect(RET, rownames(D)), al[al %in% rownames(D)]))) { sc <- colMeans(D[set, ]) - colMeans(D); t <- t.test(sc); cat(length(set), "genes: mean", t$estimate, "CI", t$conf.int, "\n") }
# median-centred and per-gene view
S <- intersect(RET, rownames(D)); gm <- rowMeans(D[S, ]); cat("gene-level: share RET genes with mean change < all-gene mean:", mean(gm < mean(D)), " median", median(gm), "\n")
# percent of all genes mean change by expression tertile (is 'all-gene mean' a fair centre?) : centre on expression-matched genes
ex <- rowMeans(e); q <- quantile(ex[S], c(.1, .9)); bg <- rownames(D)[ex >= q[1] & ex <= q[2]]; sc2 <- colMeans(D[S, ]) - colMeans(D[bg, ]); t <- t.test(sc2); cat("expression-matched background (", length(bg), "genes): mean", t$estimate, "CI", t$conf.int, "\n")
