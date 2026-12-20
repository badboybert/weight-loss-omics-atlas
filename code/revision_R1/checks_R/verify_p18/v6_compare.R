# Read-only comparison of my rebuilt matrix with the project's parquet-derived per-gene table p18_genes.tsv
suppressMessages(library(data.table))
A <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
B <- readRDS(file.path(A, "verify_p18", "v1_build.rds")); G <- B$G$one_mean
st <- function(D) { n <- ncol(D); m <- rowMeans(D); s <- sqrt(rowSums((D - m)^2) / (n - 1)); d <- m / s; p <- 2 * pt(-abs(d) * sqrt(n), n - 1); list(d = d, q = p.adjust(p, "BH")) }
pd <- fread(file.path(A, "effects", "gse197285_adipose__baseline_to_end.pairs.tsv")); pc <- fread(file.path(A, "effects", "gse197285_adipose__baseline_to_end_control.pairs.tsv"))
sd_ <- st(G[, pd$post] - G[, pd$pre]); sc_ <- st(G[, pc$post] - G[, pc$pre]); pg <- fread(file.path(A, "p18_genes.tsv"))
cat("rows", nrow(pg), "all genes in my matrix:", all(pg$gene %in% rownames(G)), "| max abs diff d_diet", signif(max(abs(pg$d_diet - sd_$d[pg$gene])), 3), "q_diet", signif(max(abs(pg$q_diet - sd_$q[pg$gene])), 3), "d_control", signif(max(abs(pg$d_control - sc_$d[pg$gene])), 3), "\n")
