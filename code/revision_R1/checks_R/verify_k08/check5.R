options(width=200, digits=4)
rd <- function(f) read.delim(f, sep="\t", quote="", stringsAsFactors=FALSE)
u <- readLines("p12_universe.txt")[-1]; cat("p12 universe", length(u), "\n")
for (a in c("LCD","VLCD")) { x <- rd(sprintf("effects/gse77962_adipose__baseline_to_end_%s.tsv", a)); cat(a, "rows", nrow(x), names(x), "\n")
  xu <- x[x$gene %in% u,]; q <- p.adjust(xu$p, "BH"); cat("  in P12 universe: n genes", nrow(xu), " FDR<0.05:", sum(q<0.05), " | all genes FDR<0.05:", sum(p.adjust(x$p,"BH")<0.05), "\n")
  sdc <- if ("sd_change" %in% names(x)) xu$sd_change else NA; cat("  median per-gene SD of change:", median(sdc), " median |mean change|:", median(abs(xu$mean_change)), " SD of mean change across genes:", sd(xu$mean_change), "\n") }
for (a in c("diet","surgery")) { f <- sprintf("effects/gse83452_liver__baseline_to_end_%s.tsv", a); if (file.exists(f)) { x <- rd(f); q <- p.adjust(x$p,"BH"); cat("liver", a, "genes", nrow(x), "FDR<0.05", sum(q<0.05), " median per-gene SD of change", median(x$sd_change), " SD of mean change", sd(x$mean_change), " n", unique(x$n)[1], "\n") } }
