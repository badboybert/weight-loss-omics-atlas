suppressMessages(library(data.table)); z <- readRDS("verify_k09rows/metsim.rds"); new <- z$new; old <- z$old; old[, q := p.adjust(bmi_p, "BH")]
core <- fread("p13_core_genes.tsv"); uni <- fread("p12_universe.txt")$gene
by <- fread("effects/gse199063_adipose__baseline_to_end.tsv"); by <- by[gene %in% uni]; by[, q2 := p.adjust(p, "BH")]; by <- by[q2 < 0.05]
f <- function(ref, lab) { g <- ref[q < 0.05]
  for (s in list(list("core", data.table(gene = core$gene, sgn = ifelse(core$direction == "up", 1, -1))), list("bypass", data.table(gene = by$gene, sgn = sign(by$mean_change))))) {
    x <- s[[2]][gene %in% g$gene]; opp <- x$sgn != sign(g$beta[match(x$gene, g$gene)]); cat(sprintf("%-28s %-7s opposite %d of %d = %.4f\n", lab, s[[1]], sum(opp), nrow(x), mean(opp))) } }
f(old[, .(gene, beta = bmi_beta, q)], "old table"); f(new[, .(gene, beta, q)], "rebuilt (min p, all probes)")
cat("core genes", nrow(core), "with lowercase:", sum(grepl("[a-z]", core$gene)), "; universe lowercase:", sum(grepl("[a-z]", uni)), "\n")
gain <- function(set) { a <- set[set %in% old[q < 0.05]$gene]; b <- set[set %in% new[q < 0.05]$gene]; cat(" in old only", length(setdiff(a, b)), " in rebuilt only", length(setdiff(b, a)), " both", length(intersect(a, b)), "\n") }
cat("core:"); gain(core$gene); cat("bypass:"); gain(by$gene)
# same genes, sign changed?
x <- merge(old[q < 0.05, .(gene, ob = bmi_beta)], new[q < 0.05, .(gene, nb = beta)], by = "gene"); cat("genes FDR<0.05 in both:", nrow(x), " sign differs:", sum(sign(x$ob) != sign(x$nb)), "; of core:", sum(sign(x$ob) != sign(x$nb) & x$gene %in% core$gene), "; of bypass:", sum(sign(x$ob) != sign(x$nb) & x$gene %in% by$gene), "\n")
six <- c("ACLY", "ACACA", "FASN", "ELOVL6", "SCD", "LEP"); print(merge(new[gene %in% six, .(gene, probe, beta, q)], old[gene %in% six, .(gene, bmi_beta)], by = "gene"))
