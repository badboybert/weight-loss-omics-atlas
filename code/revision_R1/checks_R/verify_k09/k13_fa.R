suppressMessages(library(data.table)); A <- "04_analysis/"
core <- fread(paste0(A, "p13_core_genes.tsv")); gm <- readLines(paste0(A, "gene_sets/Reactome_Pathways_2024.gmt")); fa <- strsplit(gm[grepl("^Fatty Acid Metabolism\t", gm)], "\t")[[1]][-(1:2)]
f25 <- core[direction == "down" & gene %in% fa]$gene; el <- c("ACACA","ACADL","ACLY","ACOT1","ACOT2","ECHS1","ELOVL5","ELOVL6","FADS1","GPX4","THRSP")
g <- fread("../data/features/bmi_axis_transcriptome.tsv"); g <- g[complete.cases(g)][!duplicated(gene)]; g[, q := p.adjust(bmi_p, "BH")]; gs <- g[q < .05]
cat("eleven: with ref", sum(el %in% gs$gene), " higher with BMI (diet moved opposite):", sum(gs[gene %in% el]$bmi_beta > 0), " lower with BMI (diet moved with):", sum(gs[gene %in% el]$bmi_beta < 0), "\n")
U5 <- fread(paste0(A, "p12_universe.txt"))$gene
for (p in c("gse141221_adipose", "gse77962_adipose")) { s <- fread(paste0(A, "effects/", p, "__baseline_to_stable.tsv")); s <- s[gene %in% U5]; s[, q := p.adjust(p, "BH")]; e <- fread(paste0(A, "effects/", p, "__baseline_to_end_all3.tsv"))
  x <- s[gene %in% f25]; cat(p, " FA-25 measured", nrow(x), " still lower at FDR<.05 at later visit:", sum(x$q < .05 & x$mean_change < 0), " higher at FDR<.05:", sum(x$q < .05 & x$mean_change > 0), " median later/end ratio:", round(median(x$mean_change / e[match(x$gene, gene)]$mean_change), 2), "\n") }
