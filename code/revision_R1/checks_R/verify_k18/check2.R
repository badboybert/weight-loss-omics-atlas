a <- commandArgs(TRUE)[1]
h <- read.delim(file.path(a, "raw", "proteinatlas.tsv"), quote = "\"", check.names = FALSE, stringsAsFactors = FALSE)
f <- read.delim(file.path(a, "functional_class.tsv"), stringsAsFactors = FALSE)
h <- h[!duplicated(h$Gene), ]; m <- merge(f, h[, c("Gene", "Protein class")], by.x = "gene", by.y = "Gene")
pc <- m[["Protein class"]]
cat("functional_class genes", nrow(f), "matched to HPA", nrow(m), "\n")
for (x in list(c("is_secreted", "secreted"), c("is_membrane", "membrane"), c("is_enzyme", "Enzymes"), c("is_tf", "Transcription factors"), c("is_kinase", "Kinases"))) {
  hp <- grepl(x[2], pc, ignore.case = TRUE); cat(x[1], "sum", sum(m[[x[1]]]), "HPA class match", sum(hp), "agree", round(mean(hp == (m[[x[1]]] == 1)), 4), "\n") }
d <- read.delim(file.path(a, "druggability.tsv"), stringsAsFactors = FALSE); print(table(d$druggable, d$drug_tier))
l <- read.delim(file.path(a, "transcriptome_local.tsv"), stringsAsFactors = FALSE); cat("transcriptome_local rows", nrow(l), "has_eqtl==1", sum(l$has_eqtl == 1, na.rm = TRUE), "\n")
