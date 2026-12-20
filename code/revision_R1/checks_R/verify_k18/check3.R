t <- read.delim(file.path(commandArgs(TRUE)[1], "p12_v2.tsv"), stringsAsFactors = FALSE)
big <- "gse141221_adipose"; byp <- "gse199063_adipose"
x <- t[!is.na(t$same_sign_centred), ]
dd <- x[x$discovery != byp & x$replication != byp, ]; db <- x[x$discovery == byp | x$replication == byp, ]
cat("pairs with centred values:", nrow(x), "(all involve DiOGenes:", all(x$discovery == big | x$replication == big), ")\n")
cat("diet-diet (n", nrow(dd), ") same_sign mean", round(mean(dd$same_sign), 3), "-> centred", round(mean(dd$same_sign_centred), 3), "; range", round(range(dd$same_sign), 3), "->", round(range(dd$same_sign_centred), 3), "\n")
cat("with bypass (n", nrow(db), ") same_sign mean", round(mean(db$same_sign), 3), "-> centred", round(mean(db$same_sign_centred), 3), "\n")
print(x[, c("discovery", "replication", "same_sign", "same_sign_centred", "rho", "rho_centred", "k_disc_fdr05", "k_centred")], digits = 3)
