A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
x <- readRDS(file.path(A04, "verify_step2/sm_GSE83452.rds")); str(x, max.level = 1); print(dim(x$expr)); print(colnames(x$meta)); print(head(x$meta, 3))
for (c in setdiff(colnames(x$meta), c("gsm","title"))) { u <- unique(x$meta[[c]]); cat(c, ":", length(u), "unique:", head(u, 8), "\n") }
p <- readRDS(file.path(A04, "verify_step2/pairs_GSE83452.rds")); str(p)
y <- readRDS(file.path(A04, "verify_p12/sm_GSE199063.rds")); print(colnames(y$meta)); for (c in setdiff(colnames(y$meta), c("gsm"))) { u <- unique(y$meta[[c]]); cat(c, ":", length(u), "unique:", head(u, 8), "\n") }
