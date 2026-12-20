library(data.table)
W <- "<PROJECT>"; F <- file.path(W,"signature-pivot/data/features"); RAW <- file.path(F,"raw")
ta <- fread(file.path(F,"tissue_tau.tsv"), sep="\t", colClasses=list(character="gene"), na.strings=NULL)[!is.na(tau)]
x <- fread(file.path(RAW,"gtex_median_tpm.gct"), skip=2, sep="\t"); T <- as.matrix(x[, -(1:2)]); gn <- toupper(x$Description); uq <- !(gn %in% gn[duplicated(gn)]); T <- T[uq,]; gn <- gn[uq]
i <- match(ta$gene, gn); ok <- !is.na(i); T <- T[i[ok],]; tv <- ta$tau[ok]; L <- log2(T+1); cat(nrow(T), "genes\n")
tauf <- function(M) { mx <- apply(M,1,max); ifelse(mx>0, rowSums(1-M/mx)/(ncol(M)-1), NA) }
sc <- function(M) { t <- tauf(M); c(match=sum(abs(t-tv)<=5.0001e-5, na.rm=TRUE), meddiff=median(abs(t-tv), na.rm=TRUE)) }
cat("all 54:", sc(L), "\n"); cells <- grep("^Cells", colnames(T)); cat("cells cols:", colnames(T)[cells], "\n drop cells:", sc(L[,-cells]), "\n")
r <- t(sapply(seq_len(ncol(L)), function(j) sc(L[,-j]))); rownames(r) <- colnames(T); print(head(r[order(-r[,1]),], 5))
cat("denominator n instead of n-1:", sum(abs(tauf(L)*(53/54)-tv)<=5.0001e-5, na.rm=TRUE), "\n")
cat("log2(TPM) with pseudocount variants: +0.5:", sc(log2(T+0.5)-log2(0.5)), " TPM<1 set to 0 then log2+1:", sc(log2(ifelse(T<1,0,T)+1)), "\n")
# does the table value look like tau on some monotone family? correlation
t0 <- tauf(L); cat("spearman with log2p1 tau:", cor(t0, tv, method="spearman", use="c"), " with raw tau:", cor(tauf(T), tv, method="spearman", use="c"), " mean signed diff (file - mine):", mean(tv-t0, na.rm=TRUE), "\n")
