suppressMessages(library(data.table))
SP <- "<PROJECT>/signature-pivot"
six <- c("ACLY","ACACA","FASN","ELOVL6","SCD","LEP")
f <- file.path(SP, "data/features/bmi_axis_transcriptome.tsv")
g0 <- fread(f, sep="\t", header=TRUE, na.strings=c("","NA","NaN","nan"))
stopifnot(nrow(g0) > 1000)
cat("rows read", nrow(g0), " cols", paste(names(g0), collapse=","), "\n")
cat("rows with any NA", sum(!complete.cases(g0)), "\n")
g1 <- g0[complete.cases(g0)]
cat("duplicate gene symbols after NA drop", sum(duplicated(g1$gene)), "\n")
g2 <- g1[!duplicated(gene)]
cat("genes after both steps", nrow(g2), "\n")
cat("six present in raw rows:", paste(sapply(six, function(s) sum(g0$gene==s)), collapse=" "), "\n")
fd <- function(d) { d <- copy(d); d[, fdr := p.adjust(bmi_p, "BH")]; d[match(six, gene)] }
a <- fd(g0[!is.na(bmi_p)]); b <- fd(g2)
out <- data.table(gene=six, beta=b$bmi_beta, p=b$bmi_p, fdr_after_drop=b$fdr, fdr_no_drop=a$fdr,
                  n_bh=nrow(g2))
print(out, digits=4)
cat("FDR<0.05 genes:", sum(p.adjust(g2$bmi_p,"BH")<0.05), " beta range", range(g2$bmi_beta), "\n")
fwrite(out, file.path(SP, "revision_R1/04_analysis/verify_c13/out_metsim_file.tsv"), sep="\t")

## raw re-derivation from the GEO series matrix
raw <- file.path(SP, "data/features/raw/GSE70353_series_matrix.txt.gz")
L <- readLines(gzfile(raw))
cat("series matrix lines", length(L), "\n")
meta <- L[startsWith(L, "!Sample_characteristics_ch1")]
getf <- function(key) { ln <- meta[grepl(paste0('"', key, ": "), meta, fixed=TRUE)][1]
  x <- strsplit(ln, "\t")[[1]][-1]; gsub('"', "", sub(paste0(key, ": "), "", x, fixed=TRUE)) }
sex <- getf("gender"); bmi <- suppressWarnings(as.numeric(getf("bmi"))); age <- as.numeric(getf("age"))
cat("samples", length(sex), " sex table:"); print(table(sex))
cat("BMI: n non-missing", sum(!is.na(bmi)), " mean", mean(bmi, na.rm=TRUE), " sd", sd(bmi, na.rm=TRUE), " range", range(bmi, na.rm=TRUE), "\n")
i0 <- which(L == "!series_matrix_table_begin"); i1 <- which(L == "!series_matrix_table_end")
X <- fread(text=L[(i0+1):(i1-1)], sep="\t", header=TRUE)
rm(L); gc()
cat("probes", nrow(X), " sample cols", ncol(X)-1, "\n")
p2s <- fread(file.path(SP, "data/features/raw/gpl13667_probe2sym.tsv"), header=FALSE, col.names=c("probe","sym"))
M <- as.matrix(X[, -1]); rownames(M) <- X[[1]]
cat("expression value range", range(M, na.rm=TRUE), " (log2 scale if ~2-15)\n")
ok <- !is.na(bmi)
pr <- p2s[sym %in% six]
res <- rbindlist(lapply(seq_len(nrow(pr)), function(i) {
  y <- M[pr$probe[i], ok]; s <- summary(lm(y ~ bmi[ok]))$coefficients
  s2 <- summary(lm(y ~ bmi[ok] + age[ok]))$coefficients
  data.table(sym=pr$sym[i], probe=pr$probe[i], n=sum(!is.na(y)), beta=s[2,1], p=s[2,4], beta_ageadj=s2[2,1], p_ageadj=s2[2,4],
             beta_per_sd_y=s[2,1]/sd(y), mean_expr=mean(y)) }))
print(res[order(sym)], digits=4)
## gene-level: mean of probes
gm <- rbindlist(lapply(six, function(s) { pp <- pr[sym==s, probe]; y <- colMeans(M[pp, ok, drop=FALSE])
  c1 <- summary(lm(y ~ bmi[ok]))$coefficients
  data.table(sym=s, nprobe=length(pp), beta_probe_mean=c1[2,1], p_probe_mean=c1[2,4]) }))
gm[, file_beta := b$bmi_beta]; gm[, file_p := b$bmi_p]
print(gm, digits=6)
fwrite(res, file.path(SP, "revision_R1/04_analysis/verify_c13/out_metsim_raw_probes.tsv"), sep="\t")
