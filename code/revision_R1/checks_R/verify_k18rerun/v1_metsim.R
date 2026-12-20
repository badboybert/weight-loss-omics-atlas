suppressMessages(library(data.table))
A <- "."; RAW <- "../../data/features/raw"
con <- gzfile(file.path(RAW, "GSE70353_series_matrix.txt.gz"), "rt"); L <- readLines(con); close(con)
ch <- L[startsWith(L, "!Sample_characteristics_ch1")]
cat("characteristics lines:", length(ch), "\n")
chb <- ch[grepl('"bmi: ', ch, fixed = TRUE)]; stopifnot(length(chb) == 1)
v <- strsplit(chb, "\t")[[1]][-1]; cat("bmi field non-bmi entries:", sum(!grepl("bmi: ", v)), "\n")
bmi <- suppressWarnings(as.numeric(gsub('"', "", sub("bmi: ", "", v))))
cat("samples:", length(bmi), "with bmi:", sum(!is.na(bmi)), "range", range(bmi, na.rm = TRUE), "\n")
i0 <- which(L == "!series_matrix_table_begin"); i1 <- which(L == "!series_matrix_table_end")
X <- fread(text = L[(i0 + 1):(i1 - 1)], sep = "\t", header = TRUE, na.strings = c("", "NA", "null", "NaN")); rm(L); gc()
probes <- X[[1]]; Y <- as.matrix(X[, -1]); rm(X)
stopifnot(ncol(Y) == length(bmi)); cat("probes:", nrow(Y), "dup probes:", sum(duplicated(probes)), "\n")
ok <- !is.na(bmi); Y <- Y[, ok]; b <- bmi[ok]; n <- sum(ok)
keep <- rowSums(is.na(Y)) == 0; cat("probes with NA dropped:", sum(!keep), "\n"); Y <- Y[keep, ]; probes <- probes[keep]
bc <- b - mean(b); mu <- rowMeans(Y); Yc <- Y - mu; sxx <- sum(bc^2)
beta <- as.vector(Yc %*% bc) / sxx; rss <- rowSums((Yc - outer(beta, bc))^2); se <- sqrt(rss / (n - 2) / sxx)
p <- 2 * pt(abs(beta / se), n - 2, lower.tail = FALSE)
# spot check with lm
j <- 1234; f <- summary(lm(Y[j, ] ~ b))$coefficients; cat("lm check:", f[2, 1] - beta[j], f[2, 4] - p[j], "\n")
t <- data.table(probe = probes, bmi_beta = beta, bmi_p = p, mean_expr = mu)
m <- fread(file.path(RAW, "gpl13667_probe2sym.tsv"), header = FALSE, sep = "\t", col.names = c("probe", "gene"), na.strings = "", quote = "")
cat("map rows:", nrow(m), "NA gene:", sum(is.na(m$gene)), "dup probes in map:", sum(duplicated(m$probe)), "gene=='NA' etc:", sum(m$gene %in% c("NA","NaN","nan","null","NULL","N/A","n/a","None")), "\n")
m <- m[!is.na(gene) & !is.na(probe) & !grepl("///", gene, fixed = TRUE)]
t <- merge(t, m, by = "probe"); cat("probes with single symbol:", nrow(t), "genes:", uniqueN(t$gene), "\n")
# ties in max mean
tt <- t[, .(nmax = sum(mean_expr == max(mean_expr)), np = .N), by = gene]; cat("genes with tie at max mean:", sum(tt$nmax > 1), " genes with >1 probe:", sum(tt$np > 1), "\n")
setorder(t, -mean_expr, probe); best <- t[!duplicated(gene)]
best[, q_all := p.adjust(bmi_p, "BH")]; best[gene != "---", q_no3 := p.adjust(bmi_p, "BH")]
ref <- fread(file.path(A, "metsim_bmi_reference.tsv"), sep = "\t", quote = "", na.strings = "")
cat("ref rows:", nrow(ref), "dup genes:", sum(duplicated(ref$gene)), "mine:", nrow(best), "\n")
z <- merge(best, ref, by = "gene", suffixes = c(".me", ".ref"), all = TRUE)
cat("unmatched genes:", sum(is.na(z$probe.me) | is.na(z$probe.ref)), "\n")
z <- z[!is.na(probe.me) & !is.na(probe.ref)]
cat("probe differs:", sum(z$probe.me != z$probe.ref), "\n")
cat("max abs diff beta:", max(abs(z$bmi_beta.me - z$bmi_beta.ref)), " max rel diff p:", max(abs(z$bmi_p.me - z$bmi_p.ref) / z$bmi_p.ref), " max rel diff q (BH all rows):", max(abs(z$q_all - z$bmi_q) / z$bmi_q), " q(no ---):", max(abs(z$q_no3 - z$bmi_q) / z$bmi_q, na.rm = TRUE), "\n")
cat("n col unique:", unique(ref$n), " mine n:", n, "\n")
cat("FDR<0.05 all:", sum(best$q_all < 0.05), " without ---:", sum(best$q_no3 < 0.05, na.rm = TRUE), " genes w/o ---:", sum(best$gene != "---"), "\n")
# would the rule differ if min p were used?
setorder(t, bmi_p); bp <- t[!duplicated(gene)]; zz <- merge(best[, .(gene, probe)], bp[, .(gene, probe)], by = "gene"); cat("genes where top-mean probe != min-p probe:", sum(zz$probe.x != zz$probe.y), "\n")
six <- c("ACLY", "ACACA", "FASN", "ELOVL6", "SCD", "LEP")
print(best[match(six, gene), .(gene, probe, bmi_beta, bmi_p, q_all, q_no3, mean_expr)], digits = 8)
print(t[gene %in% six][order(gene, -mean_expr), .(gene, probe, mean_expr, bmi_beta, bmi_p)])
fwrite(best, "verify_k18rerun/my_metsim.tsv", sep = "\t")
