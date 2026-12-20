suppressMessages(library(data.table))
F <- "../../data/features"
L <- readLines(gzfile(file.path(F, "raw/GSE70353_series_matrix.txt.gz")))
ch <- L[startsWith(L, "!Sample_characteristics_ch1")]
ch <- ch[grepl('"bmi: ', ch, fixed=TRUE)]; stopifnot(length(ch) == 1)
bmi <- suppressWarnings(as.numeric(gsub('"|bmi: ', "", strsplit(ch, "\t")[[1]][-1])))
i0 <- which(L == "!series_matrix_table_begin"); i1 <- which(L == "!series_matrix_table_end")
X <- fread(text = L[(i0+1):(i1-1)], sep = "\t", header = TRUE); rm(L)
probes <- X[[1]]; Y <- as.matrix(X[, -1]); rownames(Y) <- probes; stopifnot(ncol(Y) == length(bmi))
cat("samples", ncol(Y), "with BMI", sum(!is.na(bmi)), "probes", nrow(Y), "probes with NA", sum(rowSums(is.na(Y)) > 0), "\n")
cat("BMI summary:", summary(bmi), "\n"); cat("expr range:", range(Y, na.rm=TRUE), "\n")
ok <- !is.na(bmi); Y <- Y[, ok]; b <- bmi[ok]; n <- length(b)
keep <- rowSums(is.na(Y)) == 0; Y <- Y[keep, ]
bc <- b - mean(b); sxx <- sum(bc^2); Yc <- Y - rowMeans(Y)
beta <- as.vector(Yc %*% bc) / sxx; rss <- rowSums((Yc - outer(beta, bc))^2); se <- sqrt(rss / (n - 2) / sxx)
p <- 2 * pt(abs(beta / se), n - 2, lower.tail = FALSE)
# spot-check with lm
j <- which(rownames(Y) == rownames(Y)[1234]); f <- summary(lm(Y[j, ] ~ b))$coefficients[2, ]; stopifnot(abs(f[1] - beta[j]) < 1e-12, abs(f[4] - p[j]) < 1e-12 * max(1, f[4]) + 1e-15)
pr <- data.table(probe = rownames(Y), beta = beta, p = p)
m <- fread(file.path(F, "raw/gpl13667_probe2sym.tsv"), header = FALSE, col.names = c("probe", "gene"), sep = "\t", quote = "", na.strings = "")
cat("map rows", nrow(m), "dup probes", sum(duplicated(m$probe)), "empty", sum(is.na(m$gene) | m$gene == ""), "multi", sum(grepl("///", m$gene)), "\n")
m <- m[!is.na(gene) & gene != ""]
# --- rule of build_metsim_reference.py: single-symbol probes, smallest p per symbol
t1 <- merge(pr, m[!grepl("///", gene)], by = "probe")[order(p)]; new <- t1[!duplicated(gene)]; new[, q := p.adjust(p, "BH")]
cat("REBUILT genes", nrow(new), " FDR<0.05", sum(new$q < 0.05), "\n")
proj <- fread("metsim_bmi_reference.tsv"); mm <- merge(new, proj, by = "gene")
cat("vs project metsim_bmi_reference.tsv: genes", nrow(proj), "matched", nrow(mm), "same probe", sum(mm$probe.x == mm$probe.y), "max|dbeta|", max(abs(mm$beta - mm$bmi_beta)), "max|dq|", max(abs(mm$q - mm$bmi_q)), "\n")
old <- fread(file.path(F, "bmi_axis_transcriptome.tsv")); cat("old rows", nrow(old), "NA rows", sum(!complete.cases(old)), "dup genes", sum(duplicated(old$gene)), "\n")
old <- old[complete.cases(old)][!duplicated(gene)]
sh <- merge(old, new, by = "gene")
cat("old", nrow(old), "shared", nrow(sh), "only old", nrow(old) - nrow(sh), "only new", nrow(new) - nrow(sh), "\n")
cat("identical(1e-9)", mean(abs(sh$bmi_beta - sh$beta) < 1e-9), "n differ", sum(abs(sh$bmi_beta - sh$beta) >= 1e-9), " same sign", mean(sign(sh$bmi_beta) == sign(sh$beta)), " max|d|", max(abs(sh$bmi_beta - sh$beta)), "\n")
cat("old FDR<0.05:", sum(p.adjust(old$bmi_p, "BH") < 0.05), "\n")
# --- what is the old table's rule?
int <- fread(file.path(F, "raw/GSE70353_metsim_adipose_BMI.tsv")); cat("intermediate rows", nrow(int), "dup", sum(duplicated(int$gene)), "lowercase symbols", sum(grepl("[a-z]", int$gene)), "\n")
oi <- merge(old, int, by = "gene"); cat("old genes in intermediate", nrow(oi), "of", nrow(old), " identical beta", sum(abs(oi$bmi_beta.x - oi$bmi_beta.y) < 1e-12), " identical p", sum(abs(oi$bmi_p.x - oi$bmi_p.y) <= 1e-9 * oi$bmi_p.y), "\n")
cat("old genes with lowercase", sum(grepl("[a-z]", old$gene)), " old genes not in intermediate:", head(setdiff(old$gene, int$gene), 10), "\n")
# candidate rules for the intermediate
mk <- function(split, upper, pick) {
  mm <- m; if (split) mm <- mm[, .(gene = trimws(unlist(strsplit(gene, "///", fixed = TRUE)))), by = probe] else mm <- mm[!grepl("///", gene)]
  if (upper) mm[, gene := toupper(gene)]
  t <- merge(pr, mm, by = "probe")
  if (pick == "minp") t <- t[order(p)][!duplicated(gene)]
  if (pick == "maxabsbeta") t <- t[order(-abs(beta))][!duplicated(gene)]
  if (pick == "maxmean") { t[, mu := rowMeans(Y)[match(probe, rownames(Y))]]; t <- t[order(-mu)][!duplicated(gene)] }
  if (pick == "maxvar") { t[, v := apply(Y, 1, var)[match(probe, rownames(Y))]]; t <- t[order(-v)][!duplicated(gene)] }
  if (pick == "first") t <- t[!duplicated(gene)]
  if (pick == "last") t <- t[!duplicated(gene, fromLast = TRUE)]
  if (pick == "mean") t <- t[, .(beta = mean(beta), p = NA_real_), by = gene]
  t }
for (split in c(FALSE, TRUE)) for (upper in c(FALSE, TRUE)) for (pick in c("minp", "maxabsbeta", "maxmean", "maxvar", "first", "last", "mean")) {
  t <- mk(split, upper, pick); x <- merge(int, t, by = "gene")
  cat(sprintf("rule split=%s upper=%s pick=%-10s genes %d | intermediate %d shared %d identical beta %d (%.4f)\n", split, upper, pick, nrow(t), nrow(int), nrow(x), sum(abs(x$bmi_beta - x$beta) < 1e-9), mean(abs(x$bmi_beta - x$beta) < 1e-9))) }
saveRDS(list(pr = pr, m = m, new = new, old = old, int = int, sh = sh), "verify_k09rows/metsim.rds")
fwrite(new, "verify_k09rows/out_metsim_rebuilt.tsv", sep = "\t")
