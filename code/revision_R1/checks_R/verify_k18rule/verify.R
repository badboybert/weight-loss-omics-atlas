suppressMessages({library(data.table); library(readxl)})
A <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
P <- "<PROJECT>/data/proteome"
rd <- function(f) { d <- as.data.frame(fread(f, sep="\t", na.strings=c("","NA","NaN","nan"))); stopifnot(nrow(d)>0); d }
splitkey <- function(d, key, pat) {
  d <- d[!is.na(d[[key]]), , drop=FALSE]
  parts <- strsplit(as.character(d[[key]]), "[|;, ]+")
  out <- d[rep(seq_len(nrow(d)), lengths(parts)), , drop=FALSE]; out[[key]] <- unlist(parts)
  out$src_row <- rep(seq_len(nrow(d)), lengths(parts))
  out[grepl(pat, out[[key]]), , drop=FALSE]
}
UP <- "^[A-Z][A-Z0-9]{5,9}$"; GP <- "^[A-Z][A-Z0-9-]*$"
diag <- list()
one_per <- function(d, name) {            # d: UniProt, z, p
  raw <- d
  d <- d[!is.na(d$UniProt) & !is.na(d$z) & !is.na(d$p), ]
  e <- splitkey(d, "UniProt", UP)
  n <- table(e$UniProt); multi <- names(n)[n > 1]
  k <- e[!(e$UniProt %in% multi), ]; k$q <- p.adjust(k$p, "BH"); rownames(k) <- k$UniProt
  # diagnostics: accessions whose multiplicity is hidden by NA rows
  eraw <- splitkey(raw[!is.na(raw$UniProt), ], "UniProt", UP); nr <- table(eraw$UniProt)
  hidden <- intersect(names(nr)[nr > 1], k$UniProt)
  ex <- e[e$UniProt %in% multi, ]
  diag[[name]] <<- data.frame(panel=name, rows_in=nrow(raw), rows_na_dropped=nrow(raw)-nrow(d), exploded_valid=nrow(e),
     multi_accessions=length(multi), assay_rows_excluded=nrow(ex), kept=nrow(k), kept_but_multi_in_raw=length(hidden),
     rows_multi_accession=sum(grepl("[|;, ]", d$UniProt)), same_acc_twice_in_row=sum(duplicated(e[,c("src_row","UniProt")])),
     share_p05_excluded_rows=mean(ex$p < 0.05), share_p05_kept=mean(k$p < 0.05),
     medabsz_excluded=median(abs(ex$z)), medabsz_kept=median(abs(k$z)))
  k
}
pub <- function(f, name) { t <- rd(file.path(P, f)); one_per(data.frame(UniProt=t$UniProt, z=t$rev_beta/t$rev_se, p=t$rev_p, stringsAsFactors=FALSE), name) }
xf <- file.path(P, "raw", "yousri_tables_s003.xlsx")
x0 <- as.data.frame(read_excel(xf, sheet="Supplementary_Table1", col_names=FALSE, col_types="text", .name_repair="minimal"))
x <- x0[, 1:18]; x <- x[!is.na(x[[1]]) & !is.na(suppressWarnings(as.numeric(x[[11]]))), ]
cat("yousri rows:", nrow(x), "\n"); stopifnot(nrow(x) == 1297)
ann <- as.data.frame(read_excel(xf, sheet="Annotation", skip=1)); stopifnot(!anyDuplicated(ann$Protein), all(c("UniProt","EntrezGeneSymbol") %in% names(ann)))
cat("yousri proteins without annotation:", sum(!(x[[1]] %in% ann$Protein)), "\n")
m <- match(x[[1]], ann$Protein); num <- function(c0) as.numeric(x[[c0 + 1]])
yo <- function(c, name) one_per(data.frame(UniProt=ann$UniProt[m], z=num(c+1), p=num(c+2), stringsAsFactors=FALSE), name)
PAN <- list(bbs=pub("reversal_olink_bbs.tsv","bbs"), yousri_2y=yo(12,"yousri_2y"), yousri_12y=yo(9,"yousri_12y"),
            ms=pub("bariatric_ms_proteome_reversal.tsv","ms"), direct=pub("reversal_somascan_direct.tsv","direct"),
            step1=pub("step_semaglutide_proteome_reversal.tsv","step1"))
cat("\n== Q6 diagnostics\n"); print(do.call(rbind, diag), row.names=FALSE)
# Q2
mine <- do.call(rbind, lapply(names(PAN), function(k) { t <- PAN[[k]]; data.frame(panel=k, proteins=nrow(t), changed_fdr05=sum(t$q<0.05), up=sum(t$q<0.05 & t$z>0), down=sum(t$q<0.05 & t$z<0)) }))
f <- rd(file.path(A, "p9_panels.tsv")); cat("\n== Q2 mine\n"); print(mine, row.names=FALSE)
cat("Q2 identical to file:", isTRUE(all.equal(mine, f[, names(mine)], check.attributes=FALSE)), "\n")
# Q3
pr <- rd(file.path(A, "p9_pairs.tsv")); stopifnot(nrow(pr) == 30); res <- NULL
for (i in seq_len(nrow(pr))) { a <- pr$discovery[i]; b <- pr$replication[i]; ta <- PAN[[a]]; tb <- PAN[[b]]
  sh <- intersect(ta$UniProt, tb$UniProt); Aa <- ta[sh, ]; Bb <- tb[sh, ]; disc <- Aa$q < 0.05; same <- sign(Aa$z) == sign(Bb$z)
  res <- rbind(res, data.frame(discovery=a, replication=b, shared=length(sh), rho=cor(Aa$z, Bb$z, method="spearman"), k=sum(disc),
     same_sign=mean(same[disc]), same_sign_p05=mean((same & Bb$p < 0.05)[disc]))) }
cmp <- cbind(res, f_shared=pr$shared_proteins, f_rho=pr$rho, f_k=pr$k_discovery_fdr05, f_same=pr$same_sign, f_same05=pr$same_sign_p05)
cmp$diff <- with(cmp, shared!=f_shared | abs(rho-f_rho)>1e-9 | k!=f_k | abs(same_sign-f_same)>1e-9 | abs(same_sign_p05-f_same05)>1e-9)
cat("\n== Q3 (30 pairs), rows differing:", sum(cmp$diff), "; distinct ordered pairs:", nrow(unique(pr[,1:2])), "\n")
print(format(cmp[, c("discovery","replication","shared","rho","k","same_sign","diff")], digits=4), row.names=FALSE)
w <- c("bbs","yousri_2y"); bt <- c("direct","step1")
e8 <- cmp[(cmp$discovery %in% w & cmp$replication %in% bt) | (cmp$discovery %in% bt & cmp$replication %in% w), ]
cat("eight cross-design pairs n=", nrow(e8), " same_sign min=", min(e8$same_sign), " max=", max(e8$same_sign), "\n")
print(e8[which.min(e8$same_sign), 1:6]); print(e8[which.max(e8$same_sign), 1:6])
# Q4
ax <- rd(file.path(A, "..", "..", "results", "bmi_axis_proteome.tsv")); cat("\n== Q4 ref rows", nrow(ax), "dup UniProt", anyDuplicated(ax$UniProt), "NA p", sum(is.na(ax$bmi_p)), "\n")
ax <- ax[!is.na(ax$bmi_p) & ax$bmi_p < 0.05, ]; cat("ref p<0.05:", nrow(ax), " zero beta:", sum(ax$bmi_beta == 0), "\n")
p15 <- rd(file.path(A, "p15_direction.tsv"))[1:6, ]
q4 <- do.call(rbind, lapply(names(PAN), function(k) { t <- PAN[[k]]; s <- t[t$q < 0.05 & t$UniProt %in% ax$UniProt, ]
  opp <- sign(s$z) != sign(ax$bmi_beta[match(s$UniProt, ax$UniProt)]); data.frame(panel=k, with_reference=nrow(s), opposite=sum(opp), share=mean(opp), binom_p=binom.test(sum(opp), nrow(s))$p.value) }))
q4$f_with <- p15$with_reference; q4$f_opp <- p15$opposite_to_bmi; q4$f_p <- p15$binomial_p_vs_half; q4$file_set <- substr(p15$set, 1, 45); print(q4, row.names=FALSE)
# Q5
core <- rd(file.path(A, "p13_core_genes.tsv")); cat("\n== Q5 core genes:", nrow(core), "dup", anyDuplicated(core$gene), "\n")
gl <- lapply(c("gse84046","gse141221","gse43471","gse77962"), function(p) rd(file.path(A, "effects", paste0(p, "_adipose__baseline_to_end.tsv")))$gene)
U4 <- Reduce(intersect, gl); cat("U4 PROXY (genes in the four effects tables, not the parquet index):", length(U4), " core in U4:", sum(core$gene %in% U4), "\n")
u12 <- fread(file.path(A, "p12_universe.txt"))$gene; cat("p12_universe:", length(u12), " setequal U4:", setequal(u12, U4), "\n")
per_gene <- function(d, name) { n0 <- nrow(d); d <- d[!is.na(d$gene) & !is.na(d$effect) & !is.na(d$p), ]; e <- splitkey(d, "gene", GP)
  n <- table(e$gene); multi <- names(n)[n > 1]; k <- e[!(e$gene %in% multi), ]
  cat(sprintf("  %-10s rows %d, na-dropped %d, valid symbols %d, multi-assay genes %d, kept %d\n", name, n0, n0-nrow(d), nrow(e), length(multi), nrow(k))); k }
pubg <- function(f, name) { t <- rd(file.path(P, f)); p1 <- t$rev_p; p1[is.na(p1)] <- 1
  per_gene(data.frame(gene=t$gene, effect=t$rev_beta, p=t$rev_p, q=p.adjust(p1, "BH"), stringsAsFactors=FALSE), name) }
yg <- function(c, name) { n <- num(c); t <- num(c+1); p <- num(c+2); per_gene(data.frame(gene=ann$EntrezGeneSymbol[m], effect=t/sqrt(n), p=p, q=p.adjust(p, "BH"), stringsAsFactors=FALSE), name) }
PG <- list(bbs_olink=pubg("reversal_olink_bbs.tsv","bbs"), yousri_2y=yg(12,"yousri_2y"), yousri_12y=yg(9,"yousri_12y"),
           direct=pubg("reversal_somascan_direct.tsv","direct"), step1=pubg("step_semaglutide_proteome_reversal.tsv","step1"))
s13 <- rd(file.path(A, "p13b_summary.tsv"))[1:5, ]
q5 <- do.call(rbind, lapply(names(PG), function(k) { t <- PG[[k]]; t <- t[t$gene %in% U4, ]; isc <- t$gene %in% core$gene; sig <- t$q < 0.05
  qa <- p.adjust(t$p, "BH") < 0.05   # alternative: BH after exclusion+universe (NOT what the script does)
  data.frame(panel=k, measured=nrow(t), core=sum(isc), core_sig=sum(isc & sig), non=sum(!isc), non_sig=sum(!isc & sig),
    fisher=fisher.test(matrix(c(sum(isc&sig), sum(!isc&sig), sum(isc&!sig), sum(!isc&!sig)), 2))$p.value, core_sig_BHafter=sum(isc & qa), non_sig_BHafter=sum(!isc & qa)) }))
q5 <- cbind(q5, f_meas=s13$genes_measured_in_universe, f_core=s13$core_measured, f_csig=s13$core_fdr05, f_non=s13$noncore_measured, f_nsig=s13$noncore_fdr05, f_fisher=s13$fisher_p_core_vs_noncore_fdr05)
print(q5, row.names=FALSE)
# order-invariance: shuffle rows, recompute panel counts
set.seed(1); t <- rd(file.path(P, "reversal_somascan_direct.tsv")); t <- t[sample(nrow(t)), ]
k2 <- one_per(data.frame(UniProt=t$UniProt, z=t$rev_beta/t$rev_se, p=t$rev_p, stringsAsFactors=FALSE), "direct_shuffled")
cat("\nshuffle direct: same kept set:", setequal(k2$UniProt, PAN$direct$UniProt), " same n sig:", sum(k2$q<0.05) == sum(PAN$direct$q<0.05), "\n")
for (f in c("reversal_olink_bbs.tsv","reversal_somascan_direct.tsv","step_semaglutide_proteome_reversal.tsv","bariatric_ms_proteome_reversal.tsv")) { t <- rd(file.path(P, f)); cat(f, "sorted by p:", !is.unsorted(t$rev_p, na.rm=TRUE), " NA p:", sum(is.na(t$rev_p)), " NA se/beta:", sum(is.na(t$rev_se)|is.na(t$rev_beta)), " se==0:", sum(t$rev_se==0, na.rm=TRUE), " NA UniProt:", sum(is.na(t$UniProt)), " NA gene:", sum(is.na(t$gene)), "\n") }
