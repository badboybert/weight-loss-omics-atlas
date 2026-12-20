suppressMessages({library(readxl)})
A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
ROOT <- "<PROJECT>"; PR <- file.path(ROOT, "data/proteome"); V <- file.path(A04, "verify_c12")
rd <- function(f) read.delim(f, quote = "", stringsAsFactors = FALSE, check.names = FALSE)
one_per <- function(df) { df <- df[!is.na(df$UniProt) & df$UniProt != "" & !is.na(df$z) & !is.na(df$p), ]
  sp <- strsplit(as.character(df$UniProt), "[|;, ]+"); n <- lengths(sp); e <- df[rep(seq_len(nrow(df)), n), ]; e$UniProt <- unlist(sp); e$multi <- rep(n, n)
  e <- e[grepl("^[A-Z][A-Z0-9]{5,9}$", e$UniProt), ]; e <- e[order(e$p), ]; tie <- sum(duplicated(e[, c("UniProt", "p")]) & !duplicated(e[, c("UniProt","p","z")]))
  e <- e[!duplicated(e$UniProt), ]; rownames(e) <- e$UniProt; e$q <- p.adjust(e$p, "BH"); attr(e, "tie") <- tie; e }
pub <- function(f) { t <- rd(file.path(PR, f)); t$z <- t$rev_beta / t$rev_se; t$p <- t$rev_p; cat(sprintf("%s rows %d; UniProt NA/empty %d; multi-UniProt rows %d; dup UniProt rows %d; se<=0 %d; max|2*pnorm(-|z|) - p| on log10 scale: %.3f (median %.4f)\n", f, nrow(t),
    sum(is.na(t$UniProt) | t$UniProt == ""), sum(grepl("[|;, ]", t$UniProt)), sum(duplicated(t$UniProt)), sum(t$rev_se <= 0, na.rm = TRUE),
    max(abs(log10(2 * pnorm(-abs(t$z))) - log10(t$p))[is.finite(log10(t$p)) & t$p > 1e-300], na.rm = TRUE), median(abs(log10(2 * pnorm(-abs(t$z))) - log10(t$p)), na.rm = TRUE)))
  one_per(t[, c("UniProt", "gene", "z", "p")]) }
xf <- file.path(PR, "raw/yousri_tables_s003.xlsx"); print(excel_sheets(xf))
x0 <- as.data.frame(suppressMessages(read_excel(xf, sheet = "Supplementary_Table1", col_names = FALSE, range = cell_limits(c(1, 1), c(NA, 18)), col_types = "text")))
cat("Yousri header rows:\n"); print(t(x0[1:4, ])); 
x <- x0[-(1:3), ]; num <- function(v) suppressWarnings(as.numeric(v)); x <- x[!is.na(x[[1]]) & !is.na(num(x[[11]])), ]; cat("yousri rows", nrow(x), "\n"); stopifnot(nrow(x) == 1297)
an0 <- as.data.frame(suppressMessages(read_excel(xf, sheet = "Annotation", col_names = FALSE, col_types = "text"))); cat("Annotation first rows:\n"); print(an0[1:3, 1:min(8, ncol(an0))])
hdr <- as.character(an0[2, ]); an <- an0[-(1:2), ]; names(an) <- hdr; stopifnot(!any(duplicated(an$Protein[an$Protein %in% x[[1]]])))
i <- match(x[[1]], an$Protein); cat("yousri proteins without annotation row:", sum(is.na(i)), "\n")
yo <- function(c0) one_per(data.frame(UniProt = an$UniProt[i], gene = an$EntrezGeneSymbol[i], z = num(x[[c0 + 2]]), p = num(x[[c0 + 3]]), stringsAsFactors = FALSE))   # python col c -> R col c+1
# consistency of t and p in Yousri: p = 2*pt(-|t|, n-1)?
for (c0 in c(9, 12)) { n <- num(x[[c0 + 1]]); t <- num(x[[c0 + 2]]); p <- num(x[[c0 + 3]]); cat(sprintf("yousri python col %d: n range %g-%g; t range %.1f..%.1f; median |log10 p_from_t - log10 p| %.4f; share t>0 %.3f\n", c0, min(n), max(n), min(t), max(t), median(abs(log10(2 * pt(-abs(t), n - 1)) - log10(p)), na.rm = TRUE), mean(t > 0))) }
PAN <- list(bbs = pub("reversal_olink_bbs.tsv"), yousri_2y = yo(12), yousri_12y = yo(9), ms = pub("bariatric_ms_proteome_reversal.tsv"), direct = pub("reversal_somascan_direct.tsv"), step1 = pub("step_semaglutide_proteome_reversal.tsv"))
cat("tie risk (same UniProt, same p, different z):", sapply(PAN, attr, "tie"), "\n")
## sign convention markers
mk <- c("LEP", "ADIPOQ", "CRP", "SHBG", "IGFBP1", "IGFBP2", "INS", "FABP4", "APOM", "GHR", "SERPINE1")
cat("\nSign markers (z; expected after weight loss: LEP -, ADIPOQ +, CRP -, SHBG +, IGFBP1/2 +, FABP4 -, APOM +, GHR -, SERPINE1 -)\n")
M <- sapply(PAN, function(t) sapply(mk, function(g) { w <- which(t$gene == g); if (length(w)) round(t$z[w[1]], 1) else NA })); print(M)
## p9_panels
mine <- do.call(rbind, lapply(names(PAN), function(k) { t <- PAN[[k]]; data.frame(panel = k, proteins = nrow(t), changed_fdr05 = sum(t$q < 0.05), up = sum(t$q < 0.05 & t$z > 0), down = sum(t$q < 0.05 & t$z < 0)) }))
f <- rd(file.path(A04, "p9_panels.tsv")); cat("\np9_panels mine vs file\n"); print(cbind(mine, file = f[, c("proteins", "changed_fdr05", "up", "down")])); cat("p9_panels identical:", all(mine[, -1] == f[, c("proteins", "changed_fdr05", "up", "down")]), "\n")
## p9_pairs
rows <- NULL
for (a in names(PAN)) for (b in names(PAN)) if (a != b) { ta <- PAN[[a]]; tb <- PAN[[b]]; sh <- intersect(rownames(ta), rownames(tb)); A <- ta[sh, ]; B <- tb[sh, ]; disc <- A$q < 0.05; same <- sign(A$z) == sign(B$z)
  pu <- mean(B$z > 0); pa <- mean(A$z[disc] > 0)
  # alternative chance: same-sign share among ALL shared proteins and among non-discovery proteins
  rows <- rbind(rows, data.frame(discovery = a, replication = b, shared_proteins = length(sh), rho = cor(A$z, B$z, method = "spearman"), k_discovery_fdr05 = sum(disc), same_sign = mean(same[disc]), same_sign_p05 = mean((same & B$p < 0.05)[disc]),
     chance_same_sign = pa * pu + (1 - pa) * (1 - pu), same_all = mean(same), same_nondisc = mean(same[!disc]), binom_p = if (sum(disc)) binom.test(sum(same[disc]), sum(disc), pa * pu + (1 - pa) * (1 - pu))$p.value else NA, stringsAsFactors = FALSE)) }
f <- rd(file.path(A04, "p9_pairs.tsv")); stopifnot(identical(paste(f$discovery, f$replication), paste(rows$discovery, rows$replication)))
for (c in c("shared_proteins", "rho", "k_discovery_fdr05", "same_sign", "same_sign_p05", "chance_same_sign")) cat(sprintf("p9_pairs %-20s max abs diff %.3g\n", c, max(abs(rows[[c]] - f[[c]]))))
op <- options(width = 250); print(cbind(rows[, 1:2], round(rows[, -(1:2)], 3)), row.names = FALSE)
write.table(rows, file.path(V, "p9_pairs_mine.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("range of same_sign over 30 ordered pairs:", range(rows$same_sign), " excluding ms-as-discovery:", range(rows$same_sign[rows$discovery != "ms"]), "\n")
## overlap of assay platform: multi-UniProt rows contributions
for (k in names(PAN)) cat(k, "rows from multi-protein assays:", sum(PAN[[k]]$multi > 1), "\n")
saveRDS(PAN, file.path(V, "PAN.rds"))

## ---------------- P15
ax0 <- rd(file.path(ROOT, "signature-pivot/results/bmi_axis_proteome.tsv")); cat("\nbmi_axis_proteome rows", nrow(ax0), " dup UniProt", sum(duplicated(ax0$UniProt)), " p<0.05:", sum(ax0$bmi_p < 0.05), " of which beta>0:", sum(ax0$bmi_p < 0.05 & ax0$bmi_beta > 0), " sign_consistent FALSE among p<.05:", sum(ax0$bmi_p < 0.05 & ax0$sign_consistent != "True"), " n_aptamers>1 among p<.05:", sum(ax0$bmi_p < .05 & ax0$n_aptamers > 1), "\n")
cat("all rows beta>0 share:", mean(ax0$bmi_beta > 0), " BH<0.05 over file:", sum(p.adjust(ax0$bmi_p, "BH") < 0.05), "\n")
gm <- unique(do.call(rbind, lapply(PAN, function(t) t[, c("UniProt", "gene")]))); 
cat("Reference direction markers (bmi_beta, p):\n"); for (g in c("LEP", "ADIPOQ", "CRP", "SHBG", "IGFBP1", "IGFBP2", "FABP4", "APOM", "GHR", "SERPINE1", "INHBE", "NCAN")) { u <- unique(gm$UniProt[gm$gene == g]); w <- ax0[ax0$UniProt %in% u, ]; if (nrow(w)) cat(sprintf("  %-8s %s beta %+.3f p %.2g\n", g, w$UniProt[1], w$bmi_beta[1], w$bmi_p[1])) else cat("  ", g, "not in reference\n") }
ax <- ax0[ax0$bmi_p < 0.05, ]; rownames(ax) <- ax$UniProt
out <- NULL
for (k in names(PAN)) { t <- PAN[[k]]; s <- t[t$q < 0.05 & rownames(t) %in% ax$UniProt, ]; b <- ax[rownames(s), "bmi_beta"]; opp <- sign(s$z) != sign(b)
  # calibration: all measured proteins with a p<0.05 reference (not only changed), and margins-based chance among changed
  al <- t[rownames(t) %in% ax$UniProt, ]; ba <- ax[rownames(al), "bmi_beta"]; pz <- mean(s$z > 0); pb <- mean(b > 0)
  # no reference threshold: all changed proteins with any reference row
  s2 <- t[t$q < 0.05 & rownames(t) %in% ax0$UniProt, ]; b2 <- ax0$bmi_beta[match(rownames(s2), ax0$UniProt)]
  # not-changed proteins with p<.05 ref
  nc <- t[t$q >= 0.05 & rownames(t) %in% ax$UniProt, ]; bn <- ax[rownames(nc), "bmi_beta"]
  out <- rbind(out, data.frame(panel = k, with_reference = nrow(s), opposite = sum(opp), share = mean(opp), chance_margins = pz * (1 - pb) + (1 - pz) * pb, share_up_changed = pz, share_refpos = pb,
     all_measured_withref = nrow(al), opp_all_measured = mean(sign(al$z) != sign(ba)), opp_notchanged = mean(sign(nc$z) != sign(bn)), changed_anyref_n = nrow(s2), opp_changed_anyref = mean(sign(s2$z) != sign(b2)), rho_z_beta_allref = cor(t$z[match(intersect(rownames(t), ax0$UniProt), rownames(t))], ax0$bmi_beta[match(intersect(rownames(t), ax0$UniProt), ax0$UniProt)], method = "spearman"))) }
f <- rd(file.path(A04, "p15_direction.tsv")); cat("\nP15 plasma: mine vs file with_reference/opposite identical:", all(out$with_reference == f$with_reference[1:6]) && all(out$opposite == f$opposite_to_bmi[1:6]), "\n"); print(cbind(out[, 1], round(out[, -1], 3)), row.names = FALSE)
## adipose
g0 <- rd(file.path(ROOT, "signature-pivot/data/features/bmi_axis_transcriptome.tsv")); cat("\nMETSIM file rows", nrow(g0), " NA rows", sum(!complete.cases(g0)), " dup genes", sum(duplicated(g0$gene)), "\n")
g <- g0[complete.cases(g0), ]; g <- g[!duplicated(g$gene), ]; g$q <- p.adjust(g$bmi_p, "BH"); cat("METSIM genes", nrow(g), " FDR<0.05:", sum(g$q < 0.05), " of which beta>0:", sum(g$q < .05 & g$bmi_beta > 0), "\n")
cat("METSIM markers (beta, q): "); for (m in c("LEP", "ADIPOQ", "SCD", "FASN", "SFRP4", "SPP1", "CD68", "TREM2", "SLC2A4", "ELOVL6", "ACACA")) { w <- g[g$gene == m, ]; if (nrow(w)) cat(sprintf("%s %+.4f q=%.1e | ", m, w$bmi_beta, w$q)) }; cat("\n")
rownames(g) <- g$gene; gs <- g[g$q < 0.05, ]
core <- rd(file.path(A04, "p13_core_genes.tsv")); cs <- setNames(ifelse(core$direction == "up", 1, -1), core$gene); cat("core genes", length(cs), " up", sum(cs > 0), " down", sum(cs < 0), "\n")
adi <- function(s, lab) { s <- s[names(s) %in% gs$gene]; b <- sign(gs[names(s), "bmi_beta"]); opp <- s != b; pz <- mean(s > 0); pb <- mean(b > 0)
  cat(sprintf("%-55s with_ref %d opposite %d share %.4f | chance from margins %.3f (share up %.3f, ref positive %.3f) | 2x2: up&ref+ %d up&ref- %d down&ref+ %d down&ref- %d\n", lab, length(s), sum(opp), mean(opp), pz * (1 - pb) + (1 - pz) * pb, pz, pb, sum(s > 0 & b > 0), sum(s > 0 & b < 0), sum(s < 0 & b > 0), sum(s < 0 & b < 0))); invisible(opp) }
adi(cs, "adipose core genes")
L <- readLines(file.path(A04, "gene_sets/Reactome_Pathways_2024.gmt"), encoding = "UTF-8", warn = FALSE); w <- which(startsWith(L, "Fatty Acid Metabolism\t")); cat("Reactome lines starting 'Fatty Acid Metabolism<TAB>':", length(w), "\n"); fa <- strsplit(L[w[1]], "\t")[[1]][-(1:2)]
o <- adi(cs[names(cs) %in% fa], "core, fatty-acid-metabolism"); ff <- cs[names(cs) %in% fa & names(cs) %in% gs$gene]; print(data.frame(gene = names(ff), diet = ff, bmi_beta = round(gs[names(ff), "bmi_beta"], 4), opposite = ff != sign(gs[names(ff), "bmi_beta"])), row.names = FALSE)
cat("core FA genes total", sum(names(cs) %in% fa), " core excluding FA: "); adi(cs[!names(cs) %in% fa], "core excl FA")
by <- rd(file.path(A04, "effects/gse199063_adipose__baseline_to_end.tsv")); uni <- readLines(file.path(A04, "p12_universe.txt"))[-1]; by <- by[by$gene %in% uni, ]; by$qq <- p.adjust(by$p, "BH"); cat("bypass genes in universe", nrow(by), " FDR<.05:", sum(by$qq < .05), "\n")
bs <- setNames(sign(by$mean_change[by$qq < .05]), by$gene[by$qq < .05]); adi(bs, "adipose genes changed 2 y after bypass (universe)")
# sensitivity: no selection on reference significance; all genes (not only changed)
ball <- setNames(sign(by$mean_change), by$gene); ii <- intersect(names(ball), g$gene); cat(sprintf("bypass, ALL universe genes vs ALL METSIM genes (no selection): n %d opposite %.3f ; changed vs all METSIM (no ref threshold): n %d opposite %.3f ; not changed vs METSIM FDR<.05: n %d opp %.3f; spearman d vs beta %.3f\n",
  length(ii), mean(ball[ii] != sign(g[ii, "bmi_beta"])), sum(names(bs) %in% g$gene), mean(bs[names(bs) %in% g$gene] != sign(g[names(bs)[names(bs) %in% g$gene], "bmi_beta"])), sum(by$qq >= .05 & by$gene %in% gs$gene), mean(sign(by$mean_change[by$qq >= .05 & by$gene %in% gs$gene]) != sign(gs[by$gene[by$qq >= .05 & by$gene %in% gs$gene], "bmi_beta"])), cor(by$mean_change[match(ii, by$gene)] / by$sd_change[match(ii, by$gene)], g[ii, "bmi_beta"], method = "spearman")))
ci <- intersect(names(cs), g$gene); cat(sprintf("core vs ALL METSIM genes (no ref threshold): n %d opposite %.3f\n", length(ci), mean(cs[ci] != sign(g[ci, "bmi_beta"]))))
print(f[7:9, c("with_reference", "opposite_to_bmi", "share")])
