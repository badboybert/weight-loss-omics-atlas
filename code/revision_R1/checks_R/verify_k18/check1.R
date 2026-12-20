# verify_k18: independent recomputation (R). Reads only; writes nothing.
args <- commandArgs(trailingOnly = TRUE)
SP <- args[1]  # signature-pivot folder
A <- file.path(SP, "revision_R1", "04_analysis")
PR <- file.path(dirname(SP), "data", "proteome")
rd <- function(f) read.delim(f, sep = "\t", quote = "", check.names = FALSE, stringsAsFactors = FALSE)

cat("== a) are the proteome files sorted by p, and is 'first listed' = 'smallest p' for duplicated UniProt?\n")
for (f in c("reversal_olink_bbs.tsv", "reversal_somascan_direct.tsv", "step_semaglutide_proteome_reversal.tsv", "bariatric_ms_proteome_reversal.tsv")) {
  t <- rd(file.path(PR, f)); t <- t[!is.na(t$UniProt) & !is.na(t$rev_p) & !is.na(t$rev_beta), ]
  srt <- !is.unsorted(t$rev_p)
  dup <- unique(t$UniProt[duplicated(t$UniProt)])
  first_is_min <- vapply(dup, function(u) { x <- t$rev_p[t$UniProt == u]; x[1] == min(x) }, logical(1))
  cat(sprintf("%s: rows %d; sorted ascending by rev_p: %s; UniProt strings duplicated: %d; first-listed is smallest-p in %d of them\n",
              f, nrow(t), srt, length(dup), sum(first_is_min)))
}

cat("\n== b) METSIM reference and the core\n")
m <- rd(file.path(A, "metsim_bmi_reference.tsv")); m <- m[!is.na(m$bmi_beta) & !is.na(m$bmi_p) & m$gene != "---", ]
m <- m[!duplicated(m$gene), ]; m$q <- p.adjust(m$bmi_p, "BH"); g <- m[m$q < 0.05, ]
cat("reference genes", nrow(m), "at FDR<0.05", nrow(g), "; share positive among FDR<0.05", round(mean(g$bmi_beta > 0), 4), "\n")
core <- rd(file.path(A, "p13_core_genes.tsv")); cat("core", nrow(core), table(core$direction), " all four:", sum(core$n_panels_sig_same_sign == 4), "\n")
s <- ifelse(core$direction == "up", 1, -1); names(s) <- core$gene
k <- names(s) %in% g$gene; b <- g$bmi_beta[match(names(s)[k], g$gene)]
opp <- s[k] != sign(b)
cat(sprintf("core with reference %d; opposite %d (%.4f)\n", sum(k), sum(opp), mean(opp)))
pa <- mean(s[k] > 0); pb <- mean(g$bmi_beta > 0); cat("chance opposite, core:", round(pa * (1 - pb) + (1 - pa) * pb, 4), "\n")
gm <- readLines(file.path(A, "gene_sets", "Reactome_Pathways_2024.gmt"), encoding = "UTF-8")
fa <- strsplit(gm[startsWith(gm, "Fatty Acid Metabolism\t")], "\t")[[1]][-(1:2)]
cf <- core[core$gene %in% fa, ]; cat("core genes in Reactome FA metabolism:", nrow(cf), table(cf$direction), "\n")
fell <- cf[cf$direction == "down", ]; cat("fell:", nrow(fell), " SCD/FADS1/FADS2 in the fell set:", c("SCD", "FADS1", "FADS2") %in% fell$gene, "\n")
r <- fell[fell$gene %in% g$gene, ]; bb <- g$bmi_beta[match(r$gene, g$gene)]
cat(sprintf("FELL FA genes with a METSIM association (FDR<0.05): %d; opposite to BMI (beta>0): %d; with BMI (beta<0): %d\n", nrow(r), sum(bb > 0), sum(bb < 0)))
cat("genes with it (beta<0):", r$gene[bb < 0], "\n genes opposite:", r$gene[bb > 0], "\n without reference:", setdiff(fell$gene, r$gene), "\n")
cat("opposite after bypass among the 25 (d_bypass_2y > 0):", sum(fell$d_bypass_2y > 0, na.rm = TRUE), ":", fell$gene[which(fell$d_bypass_2y > 0)], "\n")
cat(" of which q<0.05:", sum(fell$d_bypass_2y > 0 & fell$q_bypass_2y < 0.05, na.rm = TRUE), "\n")
cat("core measured in bypass:", sum(!is.na(core$d_bypass_2y)), "; same sign:", sum(sign(core$d_bypass_2y) == s, na.rm = TRUE),
    "; same sign q<0.05:", sum(sign(core$d_bypass_2y) == s & core$q_bypass_2y < 0.05, na.rm = TRUE),
    "; opposite q<0.05:", sum(sign(core$d_bypass_2y) != s & core$q_bypass_2y < 0.05, na.rm = TRUE), "\n")
cat("LEP in core:", "LEP" %in% core$gene, if ("LEP" %in% core$gene) paste(core$direction[core$gene == "LEP"], core$n_panels_sig_same_sign[core$gene == "LEP"]), "\n")
rp <- grepl("^(RPL|RPS|RPLP|RPSA)", core$gene) & core$direction == "up"; cat("rising core ribosomal by symbol:", sum(rp), "\n")
for (e in c("ACLY", "ACACA", "FASN", "ELOVL6", "SCD", "LEP")) cat(e, signif(m$bmi_beta[m$gene == e], 3), signif(m$q[m$gene == e], 2), "\n")

cat("\n== c) bypass-changed genes vs METSIM\n")
by <- rd(file.path(A, "effects", "gse199063_adipose__baseline_to_end.tsv")); uni <- readLines(file.path(A, "p12_universe.txt"))[-1]
by <- by[by$gene %in% uni, ]; by$q2 <- p.adjust(by$p, "BH"); cat("universe", length(uni), "bypass genes in it", nrow(by), "FDR<0.05", sum(by$q2 < 0.05), "\n")
bs <- by[by$q2 < 0.05 & by$gene %in% g$gene, ]; o <- sign(bs$mean_change) != sign(g$bmi_beta[match(bs$gene, g$gene)])
cat(sprintf("with reference %d; opposite %d (%.4f)\n", nrow(bs), sum(o), mean(o)))
pa <- mean(bs$mean_change > 0); cat("chance opposite, bypass:", round(pa * (1 - pb) + (1 - pa) * pb, 4), "\n")

cat("\n== d) percentages from counts\n")
pc <- function(a, b) sprintf("%d/%d = %.1f%%", a, b, 100 * a / b)
cat(pc(338, 419), pc(317, 388), pc(3665, 3876), pc(3278, 3424), pc(66, 235), pc(711, 4075), pc(20, 59), pc(242, 965), pc(52, 161), pc(652, 2635), pc(35, 52), pc(547, 824), pc(730, 866), sep = "\n")
cat("15+22+3+3 =", 15 + 22 + 3 + 3, "; 397+747 =", 397 + 747, "; 107+52 =", 107 + 52, "\n")
cat("chance product, adipose 4:", prod(c(.4788, .6723, .503, .5734)) + prod(1 - c(.4788, .6723, .503, .5734)), "; methylome 3:", prod(c(.5019, .5345, .4615)) + prod(1 - c(.5019, .5345, .4615)), "\n")
cat("t5 97.5 =", qt(.975, 5), "\n")
s6 <- rd(file.path(A, "p6v2_per_panel.tsv"))
for (a in c("baseline_expression", "tissue_specificity_tau", "druggable", "is_tf")) { x <- s6$coef[s6$annotation == a]; mm <- mean(x); sd_ <- sd(x); t5 <- qt(.975, 5)
  cat(sprintf("%s: n %d mean %.3f CI %.3f to %.3f PI %.3f to %.3f\n", a, length(x), mm, mm - t5 * sd_ / sqrt(6), mm + t5 * sd_ / sqrt(6), mm - t5 * sd_ * sqrt(1 + 1 / 6), mm + t5 * sd_ * sqrt(1 + 1 / 6))) }
