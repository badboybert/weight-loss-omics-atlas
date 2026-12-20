suppressMessages({library(data.table); library(readxl)})
A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"; V <- file.path(A04, "verify_c12"); ROOT <- "<PROJECT>"
rd <- function(f) read.delim(f, quote = "", stringsAsFactors = FALSE, check.names = FALSE)
reg <- rd(file.path(A04, "../03_ledger/REGISTRY.tsv")); cat("REGISTRY rows", nrow(reg), "; by source:"); print(table(reg$source, reg$layer))
REB <- list("liver_table (GSE83452)" = c("gse83452_liver", baseline_to_end = "baseline to post (both routes)", baseline_to_end_diet = "diet route", baseline_to_end_surgery = "surgery route"),
  "adipose_table (GSE84046)" = c("gse84046_adipose", baseline_to_end = "baseline to end of diet"),
  "gse141221_adipose_table" = c("gse141221_adipose", baseline_to_end = "baseline to end of diet", baseline_to_stable = "baseline to later visit", end_to_stable = "end of diet to later visit"),
  "gse43471_adipose_table" = c("gse43471_adipose", baseline_to_end = "baseline to month 6"),
  "gse77962_adipose_diet_table" = c("gse77962_adipose", baseline_to_end = "baseline to end of diet", baseline_to_stable = "baseline to stable weight", end_to_stable = "end of diet to stable weight"),
  "gse199063_adipose_table" = c("gse199063_adipose", baseline_to_end = "baseline to 2 years", baseline_to_year5 = "baseline to 5 years", year2_to_year5 = "2 to 5 years"),
  "gse70529_adipose_dose_table" = c("gse70529_adipose", baseline_to_end = "baseline to stable weight (about 10 months)"))
EFF <- list(); chk <- NULL
for (pn in names(REB)) { z <- REB[[pn]]; for (c in names(z)[-1]) { t <- rd(file.path(A04, "effects", paste0(z[1], "__", c, ".tsv"))); pr <- rd(file.path(A04, "effects", paste0(z[1], "__", c, ".pairs.tsv")))
  r <- reg[reg$panel == pn & reg$comparison == z[c], ]; stopifnot(nrow(r) == 1); t$qq <- p.adjust(t$p, "BH"); EFF[[paste(pn, c)]] <- t
  chk <- rbind(chk, data.frame(panel = pn, comparison = z[c], n_reg = r$n, n_pairs_file = nrow(pr), n_tab = max(t$n), feat_reg = r$features, feat = nrow(t), chg_reg = r$changed_fdr05, chg = sum(t$qq < 0.05), chg_fileq = sum(t$q < 0.05), dupfeat = sum(duplicated(t$gene)))) } }
chk$OK <- with(chk, n_reg == n_pairs_file & n_reg == n_tab & feat_reg == feat & chg_reg == chg); options(width = 250); cat("\n== REGISTRY, rebuilt transcriptome rows (all", nrow(chk), ")\n"); print(chk, row.names = FALSE)
cat("rebuilt transcriptome rows in REGISTRY:", sum(reg$source == "rebuilt" & reg$layer == "transcriptome"), " checked:", nrow(chk), "\n")
## methylation
MF <- c(directplus = "directplus", central_emtab8956 = "central_rule_f", drift2 = "drift2", leipzig = "leipzig"); ME <- list()
for (pn in names(MF)) { t <- fread(file.path(A04, "effects_meth", paste0(MF[pn], ".tsv")), sep = "\t", showProgress = FALSE); r <- reg[reg$panel == pn, ]; ok <- !is.na(t$p); t[, qq := NA_real_]; t[ok, qq := p.adjust(p, "BH")]; t[, d := mean_change / sd_change]
  cat(sprintf("%-18s n reg %d max n table %d (min %d) | features reg %d table %d (NA mean_change %d) | changed reg %s mine %d | dup cpg %d\n", pn, r$n, max(t$n), min(t$n), r$features, nrow(t), sum(is.na(t$mean_change)), r$changed_fdr05, sum(t$qq < 0.05, na.rm = TRUE), sum(duplicated(t$cpg))))
  if (pn != "leipzig") ME[[pn]] <- t; rm(t); invisible(gc()) }
## published proteome rows
PR <- file.path(ROOT, "data/proteome"); pubs <- c(reversal_olink_bbs = "reversal_olink_bbs.tsv", reversal_somascan_direct = "reversal_somascan_direct.tsv", reversal_emperor = "reversal_emperor.tsv", step_semaglutide_proteome = "step_semaglutide_proteome_reversal.tsv", bariatric_ms_proteome = "bariatric_ms_proteome_reversal.tsv"); PUB <- list()
for (pn in names(pubs)) { t <- rd(file.path(PR, pubs[pn])); t <- t[!is.na(t$rev_beta), ]; r <- reg[reg$panel == pn, ]; q <- rep(NA, nrow(t)); if ("rev_p" %in% names(t)) { ok <- !is.na(t$rev_p); q[ok] <- p.adjust(t$rev_p[ok], "BH") } else q <- t$rev_q; PUB[[pn]] <- t
  cat(sprintf("%-28s features reg %d table %d | changed reg %s mine %d | cols: %s\n", pn, r$features, nrow(t), r$changed_fdr05, sum(q < 0.05, na.rm = TRUE), paste(names(t), collapse = ","))) }
x0 <- as.data.frame(suppressMessages(read_excel(file.path(PR, "raw/yousri_tables_s003.xlsx"), sheet = "Supplementary_Table1", col_names = FALSE, range = cell_limits(c(1, 1), c(NA, 18)), col_types = "text"))); x <- x0[-(1:3), ]; x <- x[!is.na(x[[1]]) & !is.na(suppressWarnings(as.numeric(x[[11]]))), ]
for (z in list(c("yousri_rygb_2yr", 13), c("yousri_rygb_12yr", 10))) { c0 <- as.integer(z[2]); n <- as.numeric(x[[c0]]); tt <- as.numeric(x[[c0 + 1]]); p <- as.numeric(x[[c0 + 2]]); r <- reg[reg$panel == z[1], ]; PUB[[z[1]]] <- data.frame(rev_beta = tt / sqrt(n))
  cat(sprintf("%-28s n reg %d max n %g | features reg %d table %d | changed reg %s mine %d\n", z[1], r$n, max(n), r$features, length(tt), r$changed_fdr05, sum(p.adjust(p, "BH") < 0.05))) }

## ---------------- p5_groups
grp <- function(T, lab) { sh <- Reduce(intersect, lapply(T, function(t) t$f)); d <- sapply(T, function(t) t$d[match(sh, t$f)]); q <- sapply(T, function(t) t$q[match(sh, t$f)]); ok <- rowSums(is.finite(d)) == ncol(d); d <- d[ok, ]; q <- q[ok, ]; sh <- sh[ok]
  pooled <- rowMeans(d); mag <- rowMeans(abs(d)); cons <- rowMeans(sign(d) == sign(pooled)); up <- rowSums(q < 0.05 & d > 0, na.rm = TRUE) > 0; dn <- rowSums(q < 0.05 & d < 0, na.rm = TRUE) > 0; k <- ncol(d)
  pp <- colMeans(d > 0); allpos <- rowSums(d > 0) == k; allneg <- rowSums(d < 0) == k
  cat(sprintf("\n%s: panels %d, features in all %d, spearman |pooled| vs magnitude %.4f, share all one direction %.4f (2*0.5^k = %.3f; from each panel's share positive [%s]: %.3f), changed in >=1 %d, changed in opposite directions %d, median consistency %.3f\n", lab, k, length(sh), cor(abs(pooled), mag, method = "spearman"), mean(cons == 1), 2 * 0.5^k, paste(round(pp, 3), collapse = ", "), prod(pp) + prod(1 - pp), sum(up | dn), sum(up & dn), median(cons)))
  cat("   all positive", round(mean(allpos), 4), " all negative", round(mean(allneg), 4), " | pairwise Spearman of d:", paste(round(cor(d, method = "spearman")[upper.tri(diag(k))], 3), collapse = ", "), "\n")
  ch <- up | dn; cat("   among features changed in >=1 panel: share all one direction", round(mean(cons[ch] == 1), 3), " | among features changed in none:", round(mean(cons[!ch] == 1), 3), "\n")
  nsig <- rowSums(q < 0.05, na.rm = TRUE); cat("   features changed in >=2 panels:", sum(nsig >= 2), " of which opposite directions:", sum(up & dn), sprintf("(%.1f%%)", 100 * sum(up & dn) / sum(nsig >= 2)), "\n")
  invisible(list(sh = sh, pooled = pooled, mag = mag, cons = cons, d = d, q = q)) }
TA <- lapply(c("adipose_table (GSE84046) baseline_to_end", "gse141221_adipose_table baseline_to_end", "gse43471_adipose_table baseline_to_end", "gse77962_adipose_diet_table baseline_to_end"), function(k) { t <- EFF[[k]]; data.frame(f = t$gene, d = t$mean_change / t$sd_change, q = t$qq, stringsAsFactors = FALSE) })
ga <- grp(TA, "adipose transcriptome, diet (4 cohorts)")
f <- rd(file.path(A04, "p5_adipose_diet_genes.tsv")); i <- match(f$gene, ga$sh); cat("   p5_adipose_diet_genes.tsv: rows", nrow(f), " genes matched", sum(!is.na(i)), " max |signed_summary diff|", max(abs(f$signed_summary - ga$pooled[i])), " max |magnitude diff|", max(abs(f$magnitude - ga$mag[i])), " max |consistency diff|", max(abs(f$direction_consistency - ga$cons[i])), "\n")
TM <- lapply(ME, function(t) data.frame(f = t$cpg, d = t$d, q = t$qq, stringsAsFactors = FALSE)); gm <- grp(TM, "blood methylome (directplus, central rule f, drift2)")
print(rd(file.path(A04, "p5_groups.tsv")))
## pairs of cohorts where the 64 / 22 opposite features arise
opp <- function(g, nm) { k <- ncol(g$d); for (a in 1:(k - 1)) for (b in (a + 1):k) cat(sprintf("   %s vs %s: opposite & both FDR<.05: %d ; same & both FDR<.05: %d\n", nm[a], nm[b], sum(g$q[, a] < .05 & g$q[, b] < .05 & sign(g$d[, a]) != sign(g$d[, b]), na.rm = TRUE), sum(g$q[, a] < .05 & g$q[, b] < .05 & sign(g$d[, a]) == sign(g$d[, b]), na.rm = TRUE))) }
opp(ga, c("84046", "141221", "43471", "77962")); opp(gm, names(ME))

## ---------------- p5_signcheck
sc <- rd(file.path(A04, "p5_signcheck.tsv")); sg <- function(e, se = NULL) { ri <- qnorm((rank(e) - 0.5) / length(e)); fl <- sign(ri) != sign(e); c(n = length(e), flip = mean(fl), flip_small = if (!is.null(se) && any(is.finite(e / se))) mean(fl[abs(e / se) < 1], na.rm = TRUE) else NA, med = median(e), share_between0_and_median = mean((e > 0 & e < median(e)) | (e < 0 & e > median(e))), zeros = mean(e == 0)) }
S <- list("liver_table (GSE83452)" = with(EFF[["liver_table (GSE83452) baseline_to_end"]], sg(mean_change, se)), "adipose_table (GSE84046)" = with(EFF[["adipose_table (GSE84046) baseline_to_end"]], sg(mean_change, se)), gse141221_adipose_table = with(EFF[["gse141221_adipose_table baseline_to_end"]], sg(mean_change, se)),
  gse43471_adipose_table = with(EFF[["gse43471_adipose_table baseline_to_end"]], sg(mean_change, se)), gse199063_adipose_table = with(EFF[["gse199063_adipose_table baseline_to_end"]], sg(mean_change, se)), gse77962_adipose_diet_table = with(EFF[["gse77962_adipose_diet_table baseline_to_end"]], sg(mean_change, se)),
  drift2 = with(ME$drift2[!is.na(mean_change)], sg(mean_change, sd_change / sqrt(n))), directplus = with(ME$directplus[!is.na(mean_change)], sg(mean_change, sd_change / sqrt(n))), central_emtab8956 = with(ME$central_emtab8956[!is.na(mean_change)], sg(mean_change, sd_change / sqrt(n))),
  reversal_olink_bbs = with(PUB$reversal_olink_bbs, sg(rev_beta, rev_se)), reversal_somascan_direct = with(PUB$reversal_somascan_direct, sg(rev_beta, rev_se)), reversal_emperor = sg(PUB$reversal_emperor$rev_beta, if ("rev_se" %in% names(PUB$reversal_emperor)) PUB$reversal_emperor$rev_se else NULL),
  step_semaglutide_proteome = with(PUB$step_semaglutide_proteome, sg(rev_beta, rev_se)), yousri_rygb_2yr = sg(PUB$yousri_rygb_2yr$rev_beta))
M <- do.call(rbind, S); j <- match(rownames(M), sc$panel); cat("\n== p5_signcheck: mine vs file (", nrow(M), "panels )\n"); print(data.frame(panel = rownames(M), n_file = sc$features[j], n = M[, "n"], flip_file = round(sc$share_sign_differs[j], 4), flip = round(M[, "flip"], 4), small_file = round(sc$share_sign_differs_abs_z_below_1[j], 4), small = round(M[, "flip_small"], 4), median_file = signif(sc$median_native_effect[j], 3), median = signif(M[, "med"], 3), between0_median = round(M[, "share_between0_and_median"], 4), zeros = round(M[, "zeros"], 4)), row.names = FALSE)
cat("max |flip diff|", max(abs(sc$share_sign_differs[j] - M[, "flip"])), "\n")
cat("EMPEROR: share of effects > 0:", mean(PUB$reversal_emperor$rev_beta > 0), " columns:", paste(names(PUB$reversal_emperor), collapse = ","), "\n")
