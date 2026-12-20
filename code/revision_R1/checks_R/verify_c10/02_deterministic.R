source("<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_c10/00_lib.R")
DB <- readRDS(file.path(V, "DB_c10.rds")); rd <- function(f, ...) read.delim(file.path(A04, f), stringsAsFactors = FALSE, check.names = FALSE, ...)
mx <- function(a, b) max(abs(a - b), na.rm = TRUE)
cat("################ P13\n")
DIET <- c(gse84046 = "84046_end", gse141221 = "141221_end", gse43471 = "43471_end", gse77962 = "77962_end")
U4 <- sort(Reduce(intersect, lapply(DB[DIET], rownames))); cat("U4", length(U4), "\n")
S <- lapply(DB[DIET], function(M) ps(M[U4, ])); d <- sapply(S, `[[`, "d"); q <- sapply(S, `[[`, "q"); rownames(d) <- rownames(q) <- U4; colnames(d) <- colnames(q) <- names(DIET)
sig <- q < 0.05; cat("sig per panel:"); print(colSums(sig))
up <- rowSums(sig & d > 0); dn <- rowSums(sig & d < 0); cu <- up >= 3 & dn == 0; cd <- dn >= 3 & up == 0
cat("core", sum(cu | cd), "up", sum(cu), "down", sum(cd), "in all 4", sum((cu | cd) & pmax(up, dn) == 4), " any3 but opposite in 4th", sum((up >= 3 & dn > 0) | (dn >= 3 & up > 0)), "\n")
core <- data.frame(gene = U4, direction = ifelse(cu, "up", ifelse(cd, "down", "")), stringsAsFactors = FALSE)[cu | cd, ]; sgn <- setNames(ifelse(core$direction == "up", 1, -1), core$gene)
f <- rd("p13_core_genes.tsv"); cat("file core rows", nrow(f), " same gene set:", setequal(f$gene, core$gene), " direction equal:", all(f$direction == core$direction[match(f$gene, core$gene)]), "\n")
cat(" only file:", setdiff(f$gene, core$gene), " only mine:", setdiff(core$gene, f$gene), "\n")
g <- intersect(f$gene, U4); for (k in names(DIET)) cat(sprintf("   %s max|d diff| %.2e  max |log10 q diff| %.2e\n", k, mx(f[[paste0("d_", k)]][match(g, f$gene)], d[g, k]), mx(log10(f[[paste0("q_", k)]][match(g, f$gene)]), log10(q[g, k]))))
cat("   n_panels col diff:", sum(f$n_panels_sig_same_sign != pmax(up, dn)[match(f$gene, U4)]), "  mean_abs_d max diff", mx(f$mean_abs_d, rowMeans(abs(d[f$gene, ]))), "\n")
# genes near the threshold (float32 storage in the analyst's parquet): how many q within 1e-4 relative of 0.05
cat("   q within 0.1% of 0.05 (any diet panel):", sum(abs(q / 0.05 - 1) < 1e-3), "\n")
EXT <- list()
for (lab in c(bypass_2y = "199063_2y", liver = "83452_liver", later_141221 = "141221_stable", later_77962 = "77962_stable")) { nm <- names(which(c(bypass_2y = "199063_2y", liver = "83452_liver", later_141221 = "141221_stable", later_77962 = "77962_stable") == lab))
  M <- DB[[lab]]; sh <- sort(intersect(rownames(M), U4)); s <- ps(M[sh, ]); dd <- setNames(s$d, sh)[core$gene]; qq <- setNames(s$q, sh)[core$gene]; meas <- !is.na(dd); same <- meas & sign(dd) == sgn
  EXT[[nm]] <- list(d = dd, q = qq)
  cat(sprintf("%s: shared with U4 %d | core measured %d | same sign %d | same sign FDR<.05 %d | opposite FDR<.05 %d | up-core same %d/%d  down-core same %d/%d\n", nm, length(sh), sum(meas), sum(same), sum(same & qq < .05), sum(meas & !same & qq < .05),
     sum(same & sgn == 1), sum(meas & sgn == 1), sum(same & sgn == -1), sum(meas & sgn == -1)))
  # chance: share expected from marginal sign frequencies over the shared universe
  fb <- mean(s$d > 0); fa <- mean(sgn[meas] == 1); cat(sprintf("     share positive d in this panel over shared universe %.3f -> chance same-sign %.3f ; zero-d genes among core %d\n", fb, fa * fb + (1 - fa) * (1 - fb), sum(dd == 0, na.rm = TRUE)))
  if (nm %in% c("bypass_2y", "liver")) { cat(sprintf("     file cols: max|d diff| %.2e ; NA pattern equal %s\n", mx(f[[paste0("d_", nm)]], dd[f$gene]), identical(is.na(f[[paste0("d_", nm)]]), unname(is.na(dd[f$gene]))))) } }
cat("leave-one-out:\n"); for (k in names(DIET)) { r <- setdiff(names(DIET), k); u_ <- rowSums(sig[, r] & d[, r] > 0); d_ <- rowSums(sig[, r] & d[, r] < 0); a3 <- U4[u_ == 3 | d_ == 3]; two <- U4[(u_ >= 2 & d_ == 0) | (d_ >= 2 & u_ == 0)]
  cat(sprintf("   without %s: 3of3 %d ; 2of3 %d ; share of core in 3of3 %.4f\n", k, length(a3), length(two), mean(core$gene %in% a3))) }
cat("\n################ P17\n")
A <- DB[["141221_rebound"]]; B <- DB[["77962_rebound"]]; U12 <- sort(intersect(rownames(A), rownames(B))); sa <- ps(A[U12, ]); sb <- ps(B[U12, ])
both <- sa$q < .05 & sb$q < .05; set <- ifelse(both & sa$d > 0 & sb$d > 0, "up_after_diet", ifelse(both & sa$d < 0 & sb$d < 0, "down_after_diet", ifelse(both, "opposite", "")))
cat("U12", length(U12), " sig 141221", sum(sa$q < .05), " sig 77962", sum(sb$q < .05), " both", sum(both), "\n"); print(table(set[set != ""]))
fi <- rd("p17_input_genes.tsv"); mine <- data.frame(gene = U12, set = set, da = sa$d, qa = sa$q, db = sb$d, qb = sb$q, stringsAsFactors = FALSE)[set != "", ]
cat("file rows", nrow(fi), " same genes:", setequal(fi$gene, mine$gene), " same set label:", all(fi$set == mine$set[match(fi$gene, mine$gene)]), " only file:", setdiff(fi$gene, mine$gene), " only mine:", setdiff(mine$gene, fi$gene), "\n")
j <- match(fi$gene, mine$gene); cat(sprintf("   max |d diff| %.2e / %.2e ; max |log10 q diff| %.2e / %.2e\n", mx(fi$d_gse141221, mine$da[j]), mx(fi$d_gse77962, mine$db[j]), mx(log10(fi$q_gse141221), log10(mine$qa[j])), mx(log10(fi$q_gse77962), log10(mine$qb[j]))))
und <- setNames(mine$set, mine$gene)[core$gene]
cat("core in undone: down-then-up", sum(sgn == -1 & und == "up_after_diet", na.rm = TRUE), " up-then-down", sum(sgn == 1 & und == "down_after_diet", na.rm = TRUE), " moving further", sum((sgn == -1 & und == "down_after_diet") | (sgn == 1 & und == "up_after_diet"), na.rm = TRUE), " core genes not in U12:", sum(!core$gene %in% U12), "\n")
cat("\n################ enrichment tables\n")
e13 <- ora(U4, list(core_up = core$gene[core$direction == "up"], core_down = core$gene[core$direction == "down"])); m13 <- cmp_enr(e13, "p13_enrichment.tsv", "p13_enrichment")
for (l in names(GMT)) cat("  ", l, "terms tested", sum(e13$library == l & e13$direction == "core_up"), " universe genes in any tested term", length(unique(unlist(lapply(GMT[[l]], intersect, U4)[e13$term[e13$library == l & e13$direction == "core_up"]]))), "\n")
e17 <- ora(U12, list(up_after_diet = mine$gene[mine$set == "up_after_diet"], down_after_diet = mine$gene[mine$set == "down_after_diet"])); m17 <- cmp_enr(e17, "p17_enrichment.tsv", "p17_enrichment")
for (l in names(GMT)) cat("  ", l, "terms tested", sum(e17$library == l & e17$direction == "up_after_diet"), " universe genes in any tested term", length(unique(unlist(lapply(GMT[[l]], intersect, U12)[e17$term[e17$library == l & e17$direction == "up_after_diet"]]))), "\n")
# genes column check: recompute from file 'genes' string vs overlap count
for (fn in c("p13_enrichment.tsv", "p17_enrichment.tsv")) { f2 <- read.delim(file.path(A04, fn), quote = "", stringsAsFactors = FALSE); ng <- lengths(strsplit(f2$genes, ";", fixed = TRUE)); ng[is.na(f2$genes) | f2$genes == ""] <- 0; cat(fn, ": rows where genes-string count != overlap:", sum(ng != f2$overlap), " ; fold != overlap/expected:", sum(abs(f2$fold - f2$overlap / f2$expected) > 1e-9, na.rm = TRUE), " ; dup keys:", sum(duplicated(f2[, c("library", "direction", "term")])), "\n") }
saveRDS(list(U4 = U4, d = d, q = q, core = core, U12 = U12, p17 = mine, e13 = e13, e17 = e17, EXT = EXT), file.path(V, "det_objects.rds"))
cat("\n################ p7_diff point estimates, p12b, lipogenesis, opposition\n")
uni <- read.delim(file.path(A04, "p12_universe.txt"), stringsAsFactors = FALSE)$gene; myU <- sort(Reduce(intersect, lapply(DB[c(DIET, "199063_2y")], rownames)))
cat("p12_universe.txt", length(uni), " mine (4 diet + bypass)", length(myU), " identical set:", setequal(uni, myU), "\n")
L <- function(k) DB[[k]][uni, ]; dy <- list("2y" = dst(L("199063_2y")), "5y" = dst(L("199063_5y"))); f7 <- rd("p7_diff.tsv"); r7 <- NULL
for (p in c("141221", "77962")) for (h in names(dy)) { re <- sp(dst(L(paste0(p, "_end_all3"))), dy[[h]]); rs <- sp(dst(L(paste0(p, "_stable"))), dy[[h]]); r7 <- rbind(r7, data.frame(cohort = p, bypass = h, rho_end = re, rho_later = rs, delta = rs - re)) }
print(cbind(r7, file_end = f7$rho_end, file_later = f7$rho_later, file_delta = f7$delta, diff_delta = r7$delta - f7$delta, file_lo_minus_recomp = f7$delta_lo - (f7$delta - 1.96 * f7$boot_sd), file_hi_minus_recomp = f7$delta_hi - (f7$delta + 1.96 * f7$boot_sd)), digits = 6)
cat("max |diff| p7_diff point cols:", max(abs(r7$rho_end - f7$rho_end), abs(r7$rho_later - f7$rho_later), abs(r7$delta - f7$delta)), " n cols:", paste(f7$n, f7$n_bypass), "\n")
r1 <- sp(dst(L("77962_end_LCD")), dy[["2y"]]); r2 <- sp(dst(L("77962_end_VLCD")), dy[["2y"]]); r12 <- sp(dst(L("77962_end_LCD")), dst(L("77962_end_VLCD"))); fb <- rd("p12b_arms_vs_bypass.tsv")
print(cbind(fb, mine = c(r1, r2, r1 - r2, r12), diff = c(r1, r2, r1 - r2, r12) - fb$rho_with_bypass_2y), digits = 6)
fl <- rd("p7_lipogenesis_effects.tsv"); kk <- c("gse141221_adipose|baseline_to_end_all3" = "141221_end_all3", "gse141221_adipose|baseline_to_stable" = "141221_stable", "gse77962_adipose|baseline_to_end_all3" = "77962_end_all3", "gse77962_adipose|baseline_to_stable" = "77962_stable",
  "gse84046_adipose|baseline_to_end" = "84046_end", "gse43471_adipose|baseline_to_end" = "43471_end", "gse199063_adipose|baseline_to_end" = "199063_2y", "gse199063_adipose|baseline_to_year5" = "199063_5y")
fl$key <- kk[paste(fl$panel, fl$contrast, sep = "|")]; stopifnot(!anyNA(fl$key)); ml <- NULL
for (k in unique(fl$key)) { s <- ps(L(k)); tc <- qt(.975, s$n - 1); se <- s$sd / sqrt(s$n); i <- match(fl$gene[fl$key == k], uni); ml <- rbind(ml, data.frame(key = k, gene = uni[i], n = s$n, m = s$m[i], lo = (s$m - tc * se)[i], hi = (s$m + tc * se)[i], d = s$d[i], q = s$q[i])) }
stopifnot(identical(paste(ml$key, ml$gene), paste(fl$key, fl$gene)))
cat(sprintf("lipogenesis %d cells: n equal %s | max|diff| mean %.2e lo %.2e hi %.2e d %.2e | max |log10 fdr diff| %.2e | FDR<.05 status differs %d\n", nrow(fl), all(fl$n == ml$n), mx(fl$mean_log2_change, ml$m), mx(fl$lo, ml$lo), mx(fl$hi, ml$hi), mx(fl$standardized_change, ml$d), mx(log10(fl$fdr), log10(ml$q)), sum((fl$fdr < .05) != (ml$q < .05))))
fo <- rd("p17_opposition.tsv"); mo <- NULL
for (p in c("141221", "77962")) { M <- DB[[paste0(p, "_end_all3")]]; dd <- setNames(dst(M), rownames(M)); for (s in c("up_after_diet", "down_after_diet")) { x <- dd[mine$gene[mine$set == s]]; x <- x[!is.na(x)]; mo <- rbind(mo, data.frame(cohort = p, set = s, genes = length(x), down = mean(x < 0), up = mean(x > 0))) } }
print(cbind(mo, file_genes = fo$genes, file_down = fo$share_down_during_diet, file_up = fo$share_up_during_diet)); cat("max |diff| opposition:", max(abs(mo$down - fo$share_down_during_diet), abs(mo$up - fo$share_up_during_diet)), "\n")
