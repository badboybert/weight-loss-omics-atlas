source("<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_c10/00_lib.R")
DB <- readRDS(file.path(V, "DB_c10.rds")); O <- readRDS(file.path(V, "det_objects.rds")); U4 <- O$U4; d <- O$d; q <- O$q; core <- O$core; U12 <- O$U12; p17 <- O$p17; options(width = 250)
top <- function(e, lib, dir, n = 6) { x <- e[e$library == lib & e$direction == dir, ]; x <- x[order(x$p), ]; head(x[, c("term", "term_genes", "overlap", "fold", "fdr")], n) }
cnt <- function(e) table(paste(e$library, e$direction)[e$fdr < .05])
cat("######## A. ORA universe: all measured genes (as run) vs genes annotated in >= 1 tested term of the library\n")
sets13 <- list(core_up = core$gene[core$direction == "up"], core_down = core$gene[core$direction == "down"]); sets17 <- list(up_after_diet = p17$gene[p17$set == "up_after_diet"], down_after_diet = p17$gene[p17$set == "down_after_diet"])
e13a <- ora(U4, sets13, TRUE); e17a <- ora(U12, sets17, TRUE)
cat("p13 as run:"); print(cnt(O$e13)); cat("p13 annotated-only universe:"); print(cnt(e13a)); cat("p17 as run:"); print(cnt(O$e17)); cat("p17 annotated-only:"); print(cnt(e17a))
cat("input genes inside annotated universe (GO, Reactome):\n"); print(unique(e13a[, c("library", "direction", "input_genes", "universe")])); print(unique(e17a[, c("library", "direction", "input_genes", "universe")]))
key <- function(e) paste(e$library, e$direction, e$term); for (nm in c("13", "17")) { a <- get(paste0("e", nm, "a")); b <- O[[paste0("e", nm)]]; sa <- key(a)[a$fdr < .05]; sb <- key(b)[b$fdr < .05]; cat("p", nm, ": terms FDR<.05 as run", length(sb), " annotated-only", length(sa), " lost", length(setdiff(sb, sa)), " gained", length(setdiff(sa, sb)), "\n", sep = "") 
  cat("   lost:", paste(head(setdiff(sb, sa), 12), collapse = " | "), "\n") }
for (x in list(c("GO_BP", "core_up"), c("GO_BP", "core_down"), c("Reactome", "core_up"), c("Reactome", "core_down"))) { cat("--", x, "(annotated-only universe)\n"); print(top(e13a, x[1], x[2], 4), row.names = FALSE) }
for (x in list(c("GO_BP", "up_after_diet"), c("GO_BP", "down_after_diet"), c("Reactome", "up_after_diet"), c("Reactome", "down_after_diet"))) { cat("--", x, "(annotated-only universe)\n"); print(top(e17a, x[1], x[2], 5), row.names = FALSE) }

cat("\n######## B. ribosomal-protein genes\n")
isrp <- function(g) grepl("^RP[LS][0-9]+[A-Z]?[0-9]*$", g) | g %in% c("RPLP0", "RPLP1", "RPLP2", "RPSA", "FAU", "UBA52"); rp <- U4[isrp(U4)]; cat("cytosolic RP genes in U4:", length(rp), "\n")
mrp <- U4[grepl("^MRP[LS][0-9]+", U4)]; tf <- U4[grepl("^(EEF1|EEF2$|EIF[1-6])", U4)]
cat("core_up genes:", sum(core$direction == "up"), " of which RP:", sum(core$gene[core$direction == "up"] %in% rp), " ; RP in core_down:", sum(core$gene[core$direction == "down"] %in% rp), "\n")
KS <- c(gse84046 = "84046_end", gse141221 = "141221_end", gse43471 = "43471_end", gse77962 = "77962_end", bypass_2y = "199063_2y", bypass_5y = "199063_5y", liver = "83452_liver", later_141221 = "141221_stable", later_77962 = "77962_stable", after_diet_141221 = "141221_rebound", after_diet_77962 = "77962_rebound", LCD_77962 = "77962_end_LCD", VLCD_77962 = "77962_end_VLCD")
tab <- NULL
for (nm in names(KS)) { M <- DB[[KS[nm]]]; sh <- intersect(rownames(M), U4); M <- M[sh, ]; s <- ps(M); names(s$d) <- names(s$q) <- names(s$m) <- sh; r <- intersect(rp, sh)
  Mc <- sweep(M, 2, colMedians(M)); sc <- ps(Mc); names(sc$d) <- names(sc$q) <- names(sc$m) <- sh   # per-participant median change removed
  # top-expression control is not available from change matrices; use all genes as the reference
  tab <- rbind(tab, data.frame(panel = nm, n = s$n, genes = length(sh), all_share_up = mean(s$d > 0), all_median_log2 = median(s$m), RP_n = length(r), RP_share_up = mean(s$d[r] > 0), RP_median_d = median(s$d[r]), RP_median_log2 = median(s$m[r]), RP_sig_up = sum(s$q[r] < .05 & s$d[r] > 0), RP_sig_down = sum(s$q[r] < .05 & s$d[r] < 0),
    cRP_share_up = mean(sc$d[r] > 0), cRP_median_log2 = median(sc$m[r]), cRP_sig_up = sum(sc$q[r] < .05 & sc$d[r] > 0), cRP_sig_down = sum(sc$q[r] < .05 & sc$d[r] < 0), MRP_share_up = mean(s$d[intersect(mrp, sh)] > 0), EEF_EIF_share_up = mean(s$d[intersect(tf, sh)] > 0))) }
print(format(tab, digits = 3), row.names = FALSE); write.table(tab, file.path(V, "ribosomal_by_panel.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("(cRP_* = after subtracting each participant's median log2 change over the U4 genes)\n")
# which cohorts make the RP genes 'core': per RP core gene, the panels where FDR<.05 up
rc <- intersect(rp, core$gene[core$direction == "up"]); sg <- (q[rc, , drop = FALSE] < .05) & (d[rc, , drop = FALSE] > 0); cat("RP core-up genes: significant-up count per diet panel:"); print(colSums(sg)); cat("  pattern of the 3-of-4:"); print(table(apply(sg, 1, function(z) paste(colnames(sg)[z], collapse = "+"))))
# core recomputed with median-centred change matrices
DIET <- KS[1:4]; dc <- qc <- NULL; for (k in DIET) { M <- DB[[k]][U4, ]; s <- ps(sweep(M, 2, colMedians(M))); dc <- cbind(dc, s$d); qc <- cbind(qc, s$q) }
upc <- rowSums(qc < .05 & dc > 0); dnc <- rowSums(qc < .05 & dc < 0); cuc <- U4[upc >= 3 & dnc == 0]; cdc <- U4[dnc >= 3 & upc == 0]
cat("core after median-centring each participant's change: up", length(cuc), "down", length(cdc), " | overlap with original up", sum(cuc %in% sets13$core_up), " down", sum(cdc %in% sets13$core_down), " | RP in centred core_up:", sum(cuc %in% rp), "\n")
ec <- ora(U4, list(core_up = cuc, core_down = cdc)); cat("centred core enrichment, terms FDR<.05:"); print(cnt(ec)); print(top(ec, "GO_BP", "core_up", 3), row.names = FALSE); print(top(ec, "Reactome", "core_up", 3), row.names = FALSE); print(top(ec, "GO_BP", "core_down", 3), row.names = FALSE)
# core_up enrichment without RP genes (removed from input and universe)
enr <- ora(setdiff(U4, rp), list(core_up = setdiff(sets13$core_up, rp))); cat("core_up with RP genes removed from input and universe (", length(setdiff(sets13$core_up, rp)), "genes): terms FDR<.05:"); print(cnt(enr)); print(top(enr, "GO_BP", "core_up", 5), row.names = FALSE); print(top(enr, "Reactome", "core_up", 5), row.names = FALSE)
x <- O$e13[O$e13$fdr < .05 & O$e13$direction == "core_up", ]; ug <- lapply(seq_len(nrow(x)), function(i) intersect(GMT[[x$library[i]]][[x$term[i]]], sets13$core_up)); cat("core_up: ", nrow(x), "significant terms; union of their overlap genes:", length(unique(unlist(ug))), " of which RP:", sum(unique(unlist(ug)) %in% rp), " ; terms whose overlap is >= 80 % RP genes:", sum(vapply(ug, function(g) mean(g %in% rp) >= .8, TRUE)), "\n")
# leave-one-cohort-out for the translation signal: RP genes significant-up in k of the 4
cat("RP genes (", length(rp), ") by number of diet panels with FDR<.05 up:"); print(table(rowSums((q[rp, ] < .05) & (d[rp, ] > 0)))); cat("  any panel FDR<.05 down:", sum(rowSums((q[rp, ] < .05) & (d[rp, ] < 0)) > 0), "\n")

cat("\n######## C. core vs bypass at 2 y\n")
dd <- O$EXT$bypass_2y$d; qq <- O$EXT$bypass_2y$q; sgn <- ifelse(core$direction == "up", 1, -1); meas <- !is.na(dd); cat(sprintf("same sign %d of %d = %.3f ; binomial test vs chance 0.51: p %.1e\n", sum(sign(dd) == sgn, na.rm = TRUE), sum(meas), mean(sign(dd[meas]) == sgn[meas]), binom.test(sum(sign(dd) == sgn, na.rm = TRUE), sum(meas), .51)$p.value))
opp <- core$gene[meas & sign(dd) != sgn & qq < .05]; cat("opposite at FDR<.05 (", length(opp), "):", paste(sort(opp), collapse = " "), "\n")
cat("  RP genes among core-up measured in bypass:", sum(core$gene[meas & sgn == 1] %in% rp), " same sign:", sum(core$gene[meas & sgn == 1 & sign(dd) == 1] %in% rp), "\n")
cat("  excluding RP genes: same sign", sum((sign(dd) == sgn)[meas & !core$gene %in% rp]), "of", sum(meas & !core$gene %in% rp), "\n")
d5 <- { M <- DB[["199063_5y"]]; sh <- intersect(rownames(M), U4); s <- ps(M[sh, ]); setNames(s$d, sh)[core$gene] }; cat("  at 5 y: same sign", sum(sign(d5) == sgn, na.rm = TRUE), "of", sum(!is.na(d5)), "\n")

cat("\n######## D. P17: is 'opposition' produced by the shared end-of-diet sample?\n")
# independent people: GSE141221 participants with baseline + end of diet but WITHOUT the later visit
M <- DB[["141221_end"]]; ind <- setdiff(colnames(M), colnames(DB[["141221_end_all3"]])); cat("GSE141221 participants with end-of-diet pair but not all three visits:", length(ind), "\n"); di <- setNames(dst(M[, ind]), rownames(M))
for (s in c("up_after_diet", "down_after_diet")) { x <- di[p17$gene[p17$set == s]]; cat(sprintf("   %s (%d genes): diet change in the %d INDEPENDENT participants: down %.3f up %.3f\n", s, length(x), length(ind), mean(x < 0), mean(x > 0))) }
# cross-cohort: set defined in one cohort only, diet change read in the other
sa <- ps(DB[["141221_rebound"]][U12, ]); sb <- ps(DB[["77962_rebound"]][U12, ]); ea <- dst(DB[["141221_end_all3"]][U12, ]); eb <- dst(DB[["77962_end_all3"]][U12, ])
cat(sprintf("   set from GSE141221 alone (up %d, down %d) -> diet-change sign in GSE77962: up-set down %.3f ; down-set up %.3f\n", sum(sa$q < .05 & sa$d > 0), sum(sa$q < .05 & sa$d < 0), mean(eb[sa$q < .05 & sa$d > 0] < 0), mean(eb[sa$q < .05 & sa$d < 0] > 0)))
cat(sprintf("   set from GSE77962 alone (up %d, down %d) -> diet-change sign in GSE141221: up-set down %.3f ; down-set up %.3f\n", sum(sb$q < .05 & sb$d > 0), sum(sb$q < .05 & sb$d < 0), mean(ea[sb$q < .05 & sb$d > 0] < 0), mean(ea[sb$q < .05 & sb$d < 0] > 0)))
cat(sprintf("   genome-wide Spearman (diet change, after-diet change), same people: 141221 %.3f ; 77962 %.3f | cross-cohort: after(141221) vs diet(77962) %.3f ; after(77962) vs diet(141221) %.3f ; after(141221) vs diet(independent 141221) %.3f\n", sp(ea, sa$d), sp(eb, sb$d), sp(sa$d, eb), sp(sb$d, ea), sp(sa$d, di[U12])))
cat("   baseline share of all U12 genes down during diet: 141221", round(mean(ea < 0), 3), " 77962", round(mean(eb < 0), 3), "\n")
# how complete is the reversal: among undone genes, sign at the later visit relative to baseline
la <- dst(DB[["141221_stable"]][U12, ]); lb <- dst(DB[["77962_stable"]][U12, ]); iu <- match(p17$gene[p17$set == "up_after_diet"], U12); id <- match(p17$gene[p17$set == "down_after_diet"], U12)
cat(sprintf("   later-visit vs baseline sign among undone genes: up-after set still below baseline: 141221 %.3f, 77962 %.3f ; down-after set still above baseline: 141221 %.3f, 77962 %.3f\n", mean(la[iu] < 0), mean(lb[iu] < 0), mean(la[id] > 0), mean(lb[id] > 0)))

cat("\n######## E. P17: how many genes carry the inflammatory / lipid / matrix terms; each cohort separately\n")
e17 <- O$e17; for (dn in c("down_after_diet", "up_after_diet")) { x <- e17[e17$fdr < .05 & e17$direction == dn, ]; og <- lapply(seq_len(nrow(x)), function(i) intersect(GMT[[x$library[i]]][[x$term[i]]], sets17[[dn]])); names(og) <- x$term; u <- unique(unlist(og)); fr <- sort(table(unlist(og)), decreasing = TRUE)
  cat(sprintf("%s: %d significant terms; union of overlap genes %d of %d input genes; genes in >= 5 significant terms: %d; median overlap per term %g\n", dn, nrow(x), length(u), length(sets17[[dn]]), sum(fr >= 5), median(lengths(og)))); cat("   most-shared genes:", paste(names(fr)[1:25], fr[1:25], collapse = " "), "\n")
  # greedy: remove the genes of the top term (smallest p), re-test the rest
  o <- order(x$p); lead <- og[[o[1]]]; cat("   lead term:", x$term[o[1]], "(", length(lead), "genes )\n"); e2 <- ora(setdiff(U12, lead), setNames(list(setdiff(sets17[[dn]], lead)), dn)); cat("   after removing the lead term's overlap genes from input and universe: terms FDR<.05:", sum(e2$fdr < .05), "(GO", sum(e2$fdr < .05 & e2$library == "GO_BP"), ", Reactome", sum(e2$fdr < .05 & e2$library == "Reactome"), ")\n"); print(head(e2[order(e2$p), c("library", "term", "term_genes", "overlap", "fold", "fdr")], 8), row.names = FALSE)
  # significant terms clustered by overlap-gene Jaccard >= 0.5 (single linkage)
  J <- sapply(og, function(a) sapply(og, function(b) length(intersect(a, b)) / length(union(a, b)))); cl <- cutree(hclust(as.dist(1 - J), "single"), h = 0.5); cat("   clusters of terms sharing >= half their overlap genes (single linkage):", length(unique(cl)), "\n") }
kw <- list(inflammatory = "Neutrophil|Inflammat|Immune|Antigen|MHC|Leukocyte|Phagocyt|Interleukin|Macrophage|Lysosom|Infection|Cytokine|Innate|Complement|Platelet|Hemostasis", lipid = "Lipid|Fatty|Triglycer|Cholesterol|Sterol|Acyl|SREBF|SREBP|Lipogen|Acetyl-CoA|Carboxylic|Monocarboxylic", matrix = "Extracellular|Collagen|Laminin|Matrix|Integrin|Encapsulating|Basement|Elastic|MET |ECM")
for (dn in c("down_after_diet", "up_after_diet")) { x <- e17[e17$fdr < .05 & e17$direction == dn, ]; cat(dn, ": terms FDR<.05 by keyword:", paste(names(kw), vapply(kw, function(k) sum(grepl(k, x$term, ignore.case = TRUE)), 1L), collapse = " ; "), " ; none of these:", sum(!grepl(paste(unlist(kw), collapse = "|"), x$term, ignore.case = TRUE)), "of", nrow(x), "\n"); cat("    unmatched:", paste(head(x$term[!grepl(paste(unlist(kw), collapse = "|"), x$term, ignore.case = TRUE)], 30), collapse = " | "), "\n") }
# each cohort separately: its own FDR<.05 sets inside U12
for (co in c("141221", "77962")) { s <- if (co == "141221") sa else sb; e1 <- ora(U12, list(up_after_diet = U12[s$q < .05 & s$d > 0], down_after_diet = U12[s$q < .05 & s$d < 0])); cat("cohort", co, "alone: input up", sum(s$q < .05 & s$d > 0), "down", sum(s$q < .05 & s$d < 0), " terms FDR<.05:"); print(cnt(e1))
  sh <- e17[e17$fdr < .05, ]; j <- match(paste(sh$library, sh$direction, sh$term), paste(e1$library, e1$direction, e1$term)); cat(sprintf("   of the %d shared-set significant terms, FDR<.05 in this cohort alone: %d (down_after %d of %d; up_after %d of %d)\n", nrow(sh), sum(e1$fdr[j] < .05), sum(e1$fdr[j] < .05 & sh$direction == "down_after_diet"), sum(sh$direction == "down_after_diet"), sum(e1$fdr[j] < .05 & sh$direction == "up_after_diet"), sum(sh$direction == "up_after_diet")))
  for (tm in c("Neutrophil Degranulation", "Inflammatory Response (GO:0006954)", "Laminin Interactions", "Triglyceride Metabolic Process (GO:0006641)", "Extracellular Matrix Organization (GO:0030198)", "Fatty Acid Biosynthetic Process (GO:0006633)", "Cholesterol Biosynthesis")) { r <- e1[e1$term == tm, ]; if (nrow(r)) for (i in seq_len(nrow(r))) { lib <- r$library[i]; tg <- intersect(GMT[[lib]][[tm]], U12); dvec <- setNames(s$d, U12); w <- wilcox.test(dvec[tg], dvec[setdiff(U12, tg)])$p.value
      if ((r$direction[i] == "down_after_diet") == (median(dvec[tg]) < median(dvec))) cat(sprintf("     %-48s %-16s overlap %3d/%3d fold %.2f FDR %.1e | term genes median d %.3f vs rest %.3f, share d<0 %.2f, rank-sum p %.1e\n", tm, r$direction[i], r$overlap[i], r$term_genes[i], r$fold[i], r$fdr[i], median(dvec[tg]), median(dvec[setdiff(U12, tg)]), mean(dvec[tg] < 0), w)) } } }
