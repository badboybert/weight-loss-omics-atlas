suppressMessages({library(readxl); library(data.table)})
R1 <- "<PROJECT>/signature-pivot/revision_R1"; A <- file.path(R1, "04_analysis"); D <- file.path(R1, "05_figures/data")
ROOT <- "<PROJECT>"
ck <- function(name, ok, detail = "") cat(sprintf("[%s] %s %s\n", ifelse(isTRUE(ok), "OK ", "DIFF"), name, detail))
expr <- function(p) { e <- fread(file.path(A, "verify_k09rows/pq", paste0(p, ".expr.tsv"))); g <- e[[1]]; m <- as.matrix(e[, -1]); rownames(m) <- g; m }
diffm <- function(m, p, con) { pr <- fread(file.path(A, "effects", paste0(p, "__", con, ".pairs.tsv")), colClasses = "character"); stopifnot(!anyDuplicated(pr$participant)); m[, pr$post, drop = FALSE] - m[, pr$pre, drop = FALSE] }
st <- function(Dm) { n <- ncol(Dm); mu <- rowMeans(Dm); s <- apply(Dm, 1, sd); d <- ifelse(s > 0, mu / s, 0); p <- 2 * pt(abs(d) * sqrt(n), n - 1, lower.tail = FALSE); data.table(gene = rownames(Dm), mean = mu, sd = s, d = d, p = p, q = p.adjust(p, "BH"), n = n) }
P <- c(dio = "gse141221_adipose", vink = "gse77962_adipose", camp = "gse43471_adipose", vb = "gse84046_adipose", kerr = "gse199063_adipose")
E <- lapply(P, expr); cat("dims:\n"); print(sapply(E, dim)); cat("dup genes:", sapply(E, function(m) anyDuplicated(rownames(m))), "\n")
UNI <- Reduce(intersect, lapply(E, rownames)); cat("universe (intersection of 5 adipose matrices):", length(UNI), "\n")
u2 <- readLines(file.path(A, "p12_universe.txt")); u2 <- u2[nzchar(u2)][-1]; ck("universe == p12_universe.txt", setequal(UNI, u2), length(u2))
# check NA handling: universe genes with NA in a diff
S <- list(); for (k in names(P)) S[[k]] <- st(diffm(E[[k]][UNI, ], P[k], "baseline_to_end"))
cat("n per cohort:", sapply(S, function(x) x$n[1]), "\n"); cat("k FDR<.05 in universe:", sapply(S, function(x) sum(x$q < .05)), "\n")
## Fig 5a
lc <- st(diffm(E$vink[UNI, ], P["vink"], "baseline_to_end_LCD")); vl <- st(diffm(E$vink[UNI, ], P["vink"], "baseline_to_end_VLCD"))
cat("5a n:", lc$n[1], vl$n[1], " LCD fdr05:", sum(lc$q < .05), " VLCD fdr05:", sum(vl$q < .05), "\n")
grp <- ifelse(lc$q < .05 & vl$q < .05, "Both arms", ifelse(lc$q < .05, "Low-calorie only", ifelse(vl$q < .05, "Very-low-calorie only", "Neither"))); print(table(grp))
cat("5a Spearman:", cor(lc$d, vl$d, method = "spearman"), "\n")
f <- fread(file.path(D, "fig5a.tsv")); f <- f[match(UNI, gene)]
ck("fig5a d_lcd", max(abs(f$d_lcd - lc$d)) < 1e-9, max(abs(f$d_lcd - lc$d))); ck("fig5a d_vlcd", max(abs(f$d_vlcd - vl$d)) < 1e-9); ck("fig5a groups", all(f$changed == grp)); ck("fig5a nrow", nrow(fread(file.path(D, "fig5a.tsv"))) == length(UNI))
cat("5a threshold |d|: LCD min changed", min(abs(lc$d[lc$q < .05])), " VLCD", min(abs(vl$d[vl$q < .05])), "\n")
# bootstrap of participants (both arms), sd -> interval, for comparison with printed 0.49-0.90
set.seed(1); DL <- diffm(E$vink[UNI, ], P["vink"], "baseline_to_end_LCD"); DV <- diffm(E$vink[UNI, ], P["vink"], "baseline_to_end_VLCD")
fd <- function(M) { mu <- rowMeans(M); s <- sqrt(rowSums((M - mu)^2) / (ncol(M) - 1)); ifelse(s > 0, mu / s, 0) }
bs <- replicate(300, cor(fd(DL[, sample(24, 24, TRUE)]), fd(DV[, sample(24, 24, TRUE)]), method = "spearman"))
r0 <- cor(lc$d, vl$d, method = "spearman"); cat(sprintf("5a my bootstrap (B=300): sd %.3f mean %.3f -> est+-1.96sd %.2f to %.2f ; percentile %.2f to %.2f\n", sd(bs), mean(bs), r0 - 1.96 * sd(bs), r0 + 1.96 * sd(bs), quantile(bs, .025), quantile(bs, .975)))
## Fig 5b
L <- expr("gse83452_liver"); cat("liver dim", dim(L), "\n"); di <- st(diffm(L, "gse83452_liver", "baseline_to_end_diet")); su <- st(diffm(L, "gse83452_liver", "baseline_to_end_surgery"))
cat("5b n:", di$n[1], su$n[1], " diet fdr05:", sum(di$q < .05), " surgery fdr05:", sum(su$q < .05), " genes:", nrow(di), " NA d:", sum(is.na(di$d)), sum(is.na(su$d)), "\n")
g5 <- ifelse(di$q < .05 & su$q < .05, "Both routes", ifelse(di$q < .05, "Diet only", ifelse(su$q < .05, "Surgery only", "Neither"))); print(table(g5)); cat("5b Spearman:", cor(di$d, su$d, method = "spearman"), "\n")
f <- fread(file.path(D, "fig5b.tsv")); ck("fig5b genes order", all(f$gene == di$gene)); ck("fig5b d_diet", max(abs(f$d_diet - di$d)) < 1e-9); ck("fig5b d_surgery", max(abs(f$d_surgery - su$d)) < 1e-9); ck("fig5b groups", all(f$changed == g5))
cat("5b the 11 diet genes:\n"); print(data.table(gene = di$gene, d_diet = round(di$d, 2), d_surg = round(su$d, 2), q_d = signif(di$q, 2), q_s = signif(su$q, 2))[di$q < .05])
## Fig 4b
x <- as.data.table(read_excel(file.path(ROOT, "data/proteome/raw/yousri_tables_s003.xlsx"), sheet = "Supplementary_Table1", col_names = FALSE, .name_repair = "minimal"))
setnames(x, paste0("V", seq_len(ncol(x)))); y <- x[-(1:3)][!is.na(V1)]; num <- function(v) suppressWarnings(as.numeric(v)); y <- y[!is.na(num(V11))]
cat("Yousri rows:", nrow(y), " dup proteins:", anyDuplicated(y$V1), " V1==V9:", all(y$V1 == y$V9), "\n")
yy <- data.table(protein = y$V1, n41 = num(y$V10), n21 = num(y$V13), t2 = num(y$V14), p2 = num(y$V15), n42 = num(y$V16), tl = num(y$V17), pl = num(y$V18), t12 = num(y$V11), p12 = num(y$V12))
cat("N ranges: 2y-base", range(yy$n21), " 12y-base", range(yy$n41), " 12y-2y", range(yy$n42), " NA:", sum(is.na(yy$t2)), sum(is.na(yy$p2)), sum(is.na(yy$tl)), sum(is.na(yy$pl)), "\n")
# does the t match the p given N? sign convention check: t>0 means higher at exam 2?
cat("p from t check (2y): max abs log10 ratio", max(abs(log10(2 * pt(abs(yy$t2), yy$n21 - 1, lower.tail = FALSE)) - log10(yy$p2))), "\n")
m <- data.table(protein = y$V1, m1 = num(y$V2), m2 = num(y$V4), m4 = num(y$V6)); cat("sign(t2)==sign(mean2-mean1):", mean(sign(yy$t2) == sign(m$m2 - m$m1)), " sign(tl)==sign(mean4-mean2):", mean(sign(yy$tl) == sign(m$m4 - m$m2)), "\n")
yy[, q2 := p.adjust(p2, "BH")][, ql := p.adjust(pl, "BH")]; z <- yy[q2 < .05]
z[, late := ifelse(ql >= .05, "No change between 2 and 12 years", ifelse(sign(tl) != sign(t2), "Moved back", "Moved further"))]; cat("4b: changed at 2y", nrow(z), "\n"); print(table(z$late))
f <- fread(file.path(D, "fig4b.tsv")); ck("fig4b proteins", setequal(f$protein, z$protein) && nrow(f) == nrow(z)); f <- f[match(z$protein, protein)]; ck("fig4b t_2y", max(abs(f$t_2y - z$t2)) < 1e-9); ck("fig4b t_late", max(abs(f$t_late - z$tl)) < 1e-9); ck("fig4b late", all(f$late == z$late))
cat("4b: n range among the 866: 2y", range(z$n21), " late", range(z$n42), "\n")
## Fig 6a
bb <- fread(file.path(ROOT, "data/proteome/reversal_olink_bbs.tsv")); cat("BBS rows", nrow(bb), " multi-UniProt:", sum(grepl("[|;, ]", bb$UniProt)), " NA uni:", sum(is.na(bb$UniProt) | bb$UniProt == ""), "\n")
oneper <- function(dt) { dt <- dt[!is.na(UniProt) & !is.na(z) & !is.na(p)]; dt <- dt[, .(UniProt = unlist(strsplit(UniProt, "[|;, ]+"))), by = .(rid = seq_len(nrow(dt)), gene, z, p)]; dt <- dt[grepl("^[A-Z][A-Z0-9]{5,9}$", UniProt)]; dt <- dt[order(p)]; dt <- dt[!duplicated(UniProt)]; dt[, q := p.adjust(p, "BH")]; dt }
b1 <- oneper(bb[, .(UniProt = as.character(UniProt), gene, z = rev_beta / rev_se, p = rev_p)]); cat("BBS one-per:", nrow(b1), " changed:", sum(b1$q < .05), "\n")
an <- as.data.table(read_excel(file.path(ROOT, "data/proteome/raw/yousri_tables_s003.xlsx"), sheet = "Annotation", skip = 1)); an <- an[!duplicated(Protein)]
y1 <- oneper(data.table(UniProt = as.character(an$UniProt[match(yy$protein, an$Protein)]), gene = an$EntrezGeneSymbol[match(yy$protein, an$Protein)], z = yy$t2, p = yy$p2)); cat("Yousri one-per:", nrow(y1), " changed:", sum(y1$q < .05), "\n")
sh <- intersect(b1$UniProt, y1$UniProt); a6 <- data.table(u = sh, zb = b1$z[match(sh, b1$UniProt)], zy = y1$z[match(sh, y1$UniProt)], ch = b1$q[match(sh, b1$UniProt)] < .05)
cat("6a shared:", length(sh), " changed in BBS:", sum(a6$ch), " Spearman:", cor(a6$zb, a6$zy, method = "spearman"), "\n")
cat("6a same-sign among changed:", mean((sign(a6$zb) == sign(a6$zy))[a6$ch]), "; BBS FDR using file rev_q instead:", sum(bb$rev_q[match(sh, bb$UniProt)] < .05, na.rm = TRUE), "\n")
f <- fread(file.path(D, "fig6a.tsv")); ck("fig6a set", setequal(f$uniprot, sh)); f <- f[match(sh, uniprot)]; ck("fig6a z_bbs", max(abs(f$z_bbs - a6$zb)) < 1e-9); ck("fig6a z_yousri", max(abs(f$z_yousri - a6$zy)) < 1e-9); ck("fig6a changed", all(f$changed_bbs == a6$ch))
cat("6a Yousri N range for the shared proteins:", range(yy$n21[match(y1$gene[match(sh, y1$UniProt)], an$EntrezGeneSymbol[match(yy$protein, an$Protein)])], na.rm = TRUE), "\n")
## Fig 2
core <- fread(file.path(A, "p13_core_genes.tsv")); cat("core:", nrow(core), table(core$direction), "\n")
# independent core rule: same direction FDR<.05 in >=3 of 4 diet cohorts, opposite in none
U4 <- Reduce(intersect, lapply(E[c("dio", "vink", "camp", "vb")], rownames)); cat("U4:", length(U4), "\n"); S4 <- lapply(c(dio = "dio", vink = "vink", camp = "camp", vb = "vb"), function(k) st(diffm(E[[k]][U4, ], P[k], "baseline_to_end"))); cat("sig per cohort in U4:", sapply(S4, function(x) sum(x$q < .05)), "\n")
dm <- sapply(S4, function(s) s$d); qm <- sapply(S4, function(s) s$q); rownames(dm) <- U4; UNI0 <- UNI; UNIc <- U4
up <- rowSums(qm < .05 & dm > 0); dn <- rowSums(qm < .05 & dm < 0); mycore <- c(U4[up >= 3 & dn == 0], U4[dn >= 3 & up == 0]); cat("my core:", length(mycore), " up", sum(up >= 3 & dn == 0), " down", sum(dn >= 3 & up == 0), " == p13:", setequal(mycore, core$gene), "\n")
f <- fread(file.path(D, "fig2c.tsv")); ck("fig2c genes", setequal(f$gene, core$gene))
for (k in c(dio = "DiOGenes", vink = "Vink et al.", camp = "Campbell et al.", vb = "Van Bussel et al.")) NULL
nm <- c(dio = "DiOGenes", vink = "Vink et al.", camp = "Campbell et al.", vb = "Van Bussel et al."); for (k in names(nm)) ck(paste("fig2c d", nm[k], "vs my recompute"), max(abs(f[[nm[k]]] - dm[f$gene, k])) < 1e-9, max(abs(f[[nm[k]]] - dm[f$gene, k])))
ck("fig2c mean_d", max(abs(f$mean_d - rowMeans(dm[f$gene, ]))) < 1e-9); ck("fig2c order: up first, mean_d desc", all(f$direction == rep(c("up", "down"), c(244, 340))) && !is.unsorted(rev(f$mean_d[1:244])) && !is.unsorted(rev(f$mean_d[245:584])))
ck("fig2c direction vs sign(mean_d)", all((f$direction == "up") == (f$mean_d > 0)))
gm <- readLines(file.path(A, "gene_sets/Reactome_Pathways_2024.gmt")); fa <- strsplit(gm[grepl("^Fatty Acid Metabolism\t", gm)], "\t")[[1]][-(1:2)]; cat("Reactome FA set size", length(fa), " lines matching:", sum(grepl("^Fatty Acid Metabolism\t", gm)), "\n")
cat("FA in core:", sum(core$gene %in% fa), " fell:", sum(core$gene %in% fa & core$direction == "down"), " rose:", core$gene[core$gene %in% fa & core$direction == "up"], "\n"); ck("fig2c fatty flag", all(f$fatty_acid == (f$gene %in% fa)))
cat("ribosomal flagged:", sum(f$ribosomal), ":", f$gene[f$ribosomal], "\n other RP-like core genes not flagged:", f$gene[grepl("^(RP[LS]|MRP|RPLP|RPSA)", f$gene) & !f$ribosomal], "\n")
# 2d
ms <- fread(file.path(A, "metsim_bmi_reference.tsv")); cat("metsim rows", nrow(ms), " genes", uniqueN(ms$gene), " probes/gene >1:", sum(table(ms$gene) > 1), "\n")
g1 <- ms[!is.na(bmi_beta) & !is.na(bmi_p) & gene != "---"]; g1 <- g1[!duplicated(gene)]; g1[, q := p.adjust(bmi_p, "BH")]; gs <- g1[q < .05]
d2 <- core[gene %in% gs$gene]; d2[, beta := gs$bmi_beta[match(gene, gs$gene)]]; d2[, opp := sign(ifelse(direction == "up", 1, -1)) != sign(beta)]; cat("2d (first probe per gene, BH over genes): n", nrow(d2), " opposite", sum(d2$opp), sprintf("%.1f%%", 100 * mean(d2$opp)), "\n")
f <- fread(file.path(D, "fig2d.tsv")); ck("fig2d set", setequal(f$gene, d2$gene)); f <- f[match(d2$gene, gene)]; ck("fig2d beta", max(abs(f$bmi_beta - d2$beta)) < 1e-12); ck("fig2d opposite", all(f$opposite == d2$opp)); cat("fig2d beta range", range(f$bmi_beta), "\n")
# sensitivity: most significant probe per gene; file's own bmi_q
g2 <- ms[!is.na(bmi_beta) & gene != "---"][order(bmi_p)]; g2 <- g2[!duplicated(gene)]; g2[, q := p.adjust(bmi_p, "BH")]; gs2 <- g2[q < .05]; d3 <- core[gene %in% gs2$gene]; o3 <- sign(ifelse(d3$direction == "up", 1, -1)) != sign(gs2$bmi_beta[match(d3$gene, gs2$gene)]); cat("2d sensitivity (min-p probe per gene): n", nrow(d3), " opposite", sum(o3), "\n")
cat("is first probe per gene the min-p one? share:", mean(g1$probe == g2$probe[match(g1$gene, g2$gene)]), "; file sorted by?", head(ms$probe, 3), "\n")
# 2e
f <- fread(file.path(D, "fig2e.tsv")); e25 <- core[gene %in% fa & direction == "down"]; ck("fig2e 25 genes", setequal(f$gene, e25$gene) && nrow(f) == 25); for (k in names(nm)) ck(paste("fig2e", nm[k]), max(abs(f[[nm[k]]] - dm[f$gene, k])) < 1e-9)
kq <- st(diffm(E$kerr[intersect(U4, rownames(E$kerr)), ], P["kerr"], "baseline_to_end")); ck("fig2e bypass d vs my Kerr d", max(abs(f[["Gastric bypass, 2 years"]] - kq$d[match(f$gene, kq$gene)])) < 1e-9); ck("fig2e bypass q", max(abs(f$q_bypass_2y - kq$q[match(f$gene, kq$gene)])) < 1e-9); cat("2e: bypass positive:", sum(f[["Gastric bypass, 2 years"]] > 0), " positive at FDR<.05:", sum(f[["Gastric bypass, 2 years"]] > 0 & f$q_bypass_2y < .05), "\n"); ck("fig2e order by DiOGenes", !is.unsorted(f$DiOGenes))
# 2a / 2b
p12 <- fread(file.path(A, "p12_v2.tsv")); f <- fread(file.path(D, "fig2a.tsv")); rn <- c(gse141221_adipose = "DiOGenes", gse77962_adipose = "Vink et al.", gse43471_adipose = "Campbell et al.", gse84046_adipose = "Van Bussel et al."); kk <- c(DiOGenes = "dio", `Vink et al.` = "vink", `Campbell et al.` = "camp", `Van Bussel et al.` = "vb")
p12[, first := rn[discovery]][, second := rn[replication]]; mm <- merge(f, p12, by = c("first", "second"), suffixes = c("", ".s")); ck("fig2a 12 rows vs p12_v2", nrow(mm) == 12 && all(abs(mm$same_sign - mm$same_sign.s) < 1e-12 & abs(mm$same_sign_lo - mm$same_sign_lo.s) < 1e-12 & abs(mm$same_sign_hi - mm$same_sign_hi.s) < 1e-12 & abs(mm$chance - mm$chance.s) < 1e-12 & abs(mm$same_sign_ceiling - mm$same_sign_ceiling.s) < 1e-12))
for (i in seq_len(nrow(f))) { a <- S[[kk[f$first[i]]]]; b <- S[[kk[f$second[i]]]]; dsc <- a$q < .05; ss <- mean(sign(a$d[dsc]) == sign(b$d[dsc])); fa_ <- mean(a$d[dsc] > 0); fb_ <- mean(b$d > 0); ch <- fa_ * fb_ + (1 - fa_) * (1 - fb_)
  cat(sprintf("2a %-18s -> %-18s k %5d(file %5d) same %.4f(file %.4f) chance %.4f(file %.4f) rho %.4f %s\n", f$first[i], f$second[i], sum(dsc), f$k_disc_fdr05[i], ss, f$same_sign[i], ch, f$chance[i], cor(a$d, b$d, method = "spearman"), ifelse(sum(dsc) == f$k_disc_fdr05[i] && abs(ss - f$same_sign[i]) < 1e-9 && abs(ch - f$chance[i]) < 1e-9, "OK", "DIFF"))) }
f <- fread(file.path(D, "fig2b.tsv")); for (i in seq_len(nrow(f))) { r <- cor(S[[kk[f$first[i]]]]$d, S[[kk[f$second[i]]]]$d, method = "spearman"); s1 <- p12[first == f$first[i] & second == f$second[i]]; s2 <- p12[first == f$second[i] & second == f$first[i]]
  cat(sprintf("2b %s - %s rho %.4f (file %.4f) lo/hi file %.3f %.3f src %.3f %.3f ; ref file %.4f %.4f src ceilings %.4f %.4f %s\n", f$first[i], f$second[i], r, f$rho[i], f$rho_lo[i], f$rho_hi[i], s1$rho_lo, s1$rho_hi, f$ref_lo[i], f$ref_hi[i], s1$rho_ceiling, s2$rho_ceiling, ifelse(abs(r - f$rho[i]) < 1e-9 && abs(f$rho_lo[i] - s1$rho_lo) < 1e-12, "OK", "DIFF")))
  cat(sprintf("     reverse-direction interval in p12_v2: %.3f to %.3f\n", s2$rho_lo, s2$rho_hi)) }
saveRDS(list(S = S, UNI = UNI, dm = dm), "S.rds")
## Fig 3b
l <- fread(file.path(A, "p7_lipogenesis_effects.tsv")); f <- fread(file.path(D, "fig3b.tsv")); V <- list(c("DiOGenes", "End of diet", "gse141221_adipose", "baseline_to_end_all3"), c("DiOGenes", "Later visit", "gse141221_adipose", "baseline_to_stable"), c("Vink", "End of diet", "gse77962_adipose", "baseline_to_end_all3"), c("Vink", "Later visit", "gse77962_adipose", "baseline_to_stable"), c("Kerr, gastric bypass", "2 years", "gse199063_adipose", "baseline_to_end"), c("Kerr, gastric bypass", "5 years", "gse199063_adipose", "baseline_to_year5"))
G <- c("ACLY", "ACACA", "FASN", "ELOVL6", "SCD"); pk <- c(gse141221_adipose = "dio", gse77962_adipose = "vink", gse199063_adipose = "kerr"); bad <- 0
for (v in V) { Dm <- diffm(E[[pk[v[3]]]][G, ], v[3], v[4]); n <- ncol(Dm); mu <- rowMeans(Dm); se <- apply(Dm, 1, sd) / sqrt(n); lo <- mu - qt(.975, n - 1) * se; hi <- mu + qt(.975, n - 1) * se; lo2 <- mu - 1.96 * se
  for (g in G) { r <- f[cohort == v[1] & visit == v[2] & gene == g]; s <- l[panel == v[3] & contrast == v[4] & gene == g]; ok <- nrow(r) == 1 && nrow(s) == 1 && abs(r$mean_log2_change - s$mean_log2_change) < 1e-12 && abs(r$lo - s$lo) < 1e-12 && abs(r$hi - s$hi) < 1e-12 && r$n == s$n && abs(r$mean_log2_change - mu[g]) < 1e-9 && r$n == n; tci <- abs(r$lo - lo[g]) < 1e-6; zci <- abs(r$lo - lo2[g]) < 1e-6
    if (!ok || !(tci || zci)) { bad <- bad + 1; cat("3b DIFF", v, g, r$mean_log2_change, mu[g], r$lo, lo[g], lo2[g], "\n") }; if (g == "SCD") cat(sprintf("3b %s | %s n=%d SCD mean %.3f CI %.3f..%.3f (%s)\n", v[1], v[2], n, mu[g], r$lo, r$hi, ifelse(tci, "t interval", ifelse(zci, "normal 1.96", "other")))) } }
ck("fig3b 30 values == p7_lipogenesis_effects.tsv and == my recompute from matrices", bad == 0 && nrow(f) == 30)
cat("Kerr matrix value range (is it log2?):", range(E$kerr, na.rm = TRUE), " quantiles", quantile(E$kerr, c(.01, .5, .99), na.rm = TRUE), "\n")
## Fig 3c
b <- fread(file.path(A, "p7_between.tsv")); b <- b[replication == "gse199063_adipose" & rep_contrast == "baseline_to_end"]; print(b[, .(discovery, disc_contrast, disc_phase, n_disc, n_rep, n_genes, rho, rho_lo, rho_hi)])
f <- fread(file.path(D, "fig3c.tsv")); kd <- st(diffm(E$kerr[UNI, ], P["kerr"], "baseline_to_end"))$d
R3 <- list(c("dio", "baseline_to_end_all3"), c("dio", "baseline_to_stable"), c("vink", "baseline_to_end_all3"), c("vink", "baseline_to_stable"), c("vb", "baseline_to_end"), c("camp", "baseline_to_end"))
for (i in 1:6) { s <- st(diffm(E[[R3[[i]][1]]][UNI, ], P[R3[[i]][1]], R3[[i]][2])); r <- cor(s$d, kd, method = "spearman"); cat(sprintf("3c %-10s %-28s n %d (file %d) rho %.4f (file %.4f) %s\n", f$cohort[i], f$phase[i], s$n[1], f$n[i], r, f$rho[i], ifelse(abs(r - f$rho[i]) < 1e-9 && s$n[1] == f$n[i], "OK", "DIFF"))) }
g7 <- expr("gse70529_adipose"); u7 <- intersect(UNI, rownames(g7)); s7 <- st(diffm(g7[u7, ], "gse70529_adipose", "baseline_to_end")); cat("3c GSE70529: genes", length(u7), " n", s7$n[1], " rho", cor(s7$d, kd[match(u7, UNI)], method = "spearman"), " file", f$rho[7], "\n")
## Fig 4a / 3a / 6b / 7c: file-to-file
p8 <- fread(file.path(A, "p8_summary.tsv")); f <- fread(file.path(D, "fig4a.tsv")); ck("fig4a", all(abs(f$estimate - p8[match(c("rho_2y_5y", "rho_2y_2y"), statistic)]$estimate) < 1e-12 & abs(f$lo - p8[match(c("rho_2y_5y", "rho_2y_2y"), statistic)]$lo) < 1e-12 & abs(f$hi - p8[match(c("rho_2y_5y", "rho_2y_2y"), statistic)]$hi) < 1e-12)); print(f)
w <- fread(file.path(A, "p7_extra_within_ci.tsv"))[statistic == "retained"]; f <- fread(file.path(D, "fig3a.tsv")); ck("fig3a", all(abs(f$estimate - w$estimate) < 1e-12 & abs(f$lo - w$lo) < 1e-12 & abs(f$hi - w$hi) < 1e-12 & f$n == w$n))
d <- fread(file.path(A, "p15_direction.tsv")); f <- fread(file.path(D, "fig6b.tsv")); for (i in 1:5) { s <- d[grepl(paste0("changed, ", f$key[i], " "), set, fixed = TRUE)]; cat(sprintf("6b %-10s file %d of %d (%.4f) src %d of %d (%.4f) rows %d %s\n", f$key[i], f$opposite_to_bmi[i], f$with_reference[i], f$share[i], s$opposite_to_bmi, s$with_reference, s$share, nrow(s), ifelse(nrow(s) == 1 && s$opposite_to_bmi == f$opposite_to_bmi[i] && s$with_reference == f$with_reference[i] && abs(s$share - f$share[i]) < 1e-12 && abs(f$share[i] - f$opposite_to_bmi[i] / f$with_reference[i]) < 1e-12, "OK", "DIFF"))) }
