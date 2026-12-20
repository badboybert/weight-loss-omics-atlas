suppressMessages(library(data.table))
A <- "04_analysis/"; E <- function(p, c) { x <- fread(paste0(A, "effects/", p, "__", c, ".tsv")); x[, d := mean_change / sd_change]; x }
bhq <- function(p) p.adjust(p, "BH")
sp <- function(x, y) cor(x, y, method = "spearman")
P <- c(vb = "gse84046_adipose", dio = "gse141221_adipose", cam = "gse43471_adipose", vink = "gse77962_adipose", byp = "gse199063_adipose")
X <- lapply(P, E, c = "baseline_to_end")
U5 <- Reduce(intersect, lapply(X, `[[`, "gene")); U4 <- Reduce(intersect, lapply(X[1:4], `[[`, "gene"))
cat("U5", length(U5), "U4", length(U4), " n:", sapply(X, function(x) x$n[1]), "\n")
sub <- function(x, U) { y <- x[match(U, gene)]; y[, q := bhq(p)]; y }
X5 <- lapply(X, sub, U = U5); X4 <- lapply(X[1:4], sub, U = U4)
cat("changed in U5:", sapply(X5, function(x) sum(x$q < .05)), "\n")
cat("changed in U4:", sapply(X4, function(x) sum(x$q < .05)), "\n")
# rho between diet cohorts over U5
r <- c(); ss <- c(); ch <- c()
for (a in 1:4) for (b in 1:4) if (a != b) { r <- c(r, sp(X5[[a]]$d, X5[[b]]$d)); k <- X5[[a]]$q < .05
  ss <- c(ss, mean(sign(X5[[a]]$d[k]) == sign(X5[[b]]$d[k]))); pa <- mean(X5[[a]]$d[k] > 0); pb <- mean(X5[[b]]$d > 0); ch <- c(ch, pa*pb + (1-pa)*(1-pb)) }
cat("diet-diet rho range", round(range(r), 3), " same-dir", round(range(ss), 3), " chance", round(range(ch), 3), "\n")
cat("diet->bypass rho:", sapply(1:4, function(a) round(sp(X5[[a]]$d, X5$byp$d), 3)), "\n")
# U4: same direction in all four; opposite sig
S <- sapply(X4, function(x) sign(x$d)); Q <- sapply(X4, function(x) x$q < .05)
cat("all four same sign:", round(mean(abs(rowSums(S)) == 4), 4), "\n")
up <- rowSums(Q & S > 0); dn <- rowSums(Q & S < 0)
cat("changed in >=1:", sum(up + dn > 0), " opposite sig in two:", sum(up > 0 & dn > 0), "\n")
core_up <- up >= 3 & dn == 0; core_dn <- dn >= 3 & up == 0
cat("core", sum(core_up | core_dn), "up", sum(core_up), "down", sum(core_dn), "all4", sum(up == 4 | dn == 4), "\n")
core <- data.table(gene = U4, dir = ifelse(core_up, 1, ifelse(core_dn, -1, 0)))[dir != 0]
# Reactome FA
gm <- readLines(paste0(A, "gene_sets/Reactome_Pathways_2024.gmt")); fa <- strsplit(gm[grepl("^Fatty Acid Metabolism\t", gm)], "\t")[[1]][-(1:2)]
faU <- intersect(fa, U4); k <- sum(core[dir == -1]$gene %in% faU)
cat("FA term genes in U4", length(faU), "core-down in FA", k, " hypergeom p", phyper(k - 1, length(faU), length(U4) - length(faU), sum(core_dn), lower.tail = FALSE), " core-up in FA:", sum(core[dir == 1]$gene %in% faU), "\n")
# BH across Reactome terms 15-500 for core_down
terms <- lapply(strsplit(gm, "\t"), function(z) list(n = z[1], g = intersect(z[-(1:2)], U4))); terms <- terms[sapply(terms, function(t) length(t$g) >= 15 & length(t$g) <= 500)]
pv <- sapply(terms, function(t) phyper(sum(core[dir == -1]$gene %in% t$g) - 1, length(t$g), length(U4) - length(t$g), sum(core_dn), lower.tail = FALSE))
fq <- bhq(pv); cat("Reactome terms tested", length(terms), " FA FDR", signif(fq[sapply(terms, `[[`, "n") == "Fatty Acid Metabolism"], 2), " terms FDR<.05:", sum(fq < .05), "\n")
cat("SCD FADS1 FADS2 LEP in core down:", core[gene %in% c("SCD","FADS1","FADS2","LEP")]$dir, " ACACA ACLY ELOVL6 FASN core dir:", paste(core[gene %in% c("ACACA","ACLY","ELOVL6","FASN")]$gene, core[gene %in% c("ACACA","ACLY","ELOVL6","FASN")]$dir), "\n")
rp <- core[dir == 1 & grepl("^RP[LS]P?[0-9]|^RPSA$|^RPLP", gene)]; cat("ribosomal core-up:", nrow(rp), paste(rp$gene, collapse = " "), "\n")
cat("other RP-like up:", paste(core[dir == 1 & grepl("^RP|^MRP", gene) & !gene %in% rp$gene]$gene, collapse = " "), "\n")
# core in bypass
bU <- sub(X$byp, intersect(X$byp$gene, U4)); m <- merge(core, bU, by = "gene")
same <- sign(m$d) == m$dir
cat("core measured in bypass", nrow(m), "same sign", sum(same), "same sig", sum(same & m$q < .05), "opp sig", sum(!same & m$q < .05), "\n")
mf <- m[gene %in% faU & dir == -1]; cat("FA core-down in bypass:", nrow(mf), " positive after bypass:", sum(mf$d > 0), paste(mf[d > 0]$gene, collapse = ","), " of which sig:", sum(mf$d > 0 & mf$q < .05), "\n")
# METSIM
g <- fread("../data/features/bmi_axis_transcriptome.tsv"); g <- g[complete.cases(g)]; g <- g[!duplicated(gene)]; g[, q := bhq(bmi_p)]
cat("METSIM genes", nrow(g), " FDR<.05:", sum(g$q < .05), "\n"); print(g[gene %in% c("ACLY","ACACA","FASN","ELOVL6","SCD","LEP"), .(gene, bmi_beta, q)])
gs <- g[q < .05]; mc <- merge(core, gs, by = "gene"); opp <- mc$dir != sign(mc$bmi_beta)
pa <- mean(mc$dir > 0); pb <- mean(gs$bmi_beta > 0)
cat("core with ref", nrow(mc), "opposite", sum(opp), round(mean(opp), 3), " chance opp:", round(pa*(1-pb) + (1-pa)*pb, 3), "\n")
mfa <- mc[gene %in% faU & dir == -1]; cat("FA fell with ref", nrow(mfa), "opp", sum(mfa$bmi_beta > 0), "with", sum(mfa$bmi_beta < 0), "\n")
b5 <- X5$byp[q < .05]; mb <- merge(b5, gs, by = "gene"); cat("bypass changed (U5)", nrow(b5), "with ref", nrow(mb), "opp", sum(sign(mb$d) != sign(mb$bmi_beta)), round(mean(sign(mb$d) != sign(mb$bmi_beta)), 3), "\n")
# three-visit
T3 <- list(dio = lapply(c(e = "baseline_to_end_all3", s = "baseline_to_stable", r = "end_to_stable"), function(c) E(P["dio"], c)),
           vink = lapply(c(e = "baseline_to_end_all3", s = "baseline_to_stable", r = "end_to_stable"), function(c) E(P["vink"], c)))
for (nm in names(T3)) { z <- lapply(T3[[nm]], sub, U = U5); cat(nm, "n", z$e$n[1], " changed U5 end/stable/rebound:", sapply(z, function(x) sum(x$q < .05)), "\n")
  cat("   rho with bypass end:", round(sp(z$e$d, X5$byp$d), 3), " later:", round(sp(z$s$d, X5$byp$d), 3), "\n")
  print(z$e[gene %in% c("ACLY","ACACA","FASN","ELOVL6","SCD","LEP"), .(gene, end = round(mean_change, 3), q_end = signif(q, 2))][z$s[gene %in% c("ACLY","ACACA","FASN","ELOVL6","SCD","LEP"), .(gene, later = round(mean_change, 3), q_later = signif(q, 2))], on = "gene"])
  cs <- merge(core, sub(T3[[nm]]$s, intersect(T3[[nm]]$s$gene, U4)), by = "gene"); cat("   core same sign later:", sum(sign(cs$d) == cs$dir), "of", nrow(cs), "\n") }
for (nm in c("vb", "cam", "byp")) print(X5[[nm]][gene %in% c("ACLY","ACACA","FASN","ELOVL6","SCD","LEP"), .(panel = nm, gene, mc = round(mean_change, 3), q = signif(q, 2))])
b5y <- sub(E(P["byp"], "baseline_to_year5"), U5); print(b5y[gene %in% c("ACLY","ACACA","FASN","ELOVL6","SCD","LEP"), .(gene, y5 = round(mean_change, 3), q = signif(q, 2), n)])
cat("bypass 2y->5y changed (U5):", sum(sub(E(P["byp"], "year2_to_year5"), U5)$q < .05), "\n")
# transient part
U12 <- intersect(T3$dio$r$gene, T3$vink$r$gene); a <- sub(T3$dio$r, U12); b <- sub(T3$vink$r, U12)
both <- a$q < .05 & b$q < .05; upA <- both & a$d > 0 & b$d > 0; dnA <- both & a$d < 0 & b$d < 0
cat("U12", length(U12), " up after", sum(upA), " down after", sum(dnA), " opposite", sum(both) - sum(upA) - sum(dnA), "\n")
cat("rho end->later between cohorts (U5):", round(sp(sub(T3$dio$r, U5)$d, sub(T3$vink$r, U5)$d), 3), "\n")
# independent opposition: DiOGenes without third visit: mean_rest = (211*m_all - 107*m_3)/104
da <- X$dio[match(U12, gene)]; d3 <- T3$dio$e[match(U12, gene)]; rest <- (da$n * da$mean_change - d3$n * d3$mean_change) / (da$n - d3$n)
cat("n rest", da$n[1] - d3$n[1], " up-after genes that fell in rest:", round(mean(rest[upA] < 0), 3), " down-after genes that rose in rest:", round(mean(rest[dnA] > 0), 3), "\n")
cat("core in transient: down-then-up", sum(core[dir == -1]$gene %in% U12[upA]), " up-then-down", sum(core[dir == 1]$gene %in% U12[dnA]), "\n")
# enrichment of transient sets
enr <- function(lib, set, U) { gm <- readLines(paste0(A, "gene_sets/", lib, ".gmt")); tt <- lapply(strsplit(gm, "\t"), function(z) list(n = z[1], g = intersect(z[-(1:2)], U))); tt <- tt[sapply(tt, function(t) length(t$g) >= 15 & length(t$g) <= 500)]
  pv <- sapply(tt, function(t) phyper(sum(set %in% t$g) - 1, length(t$g), length(U) - length(t$g), length(set), lower.tail = FALSE)); o <- data.table(term = sapply(tt, `[[`, "n"), k = sapply(tt, function(t) sum(set %in% t$g)), fdr = bhq(pv)); o[order(fdr)][1:3] }
print(enr("GO_Biological_Process_2025", U12[upA], U12)); print(enr("Reactome_Pathways_2024", U12[upA], U12)); print(enr("Reactome_Pathways_2024", U12[dnA], U12)); print(enr("GO_Biological_Process_2025", U12[dnA], U12))
# Vink arms
L <- sub(E(P["vink"], "baseline_to_end_LCD"), U5); V <- sub(E(P["vink"], "baseline_to_end_VLCD"), U5)
cat("Vink arms n", L$n[1], V$n[1], " changed LCD", sum(L$q < .05), "VLCD", sum(V$q < .05), " rho arms", round(sp(L$d, V$d), 3), " rho bypass LCD", round(sp(L$d, X5$byp$d), 3), "VLCD", round(sp(V$d, X5$byp$d), 3), " median sd LCD/VLCD", round(median(L$sd_change), 3), round(median(V$sd_change), 3), "\n")
# liver
Ld <- E("gse83452_liver", "baseline_to_end_diet"); Ls <- E("gse83452_liver", "baseline_to_end_surgery"); Lall <- E("gse83452_liver", "baseline_to_end")
cat("liver genes", nrow(Ls), " n", Ld$n[1], Ls$n[1], " changed diet", sum(bhq(Ld$p) < .05), "surgery", sum(bhq(Ls$p) < .05), " rho", round(sp(Ld$d, Ls$d[match(Ld$gene, Ls$gene)]), 3), " median sd", round(median(Ld$sd_change), 3), round(median(Ls$sd_change), 3), "\n")
lU <- sub(Lall, intersect(Lall$gene, U4)); ml <- merge(core, lU, by = "gene"); sl <- sign(ml$d) == ml$dir
cat("core in liver", nrow(ml), "same sign", sum(sl), "same sig", sum(sl & ml$q < .05), "opp sig", sum(!sl & ml$q < .05), " binom p", binom.test(sum(sl), nrow(ml))$p.value, "\n")
# GSE70529
g7 <- E("gse70529_adipose", "baseline_to_end"); U7 <- intersect(U5, g7$gene); cat("GSE70529 n", g7$n[1], "U", length(U7), " rho bypass 2y:", round(sp(g7$d[match(U7, g7$gene)], X$byp$d[match(U7, X$byp$gene)]), 3), "\n")
ref <- fread(paste0(A, "p16_reference.tsv")); cat("ref draws", nrow(ref), " E_2y range", round(range(ref$E_2y), 3), " S_2y range", round(range(ref$S_2y), 3), " S q97.5", round(quantile(ref$S_2y, .975), 3), " share S<obs", mean(ref$S_2y < 0.4688), "\n")
