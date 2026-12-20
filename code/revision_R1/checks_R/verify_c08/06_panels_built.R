# panels_built.tsv: n_pairs, n_genes and n_fdr05 (all genes of the panel, BH) vs my rule-B matrices
A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"; V <- file.path(A04, "verify_c08"); D <- readRDS(file.path(V, "contrasts_c08.rds"))$D$B
pb <- read.delim(file.path(A04, "panels_built.tsv"), stringsAsFactors = FALSE)
k <- c("gse84046_adipose|baseline_to_end" = "84046_end", "gse43471_adipose|baseline_to_end" = "43471_end", "gse141221_adipose|baseline_to_end" = "141221_end", "gse141221_adipose|baseline_to_end_all3" = "141221_end_all3", "gse141221_adipose|baseline_to_stable" = "141221_stable",
       "gse141221_adipose|end_to_stable" = "141221_rebound", "gse77962_adipose|baseline_to_end" = "77962_end", "gse77962_adipose|baseline_to_end_LCD" = "77962_end_LCD", "gse77962_adipose|baseline_to_end_VLCD" = "77962_end_VLCD", "gse77962_adipose|baseline_to_end_all3" = "77962_end_all3",
       "gse77962_adipose|baseline_to_stable" = "77962_stable", "gse77962_adipose|end_to_stable" = "77962_rebound", "gse199063_adipose|baseline_to_end" = "199063_2y", "gse199063_adipose|baseline_to_year5" = "199063_5y", "gse199063_adipose|year2_to_year5" = "199063_2y_to_5y")
o <- NULL
for (i in seq_len(nrow(pb))) { kk <- k[paste(pb$panel[i], pb$contrast[i], sep = "|")]; if (is.na(kk)) next; M <- D[[kk]]; n <- ncol(M); m <- rowMeans(M); s <- apply(M, 1, sd); t <- m / (s / sqrt(n)); p <- 2 * pt(-abs(t), n - 1); p[!is.finite(p)] <- 1
  o <- rbind(o, data.frame(panel = pb$panel[i], contrast = pb$contrast[i], n_file = pb$n_pairs[i], n_mine = n, genes_file = pb$n_genes[i], genes_mine = nrow(M), fdr05_file = pb$n_fdr05[i], fdr05_mine = sum(p.adjust(p, "BH") < .05))) }
print(o, row.names = FALSE); cat("rows checked", nrow(o), "of", nrow(pb), "; all equal:", all(o$n_file == o$n_mine & o$genes_file == o$genes_mine & o$fdr05_file == o$fdr05_mine), "\n")
