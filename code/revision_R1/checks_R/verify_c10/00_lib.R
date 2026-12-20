A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
V <- file.path(A04, "verify_c10")
suppressMessages(library(matrixStats))
ps <- function(M) { n <- ncol(M); m <- rowMeans(M); s <- rowSds(M); d <- ifelse(s > 0, m / s, 0); p <- 2 * pt(-abs(d) * sqrt(n), n - 1)
  list(d = d, p = p, q = p.adjust(p, "BH"), m = m, sd = s, n = n) }
dst <- function(M) { m <- rowMeans(M); s <- rowSds(M); ifelse(s > 0, m / s, 0) }
sp <- function(x, y) cor(rank(x), rank(y))
read_gmt <- function(f) { L <- readLines(f, encoding = "UTF-8", warn = FALSE); z <- strsplit(L, "\t", fixed = TRUE); s <- lapply(z, function(v) unique(v[-(1:2)])); names(s) <- vapply(z, `[`, "", 1); stopifnot(length(s) > 500, !any(duplicated(names(s)))); s }
LIBS <- c(GO_BP = "GO_Biological_Process_2025", Reactome = "Reactome_Pathways_2024")
GMT <- lapply(LIBS, function(n) read_gmt(file.path(A04, "gene_sets", paste0(n, ".gmt"))))
# ORA: U universe vector; sets named list. annotated_only = restrict universe (and input) to genes in >= 1 tested term of the library
ora <- function(U, sets, annotated_only = FALSE, lo = 15, hi = 500) { out <- NULL
  for (lab in names(GMT)) { lib <- lapply(GMT[[lab]], intersect, U); sz <- lengths(lib); lib <- lib[sz >= lo & sz <= hi]
    UU <- if (annotated_only) unique(unlist(lib)) else U
    for (dn in names(sets)) { inp <- intersect(sets[[dn]], UU); k <- vapply(lib, function(s) sum(s %in% inp), 1L); K <- lengths(lib)
      p <- phyper(k - 1, K, length(UU) - K, length(inp), lower.tail = FALSE)
      out <- rbind(out, data.frame(library = lab, direction = dn, term = names(lib), term_genes = K, input_genes = length(inp), overlap = k, expected = K * length(inp) / length(UU), p = p, fdr = p.adjust(p, "BH"), universe = length(UU), stringsAsFactors = FALSE)) } }
  out$fold <- out$overlap / out$expected; out }
cmp_enr <- function(mine, file, label) { f <- read.delim(file.path(A04, file), quote = "", stringsAsFactors = FALSE, check.names = FALSE)
  km <- paste(mine$library, mine$direction, mine$term, sep = "|"); kf <- paste(f$library, f$direction, f$term, sep = "|")
  cat(sprintf("%s: rows file %d mine %d; keys only file %d only mine %d\n", label, nrow(f), nrow(mine), length(setdiff(kf, km)), length(setdiff(km, kf))))
  j <- match(kf, km); stopifnot(!anyNA(j)); m <- mine[j, ]
  rel <- function(a, b) max(abs(a - b) / pmax(abs(b), 1e-300))
  cat(sprintf("   term size diff rows %d | input_genes diff rows %d | overlap diff rows %d | max rel diff p %.2e | max rel diff fdr %.2e | max abs diff log10 p %.2e | fdr<0.05 status differs %d\n",
      sum(m$term_genes != f$term_genes_in_U12), sum(m$input_genes != f$input_genes), sum(m$overlap != f$overlap), rel(m$p, f$p), rel(m$fdr, f$fdr), max(abs(log10(m$p) - log10(f$p))), sum((m$fdr < 0.05) != (f$fdr < 0.05))))
  bad <- which(m$overlap != f$overlap | m$term_genes != f$term_genes_in_U12 | abs(log10(m$p) - log10(f$p)) > 1e-6 | (m$fdr < 0.05) != (f$fdr < 0.05)); if (length(bad)) print(head(cbind(f[bad, c("library", "direction", "term", "term_genes_in_U12", "overlap", "p", "fdr")], m[bad, c("term_genes", "overlap", "p", "fdr")]), 20))
  print(table(paste(f$library, f$direction)[f$fdr < 0.05])); invisible(m) }
