source("<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_p12/00_common.R")
# Gene-level log2 matrices by MY rule: mean of all probes that map to exactly one symbol.
# Also a second rule (highest overall-mean probe across ALL samples) to test sensitivity to the collapse.
collapse_top <- function(expr, sym) {
  ok <- !is.na(sym) & sym != "" & !grepl("///", sym, fixed = TRUE) & stats::complete.cases(expr)
  e <- expr[ok, , drop = FALSE]; s <- sym[ok]; o <- order(-rowMeans(e)); e <- e[o, ]; s <- s[o]
  k <- !duplicated(s); e <- e[k, ]; rownames(e) <- s[k]; e[order(rownames(e)), ]
}
res <- list()

a1 <- read_geo_annot(file.path(TX, "raw/GPL11532.annot.gz"))
for (g in c("GSE84046", "GSE77962")) {
  x <- readRDS(file.path(OUT, paste0("sm_", g, ".rds"))); sym <- a1$symbol[match(rownames(x$expr), a1$ID)]
  cat(g, "probes:", nrow(x$expr), " annotated single-symbol:", sum(!is.na(sym) & sym != "" & !grepl("///", sym)), "\n")
  res[[g]] <- list(mean = collapse_mean(x$expr, sym), top = collapse_top(x$expr, sym))
}

x <- readRDS(file.path(OUT, "sm_GSE43471.rds")); a2 <- read_geo_annot(file.path(TX, "raw/GPL6947.annot.gz"))
sym <- a2$symbol[match(rownames(x$expr), a2$ID)]
cat("GSE43471 share of values < 1:", mean(x$expr < 1), " < 16:", mean(x$expr < 16), "\n")
e <- log2(pmax(x$expr, 1))                       # floor at 1 (as deposited values are background-subtracted, unlogged)
res$GSE43471 <- list(mean = collapse_mean(e, sym), top = collapse_top(e, sym))
e8 <- log2(pmax(x$expr, 0) + 16)                 # alternative: started log
res$GSE43471$mean_started <- collapse_mean(e8, sym)

x <- readRDS(file.path(OUT, "sm_GSE199063.rds"))
h <- read.delim(file.path(OUT, "hta_annot_cut.tsv"), quote = "", stringsAsFactors = FALSE, check.names = FALSE)
syms_of <- function(ga) { if (is.na(ga) || ga %in% c("---", "")) return(character(0))
  u <- unique(vapply(strsplit(strsplit(ga, " /// ", fixed = TRUE)[[1]], " // ", fixed = TRUE), function(f) if (length(f) >= 2) f[2] else NA_character_, ""))
  u[!is.na(u) & u != "---" & u != ""] }
sl <- lapply(h$gene_assignment, syms_of); h$nsym <- lengths(sl); h$first <- vapply(sl, function(u) if (length(u)) u[1] else NA_character_, "")
h$uniq <- ifelse(h$nsym == 1, h$first, NA)
tc <- grepl("^TC", rownames(x$expr)); cat("GSE199063 TC rows:", sum(tc), " n symbols per TC:"); print(table(pmin(h$nsym[match(rownames(x$expr)[tc], h$ID)], 4), useNA = "ifany"))
e <- x$expr[tc, ]; hh <- h[match(rownames(e), h$ID), ]
res$GSE199063 <- list(mean = collapse_mean(e, hh$uniq),              # strict: probesets with exactly one distinct symbol
                      top_first = collapse_top(e, hh$first),          # first-listed symbol, top-mean probeset
                      mean_coding = collapse_mean(e[hh$`locus type` %in% "Coding" & hh$category %in% "main", ], hh$first[hh$`locus type` %in% "Coding" & hh$category %in% "main"]))
cat("GSE199063 genes: strict-mean", nrow(res$GSE199063$mean), " first-top", nrow(res$GSE199063$top_first), " coding-locus", nrow(res$GSE199063$mean_coding), "\n")

L <- readLines(gzfile(file.path(TX, "raw/GSE141221_cleaned_count.csv.gz")), warn = FALSE)
cn <- unq(strsplit(L[1], ",")[[1]]); cn <- cn[cn != ""]
sp <- strsplit(L[-1], ",", fixed = TRUE); stopifnot(all(lengths(sp) == length(cn) + 1))
cnt <- matrix(as.numeric(unlist(lapply(sp, `[`, -1))), nrow = length(sp), byrow = TRUE, dimnames = list(unq(vapply(sp, `[`, "", 1)), cn))
cat("GSE141221 counts:", dim(cnt), " NA:", sum(is.na(cnt)), " lib size quantiles:", quantile(colSums(cnt), c(0, .05, .5, 1)), "\n")
tn <- read.delim(file.path(OUT, "gencode_v25_type_name.tsv"), header = FALSE, stringsAsFactors = FALSE, col.names = c("type", "name"))
js <- paste(readLines(file.path(TX, "raw/gencode_v25_ens2sym.json"), warn = FALSE), collapse = "")
kv <- regmatches(js, gregexpr('"ENSG[0-9]+(\\.[0-9]+)?(_PAR_Y)?": *"[^"]*"', js))[[1]]
e2s <- setNames(sub('.*: *"([^"]*)"$', "\\1", kv), sub('^"([^".]+).*', "\\1", kv)); cat("ens2sym entries:", length(e2s), "\n")
gs <- e2s[sub("\\..*$", "", rownames(cnt))]; cat("count rows with symbol:", sum(!is.na(gs)), "/", nrow(cnt), "\n")
pr <- readRDS(file.path(OUT, "pairs_GSE141221.rds")); use <- c(pr$pre, pr$post)
gc <- rowsum(cnt[!is.na(gs), ], gs[!is.na(gs)])                      # sum counts of Ensembl IDs sharing a symbol
lib <- colSums(cnt); cpm <- t(t(gc) / lib) * 1e6
keepA <- rowMeans(gc[, use]) >= 10                                   # my filter: mean raw count >= 10 over the 440 paired samples
keepB <- rowSums(cpm >= 1) >= 0.2 * ncol(cpm)                        # the filter the code under test describes
cat("GSE141221 genes: my filter", sum(keepA), " cpm>=1 in 20%:", sum(keepB), " both:", sum(keepA & keepB), "\n")
res$GSE141221 <- list(mean = log2(cpm[keepA, ] + 0.5), cpm1 = log2(cpm[keepB, ] + 1), loose = log2(cpm[rowMeans(gc[, use]) >= 2, ] + 0.5))
saveRDS(res, file.path(OUT, "genes_all.rds")); saveRDS(tn, file.path(OUT, "gencode_types.rds"))
for (g in names(res)) cat(g, "gene-level:", paste(vapply(res[[g]], nrow, 1L), collapse = " / "), "\n")
