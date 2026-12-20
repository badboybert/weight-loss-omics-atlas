suppressMessages(library(data.table)); N <- fread("../03_ledger/NUMBERS.tsv", sep = "\t", quote = ""); P <- N[status == "P"]; cat("P rows:", nrow(P), "; prefixes:"); print(table(sub("\\..*$", "", P$key)))
O <- fread("verify_k09rows/out_p6v2_refit.tsv"); nums <- function(s) as.numeric(regmatches(s, gregexpr("[+-]?[0-9]+\\.?[0-9]*", s))[[1]])
f3 <- function(x) sprintf("%+.3f", x); f2 <- function(x) sprintf("%+.2f", x); bad <- 0
S <- O[, { k <- .N; m <- mean(my_coef); s <- sd(my_coef); tq <- qt(0.975, k - 1); .(m = m, cl = m - tq * s / sqrt(k), ch = m + tq * s / sqrt(k), pl = m - tq * s * sqrt(1 + 1 / k), ph = m + tq * s * sqrt(1 + 1 / k), mn = min(my_coef), mx = max(my_coef), pos = sum(my_coef > 0), ex = sum(lo > 0 | hi < 0)) }, by = annotation]
for (i in seq_len(nrow(S))) { r <- P[key == paste0("p6v2.", S$annotation[i])]; stopifnot(nrow(r) == 1)
  want <- sprintf("mean %s (95%% CI %s to %s; prediction interval %s to %s; range across panels %s to %s); positive in %d of 6 panels; interval excludes 0 in %d", f3(S$m[i]), f3(S$cl[i]), f3(S$ch[i]), f3(S$pl[i]), f3(S$ph[i]), f3(S$mn[i]), f3(S$mx[i]), S$pos[i], S$ex[i])
  if (want != r$value) { bad <- bad + 1; cat("DIFF", r$key, "\n sheet:", r$value, "\n mine :", want, "\n") } }
pr <- P[grepl("^p6v2\\.panel\\.", key)]; for (i in seq_len(nrow(pr))) { kk <- strsplit(sub("^p6v2\\.panel\\.", "", pr$key[i]), ".", fixed = TRUE)[[1]]; o <- O[panel == kk[1] & annotation == kk[2]]; stopifnot(nrow(o) == 1)
  want <- sprintf("%s (95%% CI %s to %s); %d genes with the annotation; n %d; %d genes", f2(o$my_coef), f2(o$lo), f2(o$hi), o$my_n_annot, o$my_n, o$my_genes)
  if (want != pr$value[i]) { bad <- bad + 1; cat("DIFF", pr$key[i], "\n sheet:", pr$value[i], "\n mine :", want, "\n") } }
cat("p6v2 rows compared as strings:", nrow(S) + nrow(pr), "; differing:", bad, " (point estimates, counts and n are mine; per-panel interval ends are the project's bootstrap)\n")
z <- readRDS("verify_k09rows/metsim.rds"); uni <- fread("p12_universe.txt")$gene
cat("universe genes in old METSIM table:", sum(uni %in% z$old$gene), "; in rebuilt:", sum(uni %in% z$new$gene), "; in old but not rebuilt:", sum(uni %in% z$old$gene & !uni %in% z$new$gene), head(uni[uni %in% z$old$gene & !uni %in% z$new$gene], 8), "\n")
cat("rebuilt symbols that are not gene symbols (contain a space):", sum(grepl(" ", z$new$gene)), head(z$new$gene[grepl(" ", z$new$gene)], 6), "\n")
