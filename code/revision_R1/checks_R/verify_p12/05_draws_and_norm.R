source("<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_p12/00_common.R")
suppressMessages(library(jsonlite))
claim <- read.delim(file.path(A04, "p12_replication.tsv"), stringsAsFactors = FALSE)
cat("== observed point estimate outside its own percentile interval (claimed file)\n")
for (nm in c("rho", "same_sign", "same_sig")) { o <- claim[[nm]]; lo <- claim[[paste0(nm, "_lo")]]; hi <- claim[[paste0(nm, "_hi")]]
  cat(sprintf("%-9s above hi: %2d / 20 ; below lo: %d ; obs above ceiling median: %d ; obs above ceiling hi: %d\n", nm, sum(o > hi), sum(o < lo), sum(o > claim[[paste0(nm, "_ceiling")]]), sum(o > claim[[paste0(nm, "_ceiling_hi")]]))) }
print(claim[claim$same_sign > claim$same_sign_hi | claim$rho > claim$rho_hi, c("discovery", "replication", "rho", "rho_lo", "rho_hi", "same_sign", "same_sign_lo", "same_sign_hi")], digits = 3)
cat("rows with replicates == FALSE:\n"); print(claim[!as.logical(claim$replicates), c("discovery", "replication", "same_sign", "same_sign_lo", "same_sign_hi")], digits = 4)

L <- readLines(file.path(A04, "p12_draws.jsonl")); cat("\ndraw lines:", length(L), "\n")
R <- lapply(gsub("NaN", "null", L, fixed = TRUE), fromJSON, simplifyVector = FALSE)
kind <- vapply(R, function(r) r$kind, ""); ii <- vapply(R, function(r) as.integer(r$i), 1L)
cat("boot:", sum(kind == "boot"), " ceil:", sum(kind == "ceil"), " boot i contiguous 0..1999:", identical(ii[kind == "boot"], 0:1999), " ceil i contiguous:", identical(ii[kind == "ceil"], 0:199), "\n")
num <- function(x) if (is.null(x) || (is.character(x) && x == "NaN")) NA_real_ else as.numeric(x)
get <- function(k, key, j) vapply(R[kind == k], function(r) num(r$v[[key]][[j]]), 1.0)
cat("\n== bootstrap distribution vs observed (bias): key | obs rho, boot median rho | obs k, boot median k [2.5,97.5] | obs ss, boot median ss | NaN draws | recomputed lo/hi ss vs file\n")
for (r in seq_len(nrow(claim))) { key <- paste0(claim$discovery[r], ">", claim$replication[r])
  br <- get("boot", key, 1); bk <- get("boot", key, 2); bs <- get("boot", key, 3)
  cat(sprintf("%-38s rho %.3f | %.3f ; k %5d | %5.0f [%5.0f,%5.0f] ; ss %.3f | %.3f ; NaN %d ; lo/hi %.4f/%.4f vs %.4f/%.4f\n", sub("_adipose", "", gsub("gse", "", key)), claim$rho[r], median(br), claim$n_disc_fdr05[r],
              median(bk), quantile(bk, .025), quantile(bk, .975), claim$same_sign[r], median(bs, na.rm = TRUE), sum(is.na(bs)), quantile(bs, .025, na.rm = TRUE), quantile(bs, .975, na.rm = TRUE), claim$same_sign_lo[r], claim$same_sign_hi[r])) }
cat("\n== ceiling draws: distinct values per (na, nb) reuse check\n")
c1 <- get("ceil", "gse84046_adipose>gse199063_adipose", 1); c2 <- get("ceil", "gse84046_adipose>gse77962_adipose", 1); c3 <- get("ceil", "gse141221_adipose>gse199063_adipose", 1); c4 <- get("ceil", "gse199063_adipose>gse141221_adipose", 1)
cat("ceil rho 84046>199063 median", median(c1), " 84046>77962", median(c2), " 141221>199063", median(c3), " 199063>141221", median(c4), "\n")

cat("\n== chance-expected sign agreement given each cohort's marginal share of positive changes (my statistics)\n")
S <- readRDS(file.path(OUT, "stats_mine.rds"))
ch <- function(a, b) { k <- intersect(S[[a]]$gene, S[[b]]$gene); x <- S[[a]][match(k, S[[a]]$gene), ]; y <- S[[b]][match(k, S[[b]]$gene), ]; dsc <- p.adjust(x$p, "BH") < .05
  p1 <- mean(x$d[dsc] > 0); p2 <- mean(y$d > 0); obs <- mean(sign(x$d[dsc]) == sign(y$d[dsc]))
  # permutation null: shuffle replication gene labels
  set.seed(1); nul <- replicate(500, mean(sign(x$d[dsc]) == sign(sample(y$d)[dsc])))
  cat(sprintf("%-10s -> %-10s share up (disc FDR set)=%.3f, share up (rep, all)=%.3f, expected by marginals=%.3f, permutation null 97.5%%=%.3f, observed=%.3f\n", a, b, p1, p2, p1 * p2 + (1 - p1) * (1 - p2), quantile(nul, .975), obs)) }
ch("GSE141221", "GSE199063"); ch("GSE199063", "GSE141221"); ch("GSE77962", "GSE199063"); ch("GSE199063", "GSE77962"); ch("GSE77962", "GSE141221"); ch("GSE141221", "GSE77962"); ch("GSE84046", "GSE199063")

cat("\n== GSE141221 normalization: library-size CPM vs per-sample median-centred log-CPM (compositional shift)\n")
res <- readRDS(file.path(OUT, "genes_all.rds")); pr <- readRDS(file.path(OUT, "pairs_GSE141221.rds"))
E <- res$GSE141221$mean; Ec <- sweep(E, 2, apply(E, 2, median)); D <- Ec[, pr$post] - Ec[, pr$pre]; sc <- paired_stats(D)
E0 <- E[, pr$post] - E[, pr$pre]; cat("mean per-participant median shift of log-CPM (post-pre):", mean(apply(E0, 2, median)), " sd:", sd(apply(E0, 2, median)), "\n")
cat("share d>0: library-size", mean(S$GSE141221$d > 0), " median-centred", mean(sc$d > 0), " ; rho between the two d vectors:", cor(S$GSE141221$d, sc$d, method = "spearman"), "\n")
pm <- function(a, b) { k <- intersect(a$gene, b$gene); a <- a[match(k, a$gene), ]; b <- b[match(k, b$gene), ]; dsc <- p.adjust(a$p, "BH") < .05
  sprintf("genes=%d rho=%.3f k=%d ss=%.3f", length(k), cor(a$d, b$d, method = "spearman"), sum(dsc), mean(sign(a$d[dsc]) == sign(b$d[dsc]))) }
cat("77962 -> 141221(median-centred):", pm(S$GSE77962, sc), "\n141221(median-centred) -> 199063:", pm(sc, S$GSE199063), "\n199063 -> 141221(median-centred):", pm(S$GSE199063, sc), "\n141221(median-centred) -> 77962:", pm(sc, S$GSE77962), "\n")
