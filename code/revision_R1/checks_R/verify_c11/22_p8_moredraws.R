# verify_c11 item 2c: is the 0.010 gap in rho_2y_5y (claimed 200 splits vs my 400) draw noise? 2000 further splits, fresh seed.
source("<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_c11/00_lib.R"); set.seed(77)
x <- readRDS(file.path(A04, "verify_p12/sm_GSE199063.rds")); m0 <- x$meta; h <- read.delim(file.path(A04, "verify_p12/hta_annot_cut.tsv"), quote = "", stringsAsFactors = FALSE, check.names = FALSE); sp <- strsplit(h$gene_assignment, " /// ", fixed = TRUE)
first <- vapply(sp, function(z) { f <- trimws(strsplit(z[1], "//", fixed = TRUE)[[1]]); if (length(f) >= 2 && !f[2] %in% c("", "---")) f[2] else NA_character_ }, "")
rows <- grepl("^(TC|HTA)", rownames(x$expr)); e <- x$expr[rows, ]; E <- cB(e, first[match(rownames(e), h$ID)], m0$gsm[m0$time_point == "Baseline"])
# deterministic per-gene check of my matrix against the builder's effect tables (36,095 genes; 49 / 36 / 35 pairs)
for (cn in c("baseline_to_end", "baseline_to_year5", "year2_to_year5")) { pr <- rp(paste0("gse199063_adipose__", cn)); ef <- read.delim(file.path(A04, "effects", paste0("gse199063_adipose__", cn, ".tsv")), stringsAsFactors = FALSE); D <- E[ef$gene, pr$post] - E[ef$gene, pr$pre]
  cat(cn, "n", nrow(pr), " genes", nrow(ef), " same gene set:", setequal(ef$gene, rownames(E)), " max |diff mean_change|", max(abs(rowMeans(D) - ef$mean_change)), " max |diff sd|", max(abs(apply(D, 1, sd) - ef$sd_change)), "\n") }
uni <- read.csv(file.path(A04, "p12_universe.txt"), stringsAsFactors = FALSE)$gene; E <- E[uni, ]; m <- m0[!m0$gsm %in% c("GSM5963642", "GSM5963647"), ]; has <- function(v) m$subject_id[m$time_point == v]; ids <- sort(Reduce(intersect, list(has("Baseline"), has("2_year"), has("5_year"))))
g <- function(id, v) m$gsm[match(paste(id, v), paste(m$subject_id, m$time_point))]; D2 <- E[, g(ids, "2_year")] - E[, g(ids, "Baseline")]; D5 <- E[, g(ids, "5_year")] - E[, g(ids, "Baseline")]
r <- t(replicate(2000, { p <- sample(35); a <- p[1:17]; b <- p[18:35]; sa <- pst(D2[, a]); s5 <- pst(D5[, b]); s2 <- pst(D2[, b]); dc <- sa$q < .05; c(rho22 = cor(rank(sa$d), rank(s2$d)), rho25 = cor(rank(sa$d), rank(s5$d)), ss25 = mean(sign(sa$d[dc]) == sign(s5$d[dc]))) }))
csp <- read.delim(file.path(A04, "p8_splits.tsv")); cm <- c(median(csp$rho_2y_2y), median(csp$rho_2y_5y), median(csp$same_sign_2y_5y))
se200 <- sapply(1:3, function(j) sd(replicate(2000, median(sample(r[, j], 200))))); print(rbind(mine_2000 = apply(r, 2, median), claimed_200 = cm, se_of_a_200_split_median = se200, z = (cm - apply(r, 2, median)) / se200), digits = 4)
