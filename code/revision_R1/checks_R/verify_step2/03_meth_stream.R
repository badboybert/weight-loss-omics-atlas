# Step-2 verifier, item 3: blood methylation panels from the beta matrices, streamed over ALL rows.
# usage: Rscript 03_meth_stream.R <directplus|central|leipzig|drift2>
# Pair lists are derived here from the SDRF / GEO series matrix / column names, NOT from blood_samplesheet.tsv
# or panels_meth/. Writes meth_<panel>.rds: per-CpG mean, sd, n of (post - pre); genotype-like probe matrix.
suppressMessages(library(data.table))
panel <- commandArgs(TRUE)[1]
M   <- "<PROJECT>/data/methylation"
OUT <- "<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_step2"
rd <- function(p) { x <- read.delim(p, check.names = FALSE, stringsAsFactors = FALSE, quote = "", colClasses = "character"); stopifnot(nrow(x) > 0); x }
hdr <- function(f) { con <- gzfile(f, "r"); h <- readLines(con, n = 1); close(con); gsub('"', "", strsplit(h, "\t", fixed = TRUE)[[1]]) }
dedup <- function(h) { n <- ave(seq_along(h), h, FUN = seq_along); ifelse(n == 1, h, paste0(h, "#", n)) }

if (panel == "directplus") {
  f <- file.path(M, "directplus_e12527/directplus_blood_betas.tsv.gz"); s <- rd(file.path(M, "directplus_e12527/E-MTAB-12527.sdrf.txt"))
  s <- s[grepl("_Grn$", s[["Assay Name"]]), ]; s$base <- sub("_Grn$", "", s[["Assay Name"]]); s$ind <- s[["Characteristics[individual]"]]; s$time <- s[["Factor Value[time]"]]; s$diet <- s[["Factor Value[diet]"]]
  cat("SDRF arrays:", nrow(s), " individuals:", length(unique(s$ind)), "\n"); print(table(time = s$time, diet = s$diet))
  stopifnot(!any(duplicated(paste(s$ind, s$time))))
  d1 <- tapply(s$diet, s$ind, function(z) length(unique(z))); sx <- tapply(s[["Characteristics[sex]"]], s$ind, function(z) length(unique(z))); cat("individuals with >1 diet:", sum(d1 > 1), " >1 sex:", sum(sx > 1), "\n")
  ag <- tapply(as.numeric(s[["Characteristics[age]"]]), list(s$ind, s$time), mean); cat("age T18 - T0: range", range(ag[, "18"] - ag[, "0"], na.rm = TRUE), "\n")
  ids <- intersect(s$ind[s$time == "0"], s$ind[s$time == "18"]); ids <- ids[order(as.numeric(ids))]
  pr <- data.frame(participant = ids, pre = s$base[match(paste(ids, "0"), paste(s$ind, s$time))], post = s$base[match(paste(ids, "18"), paste(s$ind, s$time))], arm = s$diet[match(ids, s$ind)], stringsAsFactors = FALSE)
  cat("all pairs:", nrow(pr), "\n"); print(table(pr$arm)); pr$use <- pr$arm %in% c("MED", "greenMED") & pr$participant != "282"
} else if (panel == "central") {
  f <- file.path(M, "central_e8956/central_blood_betas.tsv.gz"); h <- hdr(f)[-1]; stopifnot(all(grepl("^[0-9]+_CENTRAL_T(0|18)$", h)), !any(duplicated(h)))
  id <- sub("_CENTRAL.*", "", h); tm <- sub(".*_T", "", h); ids <- intersect(id[tm == "0"], id[tm == "18"]); ids <- ids[order(as.numeric(ids))]
  cat("arrays:", length(h), " T0:", sum(tm == "0"), " T18:", sum(tm == "18"), " unpaired ids:", setdiff(union(id[tm == "0"], id[tm == "18"]), ids), "\n")
  pr <- data.frame(participant = ids, pre = paste0(ids, "_CENTRAL_T0"), post = paste0(ids, "_CENTRAL_T18"), arm = "active", use = TRUE, stringsAsFactors = FALSE)
} else if (panel == "leipzig") {
  f <- file.path(M, "leipzig_e13564/leipzig_blood_betas.tsv.gz"); s <- rd(file.path(M, "leipzig_e13564/E-MTAB-13564.sdrf.txt"))
  s <- s[grepl("_Grn$", s[["Assay Name"]]) & s[["Characteristics[organism part]"]] == "blood", ]; s$base <- sub("_Grn$", "", s[["Assay Name"]]); s$ind <- s[["Characteristics[individual]"]]
  s$age <- as.numeric(s[["Characteristics[age]"]]); s$bmi <- as.numeric(s[["Characteristics[bmi]"]]); s$wt <- as.numeric(s[["Characteristics[weight]"]]); s$ht <- as.numeric(s[["Characteristics[height]"]]); s$bmi_calc <- round(s$wt / s$ht^2, 1)
  s <- s[order(as.numeric(s$ind), s$age), ]; print(s[, c("ind", "base", "age", "bmi", "wt", "ht", "bmi_calc", "Characteristics[sex]", "Characteristics[cohort]")], row.names = FALSE)
  stopifnot(all(table(s$ind) == 2))
  pr <- do.call(rbind, lapply(split(s, s$ind), function(z) data.frame(participant = z$ind[1], pre = z$base[1], post = z$base[2], arm = "bariatric", age_gap = z$age[2] - z$age[1], bmi_pre = z$bmi[1], bmi_post = z$bmi[2], bmicalc_pre = z$bmi_calc[1], bmicalc_post = z$bmi_calc[2], stringsAsFactors = FALSE)))
  pr$use <- !pr$participant %in% c("11", "2"); cat("pairs ordered by SDRF AGE (earlier = pre):\n"); print(pr, row.names = FALSE)
} else if (panel == "drift2") {
  f <- file.path(M, "GSE240184_betasGEO.txt.gz"); h0 <- hdr(f)[-1]; h <- dedup(h0); cat("arrays:", length(h0), " repeated names:", unique(h0[duplicated(h0)]), "\n")
  L <- readLines(gzfile(file.path(M, "GSE240184_series_matrix.txt.gz"))); ds <- gsub('"', "", strsplit(L[grepl("^!Sample_description", L)][1], "\t")[[1]][-1]); cat("GEO descriptions:", length(ds), " with _2 suffix:", ds[grepl("_2$", ds)], "\n")
  cat("header names (after stripping #n) equal GEO descriptions (after stripping _2), as multisets:", identical(sort(h0), sort(sub("_2$", "", ds))), "\n")
  stopifnot(all(grepl("^[0-9]+(BL|T3M)$", h0))); id <- sub("(BL|T3M)$", "", h0); tm <- sub("^[0-9]+", "", h0)
  ids <- intersect(id[tm == "BL"], id[tm == "T3M"]); cat("subjects BL only:", setdiff(id[tm == "BL"], ids), " T3M only:", setdiff(id[tm == "T3M"], ids), "\n")
  pr <- data.frame(participant = ids, pre = sapply(ids, function(i) paste(h[id == i & tm == "BL"], collapse = ";")), post = sapply(ids, function(i) paste(h[id == i & tm == "T3M"], collapse = ";")), arm = "behavioral", use = TRUE, stringsAsFactors = FALSE)
} else stop("panel?")
H <- dedup(hdr(f)); pr <- pr[order(pr$participant), ]; P <- pr[pr$use, ]
pre <- strsplit(P$pre, ";"); post <- strsplit(P$post, ";"); stopifnot(all(unlist(c(pre, post)) %in% H), !any(duplicated(unlist(c(pre, post)))))
cat(panel, "pairs used:", nrow(P), " arms:", paste(names(table(P$arm)), table(P$arm), collapse = " "), " columns in file:", length(H) - 1, "\n")
con <- gzfile(f, "r"); invisible(readLines(con, n = 1)); acc <- list(); G <- list(); nrow_tot <- 0; t0 <- Sys.time()
avg <- function(X, grp) sapply(grp, function(g) if (length(g) == 1) X[, g] else rowMeans(X[, g, drop = FALSE]))   # NA in any replicate -> NA (as the code under test)
repeat {
  x <- readLines(con, n = 20000); if (!length(x)) break
  dt <- fread(text = x, header = FALSE, sep = "\t", na.strings = c("", "NA", "NaN"), quote = "", showProgress = FALSE); stopifnot(ncol(dt) == length(H))
  X <- as.matrix(dt[, -1]); storage.mode(X) <- "double"; colnames(X) <- H[-1]; id <- gsub('"', "", dt[[1]]); nrow_tot <- nrow_tot + length(id)
  A <- avg(X, pre); B <- avg(X, post); D <- B - A; n <- rowSums(!is.na(D)); m <- rowMeans(D, na.rm = TRUE); sd <- sqrt(rowSums((D - m)^2, na.rm = TRUE) / pmax(n - 1, 1))
  A1 <- X[, vapply(pre, `[`, "", 1), drop = FALSE]; B1 <- X[, vapply(post, `[`, "", 1), drop = FALSE]; m1 <- rowMeans(B1 - A1, na.rm = TRUE)   # first array only, no averaging
  acc[[length(acc) + 1]] <- data.frame(cpg = id, mean = m, sd = sd, n = n, mean_first = m1, base_mean = rowMeans(A, na.rm = TRUE), stringsAsFactors = FALSE)
  # genotype-like probes: three clusters (low / middle / high) each >= 5% of arrays and < 5% of arrays between clusters; plus rs probes
  lo <- rowMeans(X < .2, na.rm = TRUE); hi <- rowMeans(X > .8, na.rm = TRUE); mid <- rowMeans(X > .3 & X < .7, na.rm = TRUE)
  tri <- (lo >= .05 & hi >= .05 & mid >= .05 & (1 - lo - hi - mid) < .05 & rowSums(is.na(X)) == 0) | grepl("^rs", id)
  if (any(tri)) { g <- X[tri, , drop = FALSE]; rownames(g) <- id[tri]; G[[length(G) + 1]] <- g }
  cat(sprintf("%s rows %d  tri so far %d  elapsed %.1f min\n", panel, nrow_tot, sum(vapply(G, nrow, 1L)), as.numeric(difftime(Sys.time(), t0, units = "mins")))); flush.console()
}
close(con); S <- do.call(rbind, acc); G <- do.call(rbind, G); stopifnot(nrow(S) > 100000, !any(duplicated(S$cpg)))
cat(panel, "rows read:", nrow(S), " genotype-like probes:", nrow(G), " of which rs:", sum(grepl("^rs", rownames(G))), "\n")
saveRDS(list(S = S, G = G, pairs_all = pr, pairs = P), file.path(OUT, paste0("meth_", panel, ".rds")))
cat("DONE", panel, "\n")
