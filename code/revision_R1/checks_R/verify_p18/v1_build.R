# Independent rebuild of GSE197285 gene-level matrices from the series matrix. Writes v1_build.rds
suppressMessages(library(data.table))
A   <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
RAW <- "<PROJECT>/data/transcriptome/raw"
L <- readLines(gzfile(file.path(RAW, "GSE197285", "GSE197285_series_matrix.txt.gz")))
getrow <- function(pat) lapply(grep(pat, L), function(i) gsub('"', "", strsplit(L[i], "\t")[[1]][-1]))
gsm <- getrow("^!Sample_geo_accession")[[1]]; title <- getrow("^!Sample_title")[[1]]
ch <- getrow("^!Sample_characteristics_ch1")
sm <- data.table(sample = gsm, title = title)
for (r in ch) { k <- unique(sub(":.*", "", r)); stopifnot(length(k) == 1); sm[[k]] <- trimws(sub("^[^:]*:", "", r)) }
b <- grep("^!series_matrix_table_begin", L); e <- grep("^!series_matrix_table_end", L)
X <- fread(text = L[(b + 1):(e - 1)], sep = "\t", header = TRUE)
ids <- as.character(X[[1]]); E <- as.matrix(X[, -1]); rownames(E) <- ids
stopifnot(identical(colnames(E), gsm)); rm(L, X)
cat("arrays", ncol(E), "probes", nrow(E), "NA cells", sum(is.na(E)), "\n")
setnames(sm, c("subject_id", "Sex"), c("participant", "sex"))
sm[, visit := fifelse(grepl("^0 weeks", `moment of adipose tissue sampling`), "baseline", fifelse(grepl("^12 weeks", `moment of adipose tissue sampling`), "end", NA_character_))]
sm[, state := fifelse(grepl("^0 hours", `time of adipose tissue sampling`), "fasted", fifelse(grepl("^4 hours", `time of adipose tissue sampling`), "postprandial", NA_character_))]
sm[, arm := fifelse(grepl("low nutrient", `specification intervention diet`), "ER_low_quality", fifelse(grepl("high nutrient", `specification intervention diet`), "ER_high_quality", fifelse(`specification intervention diet` == "habitual diet", "control", NA_character_)))]
stopifnot(!anyNA(sm$visit), !anyNA(sm$state), !anyNA(sm$arm))
cat("\n== arrays by arm x visit x state\n"); print(dcast(sm, arm ~ visit + state, fun.aggregate = length, value.var = "sample"))
pp <- sm[, .(n_arrays = .N, n_arm = uniqueN(arm), n_sex = uniqueN(sex), cells = uniqueN(paste(visit, state))), by = participant]
cat("participants", nrow(pp), "| arrays per participant:"); print(table(pp$n_arrays)); stopifnot(all(pp$n_arm == 1), all(pp$cells == pp$n_arrays))
cat("participants per arm:\n"); print(sm[, .(participants = uniqueN(participant)), by = arm])
cat("title agrees with characteristics (fasted/before):", all(grepl("fasted", sm$title) == (sm$state == "fasted")), all(grepl("before", sm$title) == (sm$visit == "baseline")), "\n")

# platform
con <- file(file.path(RAW, "GPL17692_full.txt"), "r"); hdr <- 0
repeat { l <- readLines(con, 1); hdr <- hdr + 1; if (startsWith(l, "ID\t")) break }; close(con)
P <- fread(file.path(RAW, "GPL17692_full.txt"), skip = hdr - 1, sep = "\t", quote = "", fill = TRUE, select = c("ID", "gene_assignment"), colClasses = "character")
P <- P[!startsWith(ID, "!")]
cat("platform rows", nrow(P), "| matrix probes on platform", sum(ids %in% P$ID), "of", length(ids), "\n")
symlist <- lapply(strsplit(P$gene_assignment, " /// ", fixed = TRUE), function(x) {
  s <- vapply(strsplit(x, " // ", fixed = TRUE), function(z) if (length(z) >= 2) trimws(z[2]) else NA_character_, "")
  s <- s[!is.na(s) & s != "---"]; unique(s) })
names(symlist) <- P$ID
nsym <- lengths(symlist); cat("probes by number of symbols: 0 =", sum(nsym == 0), " 1 =", sum(nsym == 1), " >1 =", sum(nsym > 1), "\n")
canon <- function(s) grepl("^[A-Z][A-Z0-9-]*$", s)
fa <- sm[state == "fasted"]; base <- fa[visit == "baseline", sample]; stopifnot(length(base) == 72)
Ec <- E[complete.cases(E), ]
collapse <- function(map, score) {   # map: data.table(probe, gene); one probe per gene by highest score
  map <- map[probe %in% rownames(Ec) & canon(gene)]; map[, sc := score[probe]]
  setorder(map, -sc); map <- map[!duplicated(gene)]
  G <- Ec[map$probe, fa$sample]; rownames(G) <- map$gene; G[order(rownames(G)), ] }
bm <- rowMeans(Ec[, base]); bsd <- apply(Ec[, base], 1, sd)
one <- data.table(probe = names(symlist)[nsym == 1], gene = unlist(symlist[nsym == 1]))
first <- data.table(probe = names(symlist)[nsym >= 1], gene = vapply(symlist[nsym >= 1], `[`, "", 1))
any_ <- data.table(probe = rep(names(symlist), nsym), gene = unlist(symlist))
G <- list(one_mean = collapse(one, bm), one_sd = collapse(one, bsd), first_mean = collapse(first, bm), any_mean = collapse(any_, bm))
# mean of all one-symbol probes per gene
m1 <- one[probe %in% rownames(Ec) & canon(gene)]; Gm <- rowsum(Ec[m1$probe, fa$sample], m1$gene) / as.vector(table(m1$gene)[sort(unique(m1$gene))])
G$one_avg <- Gm[order(rownames(Gm)), ]
for (k in names(G)) cat(k, "genes", nrow(G[[k]]), "\n")
saveRDS(list(G = G, sm = sm, fa = fa, symlist = symlist, probes_in_matrix = ids, complete = rownames(Ec)), file.path(A, "verify_p18", "v1_build.rds"))
