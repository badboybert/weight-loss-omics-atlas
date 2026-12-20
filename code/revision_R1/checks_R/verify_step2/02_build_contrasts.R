# Step-2 verifier: within-person change matrices (genes x participants, post - pre, log2) for every adipose
# contrast, from raw deposits. Two gene rules:
#   A  mine: mean of all probes of a symbol (arrays); counts summed per symbol, log2(CPM+0.5), mean count >= 10 (RNA-seq)
#   B  the analyst's rule re-implemented in R from its description: one probe / Ensembl ID per symbol by highest
#      BASELINE mean; RNA-seq log2(CPM+1), CPM>=1 in >=20% of kept samples; canonical symbols only
# GSE141221 under two exclusion sets: "nine" (analyst) and "eleven" (nine + 4-066-1 + 6-099-2, see 01b).
TX  <- "<PROJECT>/data/transcriptome"
A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
OUT <- file.path(A04, "verify_step2"); V12 <- file.path(A04, "verify_p12")
source(file.path(V12, "00_common.R")); OUT <- file.path(A04, "verify_step2")
canon <- function(s) !is.na(s) & grepl("^[A-Z][A-Z0-9-]*$", s)
collapse_base <- function(expr, sym, base) {            # rule B
  ok <- canon(sym) & stats::complete.cases(expr); e <- expr[ok, , drop = FALSE]; s <- sym[ok]
  o <- order(-rowMeans(e[, base, drop = FALSE])); e <- e[o, ]; s <- s[o]; k <- !duplicated(s); e <- e[k, ]; rownames(e) <- s[k]; e[order(rownames(e)), ]
}
D <- list(A = list(), B = list()); PAIRS <- list()
add <- function(name, EA, EB, pre, post, ids) { stopifnot(length(pre) == length(post), length(pre) > 0, !any(duplicated(c(pre, post))), !anyNA(c(pre, post)))
  for (r in c("A", "B")) { E <- if (r == "A") EA else EB; d <- E[, post, drop = FALSE] - E[, pre, drop = FALSE]; colnames(d) <- ids; D[[r]][[name]] <<- d }
  PAIRS[[name]] <<- data.frame(participant = ids, pre = pre, post = post, stringsAsFactors = FALSE); cat(sprintf("%-28s n=%d genes A=%d B=%d\n", name, length(ids), nrow(EA), nrow(EB))) }

## ---- GSE84046, GSE77962 (GPL11532)
a1 <- read_geo_annot(file.path(TX, "raw/GPL11532.annot.gz")); stopifnot(nrow(a1) > 5000)
x <- readRDS(file.path(V12, "sm_GSE84046.rds")); m <- x$meta; sym <- a1$symbol[match(rownames(x$expr), a1$ID)]
tv <- m[["time of sampling (before/after)"]]; ids <- sort(intersect(m$subjectid[tv == "before"], m$subjectid[tv == "after"]))
pre <- m$gsm[match(paste(ids, "before"), paste(m$subjectid, tv))]; post <- m$gsm[match(paste(ids, "after"), paste(m$subjectid, tv))]
add("84046_end", collapse_mean(x$expr, sym), collapse_base(x$expr, sym, m$gsm[tv == "before"]), pre, post, ids)

x <- readRDS(file.path(V12, "sm_GSE77962.rds")); m <- x$meta; sym <- a1$symbol[match(rownames(x$expr), a1$ID)]; tp <- m[["time point"]]
stopifnot(!any(duplicated(paste(m$subject_id, tp))))
EA <- collapse_mean(x$expr, sym); EB <- collapse_base(x$expr, sym, m$gsm[tp == "at study start"])
g <- function(id, v) m$gsm[match(paste(id, v), paste(m$subject_id, tp))]
b <- "at study start"; e <- "after weight loss period"; s <- "after weight stable period"
has <- function(v) m$subject_id[tp == v]; i2 <- sort(intersect(has(b), has(e))); i3 <- sort(intersect(i2, has(s)))
arm <- tapply(m$treatment, m$subject_id, function(z) { stopifnot(length(unique(z)) == 1); z[1] })
add("77962_end", EA, EB, g(i2, b), g(i2, e), i2)
L <- i2[arm[i2] == "low-calorie diet"]; V <- i2[arm[i2] == "very-low-calorie diet"]; stopifnot(length(L) + length(V) == length(i2))
add("77962_end_LCD", EA, EB, g(L, b), g(L, e), L); add("77962_end_VLCD", EA, EB, g(V, b), g(V, e), V)
add("77962_end_all3", EA, EB, g(i3, b), g(i3, e), i3); add("77962_stable", EA, EB, g(i3, b), g(i3, s), i3); add("77962_rebound", EA, EB, g(i3, e), g(i3, s), i3)
meta77962 <- m

## ---- GSE43471 (GPL6947): unlogged; technical replicates of one participant x visit averaged AFTER log2
x <- readRDS(file.path(V12, "sm_GSE43471.rds")); m <- x$meta; a2 <- read_geo_annot(file.path(TX, "raw/GPL6947.annot.gz"))
el <- log2(pmax(x$expr, 1)); key <- paste0("P", m$participant_id, "_", m[["time point"]]); cat("GSE43471 arrays", ncol(el), " participant x visit keys", length(unique(key)), "\n")
ea <- sapply(unique(key), function(k) rowMeans(el[, key == k, drop = FALSE])); sym <- a2$symbol[match(rownames(ea), a2$ID)]
mk <- m[!duplicated(key), ]; mk$key <- unique(key); stopifnot(identical(mk$key, colnames(ea)))
grp <- tapply(m[["sample group"]], m$participant_id, function(z) { stopifnot(length(unique(z)) == 1); z[1] }); print(table(mk[["sample group"]], mk[["time point"]]))
EA <- collapse_mean(ea, sym); EB <- collapse_base(ea, sym, mk$key[mk[["time point"]] == "baseline"])
ids <- intersect(mk$participant_id[mk[["time point"]] == "baseline"], mk$participant_id[mk[["time point"]] == "6 month"]); ids <- ids[order(as.numeric(ids))]
dd <- ids[grp[ids] %in% c("diet", "diet+exercise")]; ex <- ids[grp[ids] == "exercise"]
add("43471_end", EA, EB, paste0("P", dd, "_baseline"), paste0("P", dd, "_6 month"), dd)
add("43471_exercise", EA, EB, paste0("P", ex, "_baseline"), paste0("P", ex, "_6 month"), ex)
meta43471 <- m; grp43471 <- grp

## ---- GSE199063 (HTA 2.0)
x <- readRDS(file.path(V12, "sm_GSE199063.rds")); m <- x$meta
h <- read.delim(file.path(V12, "hta_annot_cut.tsv"), quote = "", stringsAsFactors = FALSE, check.names = FALSE)
first <- vapply(strsplit(h$gene_assignment, " /// ", fixed = TRUE), function(z) { f <- trimws(strsplit(z[1], "//", fixed = TRUE)[[1]]); if (length(f) >= 2 && !f[2] %in% c("", "---")) f[2] else NA_character_ }, "")
nsym <- vapply(strsplit(h$gene_assignment, " /// ", fixed = TRUE), function(z) length(unique(na.omit(vapply(strsplit(z, "//", fixed = TRUE), function(f) if (length(f) >= 2) trimws(f[2]) else NA_character_, "")))), 1L)
rows <- grepl("^(TC|HTA)", rownames(x$expr)); e <- x$expr[rows, ]; hh <- match(rownames(e), h$ID)
stopifnot(!any(duplicated(paste(m$subject_id, m$time_point)[m$time_point != "Control"])))
EA <- collapse_mean(e, ifelse(nsym[hh] == 1, first[hh], NA)); EB <- collapse_base(e, first[hh], m$gsm[m$time_point == "Baseline"])
g <- function(id, v) m$gsm[match(paste(id, v), paste(m$subject_id, m$time_point))]; has <- function(v) m$subject_id[m$time_point == v]
i2 <- sort(intersect(has("Baseline"), has("2_year"))); i5 <- sort(intersect(has("Baseline"), has("5_year"))); i25 <- sort(intersect(has("2_year"), has("5_year")))
add("199063_2y", EA, EB, g(i2, "Baseline"), g(i2, "2_year"), i2); add("199063_5y", EA, EB, g(i5, "Baseline"), g(i5, "5_year"), i5); add("199063_2y_to_5y", EA, EB, g(i25, "2_year"), g(i25, "5_year"), i25)
meta199063 <- m

## ---- GSE141221 (RNA-seq counts)
cnt <- readRDS(file.path(OUT, "counts141221.rds")); gt <- readRDS(file.path(OUT, "gtf_genes.rds")); idn <- readRDS(file.path(OUT, "identity141221.rds")); u <- idn$u
gs <- gt$name[match(sub("\\..*$", "", rownames(cnt)), sub("\\..*$", "", gt$id))]; lib <- colSums(cnt)
build141 <- function(tag, excl) {
  v <- u[!u$individual %in% excl, ]; k <- function(id, c) v$col[match(paste(id, c), paste(v$individual, v$cid))]
  has <- function(c) v$individual[v$cid == c]; i2 <- sort(intersect(has("CID1"), has("CID2"))); i3 <- sort(intersect(i2, has("CID3")))
  gc <- rowsum(cnt, gs); cpmA <- t(t(gc) / lib) * 1e6; EA <- log2(cpmA[rowMeans(gc[, c(k(i2, "CID1"), k(i2, "CID2"))]) >= 10, ] + 0.5)
  cpm <- t(t(cnt[, v$col]) / lib[v$col]) * 1e6; kp <- rowSums(cpm >= 1) >= 0.2 * ncol(cpm); EB <- collapse_base(log2(cpm[kp, ] + 1), gs[kp], v$col[v$cid == "CID1"])
  add(paste0("141221_end_", tag), EA, EB, k(i2, "CID1"), k(i2, "CID2"), i2); add(paste0("141221_end_all3_", tag), EA, EB, k(i3, "CID1"), k(i3, "CID2"), i3)
  add(paste0("141221_stable_", tag), EA, EB, k(i3, "CID1"), k(i3, "CID3"), i3); add(paste0("141221_rebound_", tag), EA, EB, k(i3, "CID2"), k(i3, "CID3"), i3)
}
build141("nine", idn$analyst); build141("eleven", c(idn$analyst, "4-066-1", "6-099-2"))
saveRDS(list(D = D, PAIRS = PAIRS, meta77962 = meta77962, meta43471 = meta43471, grp43471 = grp43471, meta199063 = meta199063), file.path(OUT, "contrasts_step2.rds"))
