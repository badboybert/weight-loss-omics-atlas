suppressMessages({library(readxl); library(data.table); library(jsonlite)})
options(width=250, warn=1)
R1 <- "<PROJECT>/signature-pivot/revision_R1"
PQ <- "<TEMP>"
SITE <- file.path(R1, "06_atlas/site/data")
reg <- fread(file.path(R1,"03_ledger/REGISTRY.tsv"), sep="\t", quote="", na.strings=NULL, colClasses="character")
idm <- fread(file.path(R1,"01_tables_out/2026-12-10_K13_reply-to-C19/ATLAS_ID_map.tsv"), sep="\t", quote="", colClasses="character", header=TRUE); setnames(idm, c("name","legacy","id"))
rj <- fromJSON(file.path(SITE,"registry.json"), simplifyVector=FALSE); C <- rj$comparisons
# independent mapping: REGISTRY row -> approved id (ID map) + slug of atlas_file
reg[, aid := idm$id[match(panel, idm$legacy)]]
reg[, slug := sub("^.*?__", "", sub("\\.parquet$", "", atlas_file), perl=TRUE)]
reg[, cid := paste0(aid, "__", slug)]; reg[, i := .I - 1L]
stopifnot(!anyNA(reg$aid), uniqueN(reg$cid) == 49)
rid <- sapply(C, `[[`, "id"); ri <- sapply(C, `[[`, "i")
cat("registry.json ids == expected (same order):", identical(rid, reg$cid), " i==row-1:", identical(as.integer(ri), reg$i), "\n")
num <- function(x) { x[x %in% c("nan","NaN")] <- NA; as.numeric(x) }
rdpq <- function(f) { d <- fread(file.path(PQ, sub("\\.parquet$", ".tsv", f)), sep="\t", quote="\"", na.strings=NULL, colClasses="character", encoding="UTF-8"); d }
rdtab <- function(cid) { con <- gzfile(file.path(SITE, "tables", paste0(cid, ".tsv.gz")), encoding="UTF-8"); L <- readLines(con); close(con)
  fread(text=L, sep="\t", quote="\"", na.strings=NULL, colClasses="character", encoding="UTF-8") }
# Yousri source
x <- suppressMessages(read_excel("<PROJECT>/data/proteome/raw/yousri_tables_s003.xlsx", sheet="Supplementary_Table1", col_names=FALSE, col_types="text"))
hdr2 <- unlist(x[2,]); hdr3 <- unlist(x[3,])
c12 <- which(hdr2 == "Exam 4 - Exam 1"); c2 <- which(hdr2 == "Exam 2 - Exam 1")
stopifnot(length(c12)==1, length(c2)==1, identical(unname(hdr3[c2+0:2]), c("N","t-test","p-value")), identical(unname(hdr3[c12+0:2]), c("N","t-test","p-value")))
xb <- x[4:nrow(x),]; xb <- xb[!is.na(xb[[1]]) & !is.na(suppressWarnings(as.numeric(xb[[c12+1]]))),]
cat("Yousri xlsx body rows:", nrow(xb), " cols 2y:", c2, " 12y:", c12, " protein col1==col9:", all(xb[[1]]==xb[[9]]), "\n")
Y <- list(yousri_rygb_2yr = c2, yousri_rygb_12yr = c12)
g6 <- function(v) { s <- sprintf("%.6g", v); s[is.na(v)] <- ""; s }
res <- list(); ALL <- list()
for (k in which(reg$layer != "methylation")) {
  r <- reg[k]; p <- rdpq(r$atlas_file); t <- rdtab(r$cid)
  isY <- r$panel %in% names(Y)
  o <- list(cid=r$cid, layer=r$layer, n_pq=nrow(p), n_tab=nrow(t), n_reg=as.integer(r$features))
  o$feat_same_order <- nrow(p)==nrow(t) && identical(p$feature, t$feature)
  o$dup_feat <- sum(duplicated(p$feature)); o$empty_feat <- sum(p$feature=="" ); o$ws_feat <- sum(p$feature != trimws(p$feature))
  o$cols <- paste(names(t), collapse=",")
  E <- data.table(effect=num(p$effect), se=num(p$se), n=num(p$n), p=num(p$p), q=num(p$q), d=num(p$d), t=NA_real_)
  if (isY) { cc <- Y[[r$panel]]; stopifnot(nrow(xb)==nrow(p)); o$y_feat_match <- identical(xb[[1]], p$feature)
    o$y_pq_n_vs_xlsx <- max(abs(E$n - as.numeric(xb[[cc]]))); o$y_pq_p_vs_xlsx <- max(abs(E$p - as.numeric(xb[[cc+2]]))/as.numeric(xb[[cc+2]]))
    E <- data.table(effect=NA_real_, se=NA_real_, n=as.numeric(xb[[cc]]), p=as.numeric(xb[[cc+2]]), q=NA_real_, d=NA_real_, t=as.numeric(xb[[cc+1]])) }
  tq <- if (r$source=="rebuilt") qt(0.975, pmax(E$n-1,1)) else 1.96
  E[, ci_lo := effect - tq*se]; E[, ci_hi := effect + tq*se]
  cols <- c("effect","se","ci_lo","ci_hi","n","p","q","d", if (isY) "t")
  if (o$feat_same_order) for (cn in cols) {
    tv <- num(t[[cn]]); ev <- E[[cn]]
    o[[paste0("NAmis_",cn)]] <- sum(is.na(tv) != is.na(ev))
    o[[paste0("maxabs_",cn)]] <- suppressWarnings(max(abs(tv-ev), na.rm=TRUE))
    o[[paste0("maxrel_",cn)]] <- suppressWarnings(max(abs(tv-ev)/pmax(abs(ev),1e-300), na.rm=TRUE))
    o[[paste0("strmis_",cn)]] <- sum(t[[cn]] != g6(ev))
  }
  o$extra_cols <- paste(setdiff(names(t), c("feature",cols)), collapse=",")
  o$n_const <- uniqueN(E$n); o$n_range <- paste(range(E$n), collapse="-"); o$n_regrow <- r$n
  o$se_NA <- sum(is.na(E$se)); o$eff_NA <- sum(is.na(E$effect)); o$p_NA <- sum(is.na(E$p)); o$p_zero <- sum(E$p==0, na.rm=TRUE); o$d_NA <- sum(is.na(E$d))
  if (!isY) { qq <- p.adjust(E$p, "BH"); o$q_is_BH_maxabs <- suppressWarnings(max(abs(qq-E$q), na.rm=TRUE)) }
  # per-comparison meta columns constant?
  mc <- setdiff(names(t), c("feature",cols)); o$meta_const <- all(sapply(mc, function(m) uniqueN(t[[m]])==1))
  o$meta <- as.list(t[1, ..mc])
  res[[r$cid]] <- o
  set(E, j="feature", value=p$feature); E[, i := r$i]; E[, cid := r$cid]; E[, layer := r$layer]; E[, isY := isY]; ALL[[r$cid]] <- E
}
saveRDS(list(res=res, ALL=rbindlist(ALL), reg=reg, C=C, xb=xb), "v1.rds")
S <- rbindlist(lapply(res, function(o) { o$meta <- NULL; as.data.table(o[!sapply(o, is.null)]) }), fill=TRUE)
fwrite(S, "q1_per_table.tsv", sep="\t")
cat("\n== Q1 ==\n")
print(S[, .(cid, n_pq, n_tab, n_reg, feat_same_order, dup_feat, empty_feat, ws_feat)])
mx <- grep("^maxabs_|^strmis_|^NAmis_", names(S), value=TRUE)
print(S[, c("cid", grep("^maxabs_", names(S), value=TRUE)), with=FALSE], digits=3)
cat("total string mismatches by col:\n"); print(colSums(S[, grep("^strmis_", names(S), value=TRUE), with=FALSE], na.rm=TRUE))
cat("total NA-pattern mismatches by col:\n"); print(colSums(S[, grep("^NAmis_", names(S), value=TRUE), with=FALSE], na.rm=TRUE))
cat("max rel diff by col:\n"); print(sapply(S[, grep("^maxrel_", names(S), value=TRUE), with=FALSE], max, na.rm=TRUE))
print(S[, .(cid, n_const, n_range, n_regrow, se_NA, eff_NA, p_NA, p_zero, d_NA, q_is_BH_maxabs, meta_const)])
cat("column sets:\n"); print(S[, .N, by=cols]); print(S[, .N, by=extra_cols])
print(S[, grep("^y_|cid", names(S), value=TRUE), with=FALSE][grepl("yousri", cid)])
