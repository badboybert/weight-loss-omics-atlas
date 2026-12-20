V12 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_p12"
source(file.path(V12, "00_common.R"))
P7 <- file.path(A04, "verify_p7")
for (g in c("GSE141221", "GSE77962", "GSE199063")) {
  L <- readLines(gzfile(file.path(TX, "raw", paste0(g, "_series_matrix.txt.gz"))), warn = FALSE)
  cat("\n#####", g, "\n"); s <- L[grepl("^!Series_(title|summary|overall_design|pubmed_id|relation)", L)]; cat(substr(s, 1, 3000), sep = "\n")
}
rd <- function(g) read.delim(file.path(V12, paste0("meta_", g, ".tsv")), stringsAsFactors = FALSE, check.names = FALSE, quote = "", colClasses = "character")
cat("\n== GSE141221\n"); m <- rd("GSE141221"); names(m)[3] <- "cid"; m$cid <- sub(".*: ", "", m$cid)
hdr <- readLines(gzfile(file.path(TX, "raw/GSE141221_cleaned_count.csv.gz")), n = 1); cols <- unq(strsplit(hdr, ",")[[1]]); cols <- cols[cols != ""]
core <- sub("_S[0-9]+$", "", m$title); m$rerun <- grepl("b$", core); m$col <- gsub("-", "_", sub("b$", "", core))
cat("GSM:", nrow(m), " reruns b:", sum(m$rerun), " count cols:", length(cols), " cols w/o GSM:", sum(!cols %in% m$col), " GSM keys not in counts:", sum(!unique(m$col) %in% cols), "\n")
print(table(cid = m$cid, rerun = m$rerun))
kk <- table(m$col); cat("keys with >1 GSM:", sum(kk > 1), "\n"); print(m[m$col %in% names(kk)[kk > 1], c("gsm", "title", "cid", "individual")][1:min(12, sum(m$col %in% names(kk)[kk>1])), ])
u <- m[m$col %in% cols & !duplicated(m$col), ]
cat("title-derived visit vs cid mismatch:", sum(paste0("CID", sub(".*_", "", u$col)) != u$cid), "\n")
tb <- table(u$individual, u$cid); cat("max samples per participant x visit:", max(tb), "\n")
pat <- apply(tb > 0, 1, function(r) paste(colnames(tb)[r], collapse = "+")); print(table(pat))
all3 <- names(pat)[pat == "CID1+CID2+CID3"]; cat("GSE141221 three-visit participants:", length(all3), "\n")
# centre prefix
cat("centre (first digit of individual) among all3:\n"); print(table(sub("-.*", "", all3)))
cat("sex digit (last) among all3:\n"); print(table(sub(".*-", "", all3)))
cat("centre x all3 among those with CID1+CID2:\n"); p12 <- names(pat)[grepl("CID1\\+CID2", pat)]; print(table(centre = sub("-.*", "", p12), all3 = p12 %in% all3))
saveRDS(list(u = u, all3 = all3, p12 = p12), file.path(P7, "meta141221.rds"))
cl <- read.delim(file.path(A04, "effects/gse141221_adipose__baseline_to_stable.pairs.tsv"), colClasses = "character")
cl2 <- read.delim(file.path(A04, "effects/gse141221_adipose__baseline_to_end_all3.pairs.tsv"), colClasses = "character")
cl3 <- read.delim(file.path(A04, "effects/gse141221_adipose__end_to_stable.pairs.tsv"), colClasses = "character")
mine <- data.frame(participant = sort(all3)); mine$b <- u$col[match(paste(mine$participant, "CID1"), paste(u$individual, u$cid))]; mine$e <- u$col[match(paste(mine$participant, "CID2"), paste(u$individual, u$cid))]; mine$s <- u$col[match(paste(mine$participant, "CID3"), paste(u$individual, u$cid))]
cat("claimed n:", nrow(cl), nrow(cl2), nrow(cl3), " participants equal:", setequal(cl$participant, mine$participant), setequal(cl2$participant, mine$participant), setequal(cl3$participant, mine$participant), "\n")
o <- match(mine$participant, cl$participant); cat("pairs identical: stable", all(cl$pre[o] == mine$b & cl$post[o] == mine$s), " end", all(cl2$pre[match(mine$participant, cl2$participant)] == mine$b & cl2$post[match(mine$participant, cl2$participant)] == mine$e), " rebound", all(cl3$pre[match(mine$participant, cl3$participant)] == mine$e & cl3$post[match(mine$participant, cl3$participant)] == mine$s), "\n")
cat("dup samples in claimed pre∪post per file:", sum(duplicated(c(cl$pre, cl$post))), sum(duplicated(c(cl2$pre, cl2$post))), sum(duplicated(c(cl3$pre, cl3$post))), "\n")

cat("\n== GSE77962\n"); m <- rd("GSE77962")
tb <- table(m$subject_id, m[["time point"]]); cat("max per cell:", max(tb), "\n"); pat <- apply(tb > 0, 1, function(r) paste(colnames(tb)[r], collapse = "+")); print(table(pat))
all3 <- names(pat)[rowSums(tb > 0) == 3]; cat("GSE77962 three-visit participants:", length(all3), "\n")
cat("title visit agrees:", all(mapply(grepl, m[["time point"]], m$title, fixed = TRUE)), " title subject agrees:", all(sub(".*subject ", "", m$title) == m$subject_id), "\n")
cat("CEL name (description) subject/visit/arm vs characteristics:\n"); d <- do.call(rbind, strsplit(sub("\\.CEL$", "", m$description), "_")); print(head(d, 3))
cat(" subj agree:", sum(as.integer(sub("AP", "", d[, 1])) == as.integer(m$subject_id)), "/", nrow(m), " visit digit vs time point:\n"); print(table(d[, 2], m[["time point"]])); print(table(d[, 3], m$treatment))
cat("dup CEL names:", sum(duplicated(m$description)), "\n")
ar <- tapply(m$treatment, m$subject_id, function(x) length(unique(x))); cat("participants with >1 arm:", sum(ar > 1), "\n")
sx <- tapply(m$Sex, m$subject_id, function(x) length(unique(x))); cat("participants with >1 sex:", sum(sx > 1), "\n")
w <- as.numeric(m[["weight (kg)"]]); vis <- c("at study start" = "b", "after weight loss period" = "e", "after weight stable period" = "s")[m[["time point"]]]
W <- tapply(w, list(m$subject_id, vis), mean); arm <- tapply(m$treatment, m$subject_id, `[`, 1); sex <- tapply(m$Sex, m$subject_id, `[`, 1)
df <- data.frame(id = rownames(W), W, arm = arm[rownames(W)], sex = sex[rownames(W)], all3 = rownames(W) %in% all3)
df$loss_end <- df$e - df$b; df$loss_stable <- df$s - df$b; df$regain <- df$s - df$e; df$pct_end <- 100 * df$loss_end / df$b; df$pct_st <- 100 * df$loss_stable / df$b
cat("arms among all3:"); print(table(df$arm[df$all3])); cat("sex among all3:"); print(table(df$sex[df$all3], df$arm[df$all3]))
print(df[!df$all3, ])
agg <- function(x) sprintf("%.2f (SD %.2f; range %.1f..%.1f)", mean(x), sd(x), min(x), max(x))
for (a in c("low-calorie diet", "very-low-calorie diet")) { z <- df[df$all3 & df$arm == a, ]
  cat(a, "n=", nrow(z), "\n  kg b->e:", agg(z$loss_end), "\n  kg b->s:", agg(z$loss_stable), "\n  kg e->s:", agg(z$regain), "\n  % b->e:", agg(z$pct_end), " % b->s:", agg(z$pct_st), "\n  n regained >0 kg e->s:", sum(z$regain > 0), " share of loss retained at s:", sum(z$loss_stable) / sum(z$loss_end), "\n") }
saveRDS(list(m = m, df = df, all3 = all3), file.path(P7, "meta77962.rds"))
for (cn in c("baseline_to_end_all3", "baseline_to_stable", "end_to_stable")) { cl <- read.delim(file.path(A04, "effects", paste0("gse77962_adipose__", cn, ".pairs.tsv")), colClasses = "character")
  pv <- list(baseline_to_end_all3 = c("at study start", "after weight loss period"), baseline_to_stable = c("at study start", "after weight stable period"), end_to_stable = c("after weight loss period", "after weight stable period"))[[cn]]
  g1 <- m$gsm[match(paste(cl$participant, pv[1]), paste(m$subject_id, m[["time point"]]))]; g2 <- m$gsm[match(paste(cl$participant, pv[2]), paste(m$subject_id, m[["time point"]]))]
  cat(cn, "claimed n:", nrow(cl), " set equal:", setequal(cl$participant, all3), " pre ok:", all(cl$pre == g1), " post ok:", all(cl$post == g2), " arms:", paste(names(table(cl$arm)), table(cl$arm), collapse = " "), "\n") }

cat("\n== GSE199063\n"); m <- rd("GSE199063"); tb <- table(m$subject_id[m$time_point != "Control"], m$time_point[m$time_point != "Control"]); cat("max per cell:", max(tb), "\n")
pat <- apply(tb > 0, 1, function(r) paste(colnames(tb)[r], collapse = "+")); print(table(pat)); print(table(m$gender, m$time_point))
for (cn in c("baseline_to_end", "baseline_to_year5")) { cl <- read.delim(file.path(A04, "effects", paste0("gse199063_adipose__", cn, ".pairs.tsv")), colClasses = "character")
  post <- if (cn == "baseline_to_end") "2_year" else "5_year"; ids <- intersect(m$subject_id[m$time_point == "Baseline"], m$subject_id[m$time_point == post])
  cat(cn, "claimed n:", nrow(cl), " mine:", length(ids), " equal:", setequal(ids, cl$participant), " pre ok:", all(cl$pre == m$gsm[match(paste(cl$participant, "Baseline"), paste(m$subject_id, m$time_point))]), " post ok:", all(cl$post == m$gsm[match(paste(cl$participant, post), paste(m$subject_id, m$time_point))]), "\n") }
