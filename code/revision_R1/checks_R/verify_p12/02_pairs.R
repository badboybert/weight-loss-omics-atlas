source("<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_p12/00_common.R")
rd <- function(g) read.delim(file.path(OUT, paste0("meta_", g, ".tsv")), stringsAsFactors = FALSE, check.names = FALSE, quote = "", colClasses = "character")
claimed <- function(panel) read.delim(file.path(A04, "effects", paste0(panel, "__baseline_to_end.pairs.tsv")), stringsAsFactors = FALSE, colClasses = "character")
mk <- function(m, pid, visit, pre, post, arm, keep = rep(TRUE, nrow(m))) {
  m <- m[keep, ]
  a <- m[m[[visit]] == pre, ]; b <- m[m[[visit]] == post, ]
  cat("  pre samples:", nrow(a), " post samples:", nrow(b), " dup pre pid:", sum(duplicated(a[[pid]])), " dup post pid:", sum(duplicated(b[[pid]])), "\n")
  ids <- sort(intersect(a[[pid]], b[[pid]]))
  data.frame(participant = ids, pre = a$gsm[match(ids, a[[pid]])], post = b$gsm[match(ids, b[[pid]])],
             arm = a[[arm]][match(ids, a[[pid]])], arm_post = b[[arm]][match(ids, b[[pid]])], stringsAsFactors = FALSE)
}
cmp <- function(mine, cl, label) {
  cat("  MINE n pairs:", nrow(mine), " arms:"); print(table(mine$arm))
  cat("  arm pre!=post:", sum(mine$arm != mine$arm_post), "\n")
  cat("  CLAIMED n pairs:", nrow(cl), " arms:"); print(table(cl$arm))
  cat("  claimed dup samples:", sum(duplicated(c(cl$pre, cl$post))), " dup participants:", sum(duplicated(cl$participant)), "\n")
  a <- paste(mine$participant, mine$pre, mine$post, mine$arm); b <- paste(cl$participant, cl$pre, cl$post, cl$arm)
  cat("  identical pair sets (participant, pre, post, arm):", setequal(a, b), " only mine:", length(setdiff(a, b)), " only claimed:", length(setdiff(b, a)), "\n")
  if (length(setdiff(a, b))) print(utils::head(setdiff(a, b), 8)); if (length(setdiff(b, a))) print(utils::head(setdiff(b, a), 8))
  saveRDS(mine, file.path(OUT, paste0("pairs_", label, ".rds")))
}

cat("== GSE84046\n"); m <- rd("GSE84046")
p <- mk(m, "subjectid", "time of sampling (before/after)", "before", "after", "protein content restricted diet")
p$arm <- c(high = "high_protein", normal = "normal_protein")[p$arm]; p$arm_post <- c(high = "high_protein", normal = "normal_protein")[p$arm_post]
# title cross-check: <id>_<HP|SP>_t<0|12>w
tt <- do.call(rbind, strsplit(m$title, "_")); cat("  title id == subjectid:", all(tt[, 1] == m$subjectid), " title time agrees:", all((tt[, 3] == "t0w") == (m[["time of sampling (before/after)"]] == "before")),
   " title arm agrees:", all((tt[, 2] == "HP") == (m[["protein content restricted diet"]] == "high")), "\n")
print(table(tt[, 2], m[["protein content restricted diet"]]))
cmp(p, claimed("gse84046_adipose"), "GSE84046")

cat("== GSE77962\n"); m <- rd("GSE77962")
print(table(m$subject_id)[table(m$subject_id) != 3])
print(table(m[["time point"]], m$treatment))
p <- mk(m, "subject_id", "time point", "at study start", "after weight loss period", "treatment")
ab <- c("low-calorie diet" = "LCD", "very-low-calorie diet" = "VLCD"); p$arm <- ab[p$arm]; p$arm_post <- ab[p$arm_post]
cat("  title subject agrees:", all(sub(".*subject ", "", m$title) == m$subject_id), " title visit agrees:", all(mapply(grepl, m[["time point"]], m$title, fixed = TRUE)), "\n")
cl <- claimed("gse77962_adipose"); cmp(p, cl, "GSE77962")
# weight check: post weight < pre weight?
w <- as.numeric(m[["weight (kg)"]]); names(w) <- m$gsm
cat("  weight change post-pre (kg): mean", mean(w[p$post] - w[p$pre]), " n gained:", sum(w[p$post] - w[p$pre] > 0), "\n")

cat("== GSE43471\n"); m <- rd("GSE43471")
print(table(m[["sample group"]], m[["time point"]]))
k <- paste(m$participant_id, m[["time point"]]); cat("  participant x visit with >1 array:\n"); print(m[k %in% k[duplicated(k)], c("gsm", "title", "participant_id", "sample group", "time point")])
g <- tapply(m[["sample group"]], m$participant_id, function(x) length(unique(x))); cat("  participants with >1 group:", sum(g > 1), "\n")
m1 <- m[!duplicated(k), ]
p <- mk(m1, "participant_id", "time point", "baseline", "6 month", "sample group", keep = m1[["sample group"]] %in% c("diet", "diet+exercise"))
cl <- claimed("gse43471_adipose"); print(utils::head(cl, 3))
cat("  MINE n:", nrow(p)); print(table(p$arm)); cat("  CLAIMED n:", nrow(cl)); print(table(cl$arm))
cat("  participant sets equal:", setequal(p$participant, cl$participant), " arms equal:", all(cl$arm == p$arm[match(cl$participant, p$participant)]), "\n")
cat("  claimed keys well-formed:", all(cl$pre == paste0("P", cl$participant, "_baseline")), all(cl$post == paste0("P", cl$participant, "_end_wl")), "\n")
cat("  all-group pairs (incl. control/exercise):"); pa <- mk(m1, "participant_id", "time point", "baseline", "6 month", "sample group"); print(table(pa$arm))
saveRDS(p, file.path(OUT, "pairs_GSE43471.rds"))

cat("== GSE199063\n"); m <- rd("GSE199063")
print(table(m$time_point)); cat("  title == subject_time:", all(m$title == paste0(m$subject_id, "_", m$time_point)), "\n")
print(utils::head(m[m$time_point == "Control", c("gsm", "title", "subject_id")], 5))
cat("  control subject ids overlapping RYGB ids:", length(intersect(m$subject_id[m$time_point == "Control"], m$subject_id[m$time_point != "Control"])), "\n")
m$arm <- ifelse(m$time_point == "Control", "control", "RYGB")
p <- mk(m, "subject_id", "time_point", "Baseline", "2_year", "arm")
cl <- claimed("gse199063_adipose"); cmp(p, cl, "GSE199063")
cat("  control GSMs inside claimed pairs:", sum(c(cl$pre, cl$post) %in% m$gsm[m$time_point == "Control"]), "\n")

cat("== GSE141221\n"); m <- rd("GSE141221"); names(m)[3] <- "cid"; m$cid <- sub(".*: ", "", m$cid)
hdr <- readLines(gzfile(file.path(TX, "raw/GSE141221_cleaned_count.csv.gz")), n = 1); cols <- unq(strsplit(hdr, ",")[[1]]); cols <- cols[cols != ""]
cat("  count columns:", length(cols), " dup:", sum(duplicated(cols)), "\n")
core <- sub("_S[0-9]+$", "", m$title); m$rerun <- grepl("b$", core); m$col <- gsub("-", "_", sub("b$", "", core))
cat("  title forms not matching d-ddd-d-d(b)_Sn:", sum(!grepl("^[0-9]+-[0-9]+-[0-9]+-[0-9]b?_S[0-9]+$", m$title)), "\n")
print(utils::head(m$title[!grepl("^[0-9]+-[0-9]+-[0-9]+-[0-9]b?_S[0-9]+$", m$title)], 10))
m$tind <- sub("-[0-9]b?$", "", core); m$tvis <- sub("b$", "", sub(".*-", "", core))
cat("  title individual == characteristic individual:", sum(m$tind == m$individual), "/", nrow(m), "; title visit digit == CID digit:", sum(paste0("CID", m$tvis) == m$cid), "/", nrow(m), "\n")
cat("  GSM rows:", nrow(m), " reruns(b):", sum(m$rerun), " distinct col keys:", length(unique(m$col)), " keys in count matrix:", sum(unique(m$col) %in% cols), " count cols without GSM:", sum(!cols %in% m$col), "\n")
print(utils::head(setdiff(cols, m$col), 10))
u <- m[m$col %in% cols, ]; kk <- table(u$col); cat("  count columns claimed by >1 GSM:", sum(kk > 1), "\n")
d <- u[u$col %in% names(kk)[kk > 1], ]; cat("   of those, GSM rows disagreeing on individual/cid within a column:",
    sum(tapply(paste(d$individual, d$cid), d$col, function(x) length(unique(x))) > 1), "\n")
u1 <- u[!duplicated(u$col), ]; u1$gsm0 <- u1$gsm; u1$gsm <- u1$col; u1$arm <- "LCD"
print(table(u1$cid))
p <- mk(u1, "individual", "cid", "CID1", "CID2", "arm")
cl <- claimed("gse141221_adipose"); print(utils::head(cl, 3)); cmp(p, cl, "GSE141221")
saveRDS(u1, file.path(OUT, "meta141221_cols.rds"))
