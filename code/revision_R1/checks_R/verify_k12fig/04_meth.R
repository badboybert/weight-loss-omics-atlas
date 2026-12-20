suppressMessages(library(data.table)); options(width = 240)
ROOT <- "<PROJECT>"; R1 <- file.path(ROOT, "signature-pivot/revision_R1")
s <- fread(file.path(ROOT, "data/methylation/leipzig_e13564/E-MTAB-13564.sdrf.txt"), check.names = FALSE); nm <- names(s)
s <- s[, .(src = `Source Name`, age = `Characteristics[age]`, sex = `Characteristics[sex]`, ind = `Characteristics[individual]`, part = `Characteristics[organism part]`, bmi = `Characteristics[bmi]`, wt = `Characteristics[weight]`, ht = `Characteristics[height]`, cohort = `Characteristics[cohort]`, assay = sub("_(Grn|Red)$", "", `Assay Name`))]
s <- unique(s); cat("SDRF unique samples:", nrow(s), " individuals:", uniqueN(s$ind), "\n"); print(table(s$part, s$cohort)); print(s[, .N, by = ind][, table(N)])
pr <- fread(file.path(R1, "04_analysis/panels_meth/leipzig.pairs.tsv"), colClasses = "character"); cat("pairs:", nrow(pr), "\n")
m <- merge(pr, s, by.x = "pre", by.y = "assay", all.x = TRUE); m <- merge(m, s, by.x = "post", by.y = "assay", all.x = TRUE, suffixes = c(".pre", ".post"))
print(m[, .(participant, pre, post, ind.pre, ind.post, sex.pre, sex.post, age.pre, age.post, bmi.pre, bmi.post, wt.pre, wt.post, ht.pre, part.pre, part.post, cohort.pre)])
ck <- m[, .(same_ind = all(ind.pre == ind.post), part_eq_ind = all(participant == as.character(ind.pre)), same_sex = all(sex.pre == sex.post), pre_earlier = all(age.pre <= age.post))]; print(ck)
m[, e_age := pmin(age.pre, age.post)][, e_bmi := ifelse(age.pre <= age.post, bmi.pre, bmi.post)][, e_wt := ifelse(age.pre <= age.post, wt.pre, wt.post)][, l_wt := ifelse(age.pre <= age.post, wt.post, wt.pre)]
m[, bmi_calc := e_wt / ifelse(ht.pre > 3, ht.pre / 100, ht.pre)^2]
cat(sprintf("Leipzig analysed: n %d; women %d; age %.2f (SD %.2f) range %.1f-%.1f; BMI(sdrf) %.2f (SD %.2f); BMI(calc wt/ht2) %.2f (SD %.2f); weight change %.2f kg (SD %.2f); pct %.2f (SD %.2f); years between %.2f (%.1f to %.1f)\n",
  nrow(m), sum(m$sex.pre == "Female" | m$sex.pre == "female"), mean(m$e_age), sd(m$e_age), min(m$e_age), max(m$e_age), mean(m$e_bmi), sd(m$e_bmi), mean(m$bmi_calc), sd(m$bmi_calc), mean(m$l_wt - m$e_wt), sd(m$l_wt - m$e_wt), mean(100 * (m$l_wt - m$e_wt) / m$e_wt), sd(100 * (m$l_wt - m$e_wt) / m$e_wt), mean(abs(m$age.post - m$age.pre)), min(abs(m$age.post - m$age.pre)), max(abs(m$age.post - m$age.pre))))
cat("individuals in SDRF with 2+ blood samples not in pairs:", setdiff(s[part == "blood", .N, by = ind][N >= 2]$ind, m$ind.pre), "\n"); print(s[ind %in% setdiff(s[, .N, by = ind][N >= 2]$ind, m$ind.pre)][order(ind, age)])
cat("individuals with >2 samples among analysed:\n"); print(s[ind %in% m$ind.pre, .N, by = .(ind, part)][N != 2])
## Landen GSE171140
con <- gzfile(file.path(ROOT, "data/methylation/raw/GSE171140_series_matrix.txt.gz")); L <- readLines(con, n = 200); close(con); L <- L[grepl("^!Sample_", L)]
sp <- lapply(L, function(x) { p <- strsplit(x, "\t")[[1]]; gsub('^"|"$', "", p) }); keys <- sapply(sp, `[`, 1); cat("sample fields:\n"); print(table(keys))
G <- data.table(gsm = sp[[which(keys == "!Sample_geo_accession")]][-1], title = sp[[which(keys == "!Sample_title")]][-1])
for (i in which(keys == "!Sample_characteristics_ch1")) { v <- sp[[i]][-1]; k <- unique(sub(":.*", "", v[nzchar(v)])); cat("char key(s):", k, "\n"); for (kk in k) G[[kk]][startsWith(v, paste0(kk, ":"))] <- sub("^[^:]*: *", "", v[startsWith(v, paste0(kk, ":"))]) }
for (i in which(keys %in% c("!Sample_description", "!Sample_source_name_ch1"))) G[[paste0(keys[i], i)]] <- sp[[i]][-1]
cat("GSM:", nrow(G), "\n"); print(G[1:6]); for (cn in setdiff(names(G), c("gsm", "title", "age"))) if (uniqueN(G[[cn]]) < 40) print(table(G[[cn]], useNA = "a"))
saveRDS(G, "landen_G.rds"); ss <- fread(file.path(ROOT, "data/methylation/gse171140_samplesheet.tsv")); cat("samplesheet:", dim(ss), "\n"); print(ss[1:5]); for (cn in names(ss)) if (uniqueN(ss[[cn]]) < 15) print(table(ss[[cn]], useNA = "a"))
desc <- grep("same individual|same participant|same subject", unlist(G), value = TRUE, ignore.case = TRUE); cat("notes mentioning same individual:", length(desc), "\n"); print(head(unique(desc), 12))
