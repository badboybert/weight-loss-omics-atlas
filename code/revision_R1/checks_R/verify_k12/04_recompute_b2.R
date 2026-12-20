suppressMessages(library(data.table))
R1 <- "<PROJECT>/signature-pivot/revision_R1"
D  <- "<PROJECT>/data"
A <- file.path(R1, "04_analysis"); V <- file.path(A, "verify_k12")
rd <- function(p) { x <- fread(p, sep = "\t", quote = "", colClasses = "character", na.strings = NULL, encoding = "UTF-8"); stopifnot(nrow(x) > 0); x }
num <- function(x) suppressWarnings(as.numeric(gsub(",", ".", x)))
ms <- function(x, lab) { x <- num(x); cat(sprintf("  %s: mean %.3f SD %.3f n %d (NA %d) range %.2f..%.2f\n", lab, mean(x, na.rm = TRUE), sd(x, na.rm = TRUE), sum(!is.na(x)), sum(is.na(x)), min(x, na.rm = TRUE), max(x, na.rm = TRUE))) }
pct <- function(k, n, lab) cat(sprintf("  %s: %d of %d = %.2f%%\n", lab, k, n, 100 * k / n))

cat("==== Palau S8 ====\n")
p <- fread(file.path(D, "metabolome/reversal_raw/palau_S8_raw.csv"), colClasses = "character", check.names = FALSE)
t5 <- grep("_T5$", names(p), value = TRUE); cat("  n _T5 cols", length(t5), "; clinical T5 cols:", paste(head(t5, 12), collapse = " "), "\n")
met <- setdiff(sub("_T5$", "", t5), c("MEDDM","MEDCOL","MEDINF","MEDHTA","GLU","INS","HOMA","HBA1C","HBA1C.mmol.mol","PESO","bmi","CC","CINT","CAD","TAD","TAS","TG","COL","LDL","HDL","VLDL","PCR","LEP","ADIPO","GOT","GPT","GGT","URICO","CREAT","UREA","HIERRO","TRANSF","FERR"))
has5 <- rowSums(sapply(paste0(met, "_T5"), function(cc) !is.na(num(p[[cc]])))) > 0; cat("  participants with any metabolite at T5:", sum(has5), "\n")
q <- p[has5]; print(table(q$SURGERY, useNA = "ifany")); print(table(q$GENDER, useNA = "ifany"))
ms(q$AGE, "age"); ms(q$bmi_T0, "BMI T0"); ms(q$HOMA_T0, "HOMA T0"); ms(q$PESO_T0, "weight T0")
dw <- num(q$PESO_T5) - num(q$PESO_T0); ms(dw, "dW kg"); ms(100 * dw / num(q$PESO_T0), "dW %")
cat("  MEDDM_T0:"); print(table(q$MEDDM_T0, useNA = "ifany")); cat("  MEDCOL_T0:"); print(table(q$MEDCOL_T0, useNA = "ifany"))
npair <- sapply(met, function(m) sum(!is.na(num(q[[paste0(m, "_T5")]])) & !is.na(num(q[[paste0(m, "_T0")]])))); cat("  metabolites:", length(met), "; with 27 pairs:", sum(npair == 27), "; range of others:", range(npair[npair < 27]), "\n")
cat("  all 39: sex "); print(table(p$GENDER))

cat("==== Leipzig, the 16 analysed ====\n")
lz <- rd(file.path(A, "panels_meth/leipzig.pairs.tsv")); sl <- rd(file.path(V, "leipzig_sdrf_view.tsv"))
cat("  assay names sample:", paste(head(sl$`Assay Name`, 5), collapse = ","), " source:", paste(head(sl$`Source Name`, 5), collapse = ","), "\n")
key <- if (all(lz$pre %in% sl$`Assay Name`)) "Assay Name" else if (all(lz$pre %in% sl$`Source Name`)) "Source Name" else NA; cat("  join key:", key, "\n")
if (!is.na(key)) { sb <- sl[!duplicated(get(key))]; pre <- sb[match(lz$pre, get(key))]; post <- sb[match(lz$post, get(key))]
  print(pre[, .(ind = `Characteristics[individual]`, age = `Characteristics[age]`, sex = `Characteristics[sex]`, bmi = `Characteristics[bmi]`, w = `Characteristics[weight]`, h = `Characteristics[height]`, cohort = `Characteristics[cohort]`, post_age = post$`Characteristics[age]`, post_bmi = post$`Characteristics[bmi]`, post_w = post$`Characteristics[weight]`)])
  pct(sum(pre$`Characteristics[sex]` == "female"), nrow(pre), "women"); ms(pre$`Characteristics[age]`, "age at pre sample"); ms(pre$`Characteristics[bmi]`, "BMI at pre sample (as deposited)")
  bm <- num(pre$`Characteristics[weight]`) / (num(pre$`Characteristics[height]`) / 100)^2; ms(bm, "BMI from weight/height^2")
  print(table(pre$`Characteristics[cohort]`, pre$`Characteristics[sex]`)) }

cat("==== Ahrens GSE48452 ====\n")
a <- rd(file.path(V, "geo_gse48452.tsv")); print(table(a$`bariatric surgery`, useNA = "ifany"))
a[, pid := sub("-[0-9]+$", "", sub("^liver, [^,]*, ", "", title))]; cat("  title examples:", paste(head(a[`bariatric surgery` != "NA" & !is.na(`bariatric surgery`) & nzchar(`bariatric surgery`), title], 6), collapse = " ; "), "\n")
bs <- a[`bariatric surgery` %in% c("before surgery", "after surgery")]
print(bs[order(pid), .(title, pid, other_id, `bariatric surgery`, Sex, age, bmi)])

cat("==== Barberio GSE161643 ====\n")
b <- rd(file.path(V, "geo_gse161643.tsv")); b[, pid := sub(" .*", "", title)]; b[, tp := ifelse(grepl("Pre", title), "pre", "post")]
pre <- b[tp == "pre"]; post <- b[tp == "post"][match(pre$pid, pid)]; cat("  participants", nrow(pre), " paired", sum(!is.na(post$pid)), "\n")
ms(pre$`age (yr)`, "age"); ms(pre$`body mass index`, "BMI pre"); wl <- 100 * (num(post$`weight (kg)`) - num(pre$`weight (kg)`)) / num(pre$`weight (kg)`); ms(wl, "weight change %")
print(table(pre$group))

cat("==== Seaborne GSE114763 ====\n")
s <- rd(file.path(V, "geo_gse114763.tsv")); s[, pid := sub(".*Participant_([0-9]+).*", "\\1", title)]; u <- s[!duplicated(pid)]; cat("  participants", nrow(u), "\n"); print(table(u$gender))
ms(u$age, "age"); bm <- num(sub(" *kg", "", u$weight)) / (num(sub(" *cm", "", u$height)) / 100)^2; ms(bm, "BMI computed")
print(table(sub(".*Muscle_(.*)_Participant.*", "\\1", s$title)))

cat("==== Landen GSE171140 ====\n")
