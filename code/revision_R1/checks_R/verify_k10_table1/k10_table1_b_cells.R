# K10 independent check of Table 1 "b" cells and open cells (R; producing side used Python)
# Author: Bertrand Tan (verification script). Read-only on all inputs.
R1 <- "<PROJECT>/signature-pivot/revision_R1"
D  <- "<PROJECT>/data"
rd <- function(p, ...) { x <- read.delim(p, check.names = FALSE, stringsAsFactors = FALSE, quote = "", ...); stopifnot(nrow(x) > 0); x }
ms <- function(x) sprintf("mean %.2f SD %.2f n %d (range %s-%s)", mean(x, na.rm=TRUE), sd(x, na.rm=TRUE), sum(!is.na(x)), min(x,na.rm=TRUE), max(x,na.rm=TRUE))
pw <- function(sex) { f <- sum(tolower(substr(sex,1,1)) == "f"); sprintf("%d F of %d = %.1f%%", f, length(sex), 100*f/length(sex)) }
cat("\n==== Vink GSE77962 ====\n")
v <- rd(file.path(R1, "04_analysis/panels/gse77962_adipose.samples.tsv"))
b <- v[v$visit=="baseline",]; e <- v[v$visit=="end_wl",]; s <- v[v$visit=="weight_stable",]
stopifnot(!anyDuplicated(b$participant), !anyDuplicated(e$participant), !anyDuplicated(s$participant))
p48 <- intersect(b$participant, e$participant); cat("pairs baseline+end:", length(p48), "\n")
p46 <- Reduce(intersect, list(b$participant, e$participant, s$participant)); cat("all three:", length(p46), "\n")
b48 <- b[match(p48,b$participant),]; e48 <- e[match(p48,e$participant),]
cat("arms:"); print(table(b48$arm))
cat("women:", pw(b48$sex), "\n"); cat("age:", ms(b48$`age (yrs)`), "\n"); cat("BMI:", ms(b48$`bmi (kg/m2)`), "\n")
dk <- e48$`weight (kg)` - b48$`weight (kg)`; cat("dW kg:", ms(dk), "\n"); cat("dW %:", ms(100*dk/b48$`weight (kg)`), "\n")
for (a in c("LCD","VLCD")) cat(a, "dW kg:", ms(dk[b48$arm==a]), "\n")
# stable period: weight change end -> stable, 46 with all three
b46 <- b[match(p46,b$participant),]; e46 <- e[match(p46,e$participant),]; s46 <- s[match(p46,s$participant),]
d2 <- s46$`weight (kg)` - e46$`weight (kg)`
cat("end->stable dW kg (46):", ms(d2), "\n"); print(t.test(d2))
for (a in c("LCD","VLCD")) { cat(a, "end->stable:", ms(d2[e46$arm==a]), " paired t p =", signif(t.test(d2[e46$arm==a])$p.value,3), "\n") }
cat("baseline->stable dW kg (46):", ms(s46$`weight (kg)` - b46$`weight (kg)`), "\n")
cat("46 subset: women", pw(b46$sex), " age", ms(b46$`age (yrs)`), "\n")
# sensitivity: swap of end-of-diet arrays subj 25/26 does not alter set membership
cat("\n==== Van Bussel GSE84046 ====\n")
g <- rd(file.path(R1, "04_analysis/panels/gse84046_adipose.samples.tsv"))
gb <- g[g$visit=="baseline",]; ge <- g[g$visit=="end_wl",]; stopifnot(setequal(gb$participant, ge$participant), !anyDuplicated(gb$participant))
cat("pairs:", nrow(gb), "\n"); print(table(gb$arm)); cat("women:", pw(gb$sex), "\n")
cat("BMI:", ms(gb$`screening bmi (kg/m2)`), "\n"); cat("glucose:", ms(gb$`screening glucose (mmol/l)`), "\n")
dob <- as.Date(gb$`date of birth (dd-mm-yyyy)`); cat("DOB range:", format(range(dob)), "\n")
cat("\n==== Campbell GSE43471 ====\n")
c4 <- rd(file.path(R1, "04_analysis/panels/gse43471_adipose.samples.tsv"))
cb <- c4[c4$visit=="baseline" & c4$arm %in% c("diet","diet+exercise"),]; ce <- c4[c4$visit=="end_wl",]
cb <- cb[cb$participant %in% ce$participant,]; cat("pairs:", nrow(cb), "\n"); print(table(cb$arm)); cat("women:", pw(cb$sex), "\n")
cat("\n==== Kerr GSE199063 ====\n")
k <- rd(file.path(R1, "04_analysis/panels/gse199063_adipose.samples.tsv"))
kb <- k$participant[k$visit=="baseline"]; k2 <- k$participant[k$visit=="year2"]; k5 <- k$participant[k$visit=="year5"]
cat("b&2y:", length(intersect(kb,k2)), " b&5y:", length(intersect(kb,k5)), " 2y&5y:", length(intersect(k2,k5)), "\n"); print(table(k$sex[k$arm=="RYGB"]))
cat("\n==== DiOGenes GSE141221 ====\n")
d <- rd(file.path(R1, "04_analysis/panels/gse141221_adipose.samples.tsv"))
u <- function(vv) unique(d$participant[d$visit==vv])
cat("participants b&end:", length(intersect(u("baseline"),u("end_wl"))), " all three:", length(Reduce(intersect, list(u("baseline"),u("end_wl"),u("weight_stable")))), "(panel file may hold replicates/unpaired; registry 211/107)\n")
print(table(d$all3, d$visit))
cat("\n==== Liver GSE83452 ====\n")
l <- rd(file.path(R1, "04_analysis/panels/gse83452_liver.samples.tsv"))
lb <- l[l$visit=="baseline",]; le <- l[l$visit=="end_wl",]; stopifnot(setequal(lb$participant, le$participant), !anyDuplicated(lb$participant))
cat("pairs:", nrow(lb), "\n"); print(table(lb$arm)); cat("women:", pw(lb$sex), "\n"); cat("age (baseline rows):", ms(lb$age), "\n")
le2 <- le[match(lb$participant, le$participant),]
cat("sex agree base vs follow-up:", sum(lb$sex==le2$sex), "of", nrow(lb), "; age diff follow-up - baseline:"); print(table(le2$age - lb$age))
for (a in c("diet","surgery")) cat(a, ": women", pw(lb$sex[lb$arm==a]), " age", ms(lb$age[lb$arm==a]), "\n")
cat("\n==== DIRECT-PLUS E-MTAB-12527 ====\n")
pr <- rd(file.path(R1, "04_analysis/panels_meth/directplus.pairs.tsv")); cat("pairs:", nrow(pr), "\n"); print(table(pr$arm))
sd <- rd(file.path(D, "methylation/directplus_e12527/E-MTAB-12527.sdrf.txt"))
names(sd)[c(3,4,7,9,29,31)] <- c("ind","age","sex","disease","time","diet")
s0 <- unique(sd[sd$time==0, c("ind","age","sex","disease","diet")]); stopifnot(!anyDuplicated(s0$ind)); cat("SDRF individuals at time 0:", nrow(s0), "\n"); print(table(s0$diet))
ss <- rd(file.path(D, "methylation/directplus_e12527/blood_samplesheet.tsv"))
# pairs 'participant' -> which id? check against both
cat("pairs participant in SDRF ind:", sum(pr$participant %in% s0$ind), " ; pre in samplesheet basename:", sum(pr$pre %in% ss$basename), "\n")
ind <- ss$individual[match(pr$pre, ss$basename)]; cat("participant == samplesheet individual of pre:", sum(ind==pr$participant), "\n")
a <- s0[match(ind, s0$ind),]; stopifnot(!any(is.na(a$ind)))
cat("arm agree:", sum(a$diet==pr$arm), "\n"); cat("women:", pw(a$sex), "\n"); cat("age:", ms(a$age), "\n"); print(table(a$disease)); print(table(a$sex, a$diet))
for (x in c("MED","greenMED")) cat(x, "age", ms(a$age[a$diet==x]), "\n")
cat("all 256: women", pw(s0$sex), " age", ms(s0$age), "\n")
cat("\n==== CENTRAL ====\n")
ce <- rd(file.path(R1, "04_analysis/panels_meth/central.pairs.tsv")); cf <- rd(file.path(R1, "04_analysis/panels_meth/central_rule_f.pairs.tsv"))
cat("central all:", nrow(ce), " in_directplus:"); print(table(ce$in_directplus)); cat("rule f:", nrow(cf), " any in_directplus:", sum(as.logical(cf$in_directplus)), "\n")
cat("\n==== DRIFT2 GSE240184 ====\n")
dp <- rd(file.path(R1, "04_analysis/panels_meth/drift2.pairs.tsv")); cat("pairs:", nrow(dp), "\n")
ds <- rd(file.path(D, "methylation/drift2_samplesheet.tsv")); print(table(ds$timepoint))
d1 <- unique(ds[, c("subject","age","sex")]); cat("unique subject/age/sex rows:", nrow(d1), " subjects:", length(unique(d1$subject)), "\n")
d1 <- d1[!duplicated(d1$subject),]; dd <- d1[match(dp$participant, d1$subject),]; stopifnot(!any(is.na(dd$subject)))
cat("women:", pw(dd$sex), "\n"); cat("age:", ms(dd$age), "\n")
cat("\n==== Palau S8 ====\n")
p <- read.csv(file.path(D, "metabolome/reversal_raw/palau_S8_raw.csv"), check.names = FALSE); cat("rows:", nrow(p), "\n")
t5 <- grep("_T5$", names(p), value=TRUE); cat("T5 cols:", length(t5), "\n")
has <- !is.na(p$Ile_T0) & !is.na(p$Ile_T5); cat("Ile T0&T5:", sum(has), "\n"); q <- p[has,]
print(table(q$SURGERY)); cat("women:", pw(q$GENDER), "\n"); cat("age:", ms(q$AGE), "\n"); cat("BMI T0:", ms(q$bmi_T0), "\n"); cat("HOMA T0:", ms(q$HOMA_T0), "\n")
dk <- q$PESO_T5 - q$PESO_T0; cat("dW kg:", ms(dk), "\n"); cat("dW %:", ms(100*dk/q$PESO_T0), "\n")
for (tt in c("T0","T1","T2","T3","T4","T5")) { nm <- paste0("bmi_",tt); if (nm %in% names(p)) cat(nm, "all:", ms(p[[nm]]), " | analysed 27:", ms(q[[nm]]), "\n") }
print(table(q$MEDDM_T0, useNA="ifany")); cat("glucose>=126:", sum(q$GLU_T0>=126, na.rm=TRUE), "\n")
