# Vink GSE77962: weight change by GEO-labelled subject (title) vs re-paired participant column
R1 <- "<PROJECT>/signature-pivot/revision_R1"
v <- read.delim(file.path(R1, "04_analysis/panels/gse77962_adipose.samples.tsv"), check.names=FALSE, quote="")
v$subj <- as.integer(sub(".*subject ", "", v$title)); stopifnot(!any(is.na(v$subj)))
cat("rows where participant != title subject:\n"); print(v[v$participant != v$subj, c("sample","title","participant","visit","arm","weight (kg)","sex","age (yrs)")])
ms <- function(x) sprintf("mean %.2f SD %.2f n %d", mean(x), sd(x), length(x))
f <- function(id) { b <- v[v$visit=="baseline",]; e <- v[v$visit=="end_wl",]; s <- v[v$visit=="weight_stable",]
  p <- intersect(b[[id]], e[[id]]); bb <- b[match(p,b[[id]]),]; ee <- e[match(p,e[[id]]),]
  dk <- ee$`weight (kg)`-bb$`weight (kg)`; cat(id, "n", length(p), "| dW kg", ms(dk), "| dW %", ms(100*dk/bb$`weight (kg)`), "\n")
  for (a in c("LCD","VLCD")) cat("  ", a, ms(dk[bb$arm==a]), " SEM", round(sd(dk[bb$arm==a])/sqrt(sum(bb$arm==a)),2), "\n")
  cat("   women", sum(bb$sex=="female"), "age", ms(bb$`age (yrs)`), "BMI", ms(bb$`bmi (kg/m2)`), "\n")
  p3 <- Reduce(intersect, list(b[[id]], e[[id]], s[[id]])); e3 <- e[match(p3,e[[id]]),]; s3 <- s[match(p3,s[[id]]),]; d2 <- s3$`weight (kg)`-e3$`weight (kg)`
  cat("   end->stable n", length(p3), ms(d2), " t-test p", signif(t.test(d2)$p.value,3), " range", range(d2), "\n")
  for (a in c("LCD","VLCD")) cat("     ", a, ms(d2[e3$arm==a]), " p", signif(t.test(d2[e3$arm==a])$p.value,3), "\n") }
f("participant"); f("subj")
