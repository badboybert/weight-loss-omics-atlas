suppressMessages({library(data.table); library(readxl)})
A <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"; W <- "<PROJECT>"
cat("=== p6v2 summary\n"); s <- fread(file.path(A,"p6v2_summary.tsv")); print(s[, .(annotation, mean=round(mean_coef,4), ci_lo=round(ci_lo,4), ci_hi=round(ci_hi,4), pred_lo=round(pred_lo,3), pred_hi=round(pred_hi,3), max=round(max,3))])
pp <- fread(file.path(A,"p6v2_per_panel.tsv")); print(pp[annotation=="changed_in_other_cohorts", .(panel, coef=round(coef,4), lo=round(lo,4), hi=round(hi,4))])
cat("=== methylome three cohorts\n")
rd <- function(f){ x <- fread(file.path(A,"effects_meth",f), select=c("cpg","mean_change","sd_change","p")); x[, d:=mean_change/sd_change]; x[, q:=p.adjust(p,"BH")]; x }
a <- rd("directplus.tsv"); b <- rd("central_rule_f.tsv"); c <- rd("drift2.tsv"); cat("rows", nrow(a), nrow(b), nrow(c), "\n")
m <- merge(merge(a[,.(cpg,d1=d,q1=q)], b[,.(cpg,d2=d,q2=q)], by="cpg"), c[,.(cpg,d3=d,q3=q)], by="cpg"); m <- m[is.finite(d1)&is.finite(d2)&is.finite(d3)]
cat("shared CpGs", nrow(m), " same sign all three", m[, mean((d1>0&d2>0&d3>0)|(d1<0&d2<0&d3<0))], "\n")
up <- m[, (q1<.05&d1>0)|(q2<.05&d2>0)|(q3<.05&d3>0)]; dn <- m[, (q1<.05&d1<0)|(q2<.05&d2<0)|(q3<.05&d3<0)]; cat("changed in >=1", sum(up|dn), " opposite", sum(up&dn), " sig per cohort", m[,sum(q1<.05)], m[,sum(q2<.05)], m[,sum(q3<.05)], "\n")
cat("pairwise spearman d:", cor(m$d1,m$d2,method="spearman"), cor(m$d1,m$d3,method="spearman"), cor(m$d2,m$d3,method="spearman"), "\n")
# sign agreement expected if independent given each cohort's share positive
p <- c(mean(m$d1>0), mean(m$d2>0), mean(m$d3>0)); cat("share positive per cohort", p, " chance given marginals", prod(p)+prod(1-p), "\n")
cat("=== Yousri\n")
x <- as.data.table(read_excel(file.path(W,"data/proteome/raw/yousri_tables_s003.xlsx"), sheet="Supplementary_Table1", col_names=FALSE))
print(x[1:4, 1:18]); x <- x[4:.N, 1:18]; x <- x[!is.na(...1) & !is.na(suppressWarnings(as.numeric(...11)))]; cat("proteins", nrow(x), "\n")
num <- function(j) as.numeric(x[[j]])
# python cols (0-based): 9,10,11 = n,t,p 12y vs baseline; 12,13,14 = 2y vs baseline; 15,16,17 = ?
t12 <- num(11); p12 <- num(12); t2 <- num(14); p2 <- num(15); tl <- num(17); pl <- num(18); n2 <- num(13)
q2 <- p.adjust(p2,"BH"); ql <- p.adjust(pl,"BH"); s2 <- q2<.05
cat("changed 2y", sum(s2), " same sign 12y", sum(sign(t12[s2])==sign(t2[s2])), " late opposes (q<.05)", sum(s2 & ql<.05 & sign(tl)!=sign(t2)), " late continues", sum(s2 & ql<.05 & sign(tl)==sign(t2)), " n range", range(n2), "\n")
cat("=== metabolome bbs vs bagheri (atlas TSVs)\n")
PQ <- file.path(A,"verify_k09rows/pq"); bb <- fread(file.path(PQ,"bbs_metabolon__baseline_to_post.tsv")); bg <- fread(file.path(PQ,"bagheri__baseline_to_post.tsv"))
cat("bbs rows", nrow(bb), " changed", bb[, sum(q<.05,na.rm=TRUE)], " bagheri rows", nrow(bg), "\n")
bb[, k:=tolower(feature)]; bg[, k:=tolower(feature)]; mm <- merge(bb[,.(k,e1=effect,q1=q)], bg[,.(k,e2=effect,q2=q)], by="k"); cat("shared", nrow(mm), " bbs-changed among shared", mm[,sum(q1<.05)], " same direction", mm[q1<.05, mean(sign(e1)==sign(e2))], " reverse: bagheri-changed", mm[,sum(q2<.05)], "same dir", mm[q2<.05, mean(sign(e1)==sign(e2))], "\n")
print(unique(bg[, .(panel, set, tissue, intervention)])); print(unique(bb[, .(panel, set, tissue, intervention, n=max(n))]))
pa <- fread(file.path(PQ,"palau__baseline_to_post.tsv")); print(unique(pa[, .(panel,set,tissue,intervention)])); cat("palau rows", nrow(pa), "\n")
