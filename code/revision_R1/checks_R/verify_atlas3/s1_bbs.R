library(readxl); library(data.table); library(jsonlite)
R1 <- "<PROJECT>/signature-pivot/revision_R1"
f <- "<PROJECT>/data/metabolome/sunderland2026_supp/files/pmed.1005290.s002.xlsx"
h <- suppressMessages(read_excel(f, col_names=FALSE, n_max=9)); cat(substr(h[[1]][1],1,3000), "\n"); print(as.data.frame(h[3:9,]))
x <- as.data.table(suppressMessages(read_excel(f, skip=8, guess_max=5000))); cat("cols:", names(x), "\n"); print(dim(x)); print(table(x$platform, useNA="a"))
reg <- fromJSON(file.path(R1,"06_atlas/site/data/registry.json"), simplifyDataFrame=FALSE)
rec <- Filter(function(z) grepl("metabolome", z$layer), reg$comparisons); cat(length(rec), "metabolome recs\n")
for (z in rec) if (!is.null(z$source_note)) { str(z); r <- z }
tf <- file.path(R1,"06_atlas/site/data", r$file); s <- fread(text=readLines(gzfile(tf)), sep="\t", quote="", na.strings="")
cat("site rows", nrow(s), "names:", names(s), "\n"); print(head(s[,1:9],3))
m <- x[platform=="metabolon" & !is.na(bbs_estimate)]; cat("pub metabolon rows", nrow(m), "dup labels", sum(duplicated(m$label)), "\n")
m[, k:=trimws(label)]; s[, k:=trimws(feature)]
cat("site features not in pub (exact):", sum(!s$k %in% m$k), " case-insens:", sum(!tolower(s$k) %in% tolower(m$k)), " dup lower in pub:", sum(duplicated(tolower(m$k))), "\n")
j <- merge(s, m, by="k", all.x=TRUE); nm <- j[is.na(bbs_estimate)]; if(nrow(nm)) {print(nm$k); m2 <- copy(m)[,kl:=tolower(k)]; nm2 <- merge(s[k %in% nm$k][,kl:=tolower(k)], m2, by="kl"); print(nm2[,.(feature,label,effect,bbs_estimate,se,bbs_se,p,bbs_p)])}
j <- j[!is.na(bbs_estimate)]
rel <- function(a,b) max(abs(a-b)/pmax(abs(b),1e-300))
cat("n matched", nrow(j), " max rel diff effect", rel(j$effect,j$bbs_estimate), " se", rel(j$se,j$bbs_se), " p", rel(j$p,j$bbs_p), "\n")
cat("exact to 6 sig: effect", sum(signif(j$bbs_estimate,6)!=j$effect), " se", sum(signif(j$bbs_se,6)!=j$se), " p", sum(signif(j$bbs_p,6)!=j$p), "\n")
cat("n site:"); print(table(s$n)); cat("bbs_n pub:"); print(summary(j$bbs_n)); print(table(j$bbs_n==j$n))
q <- p.adjust(s$p, "BH"); cat("q max rel diff vs BH(952)", rel(s$q,q), " sig q<.05 site", sum(s$q<0.05), " pub fdr<.05 among matched", sum(j$bbs_p_fdr<0.05), "\n")
cat("pub fdr vs site q: max rel", rel(j$q, j$bbs_p_fdr), " ; pub FDR over what set? BH over all pub rows w/ p:", rel(x[!is.na(bbs_p), p.adjust(bbs_p,"BH")], x[!is.na(bbs_p), bbs_p_fdr]), " n rows", sum(!is.na(x$bbs_p)), "\n")
cat("calls differing site q vs pub fdr at .05:", sum((j$q<0.05)!=(j$bbs_p_fdr<0.05)), "\n")
cat("d vs effect/se/sqrt(n):", rel(s$d, s$effect/s$se/sqrt(s$n)), " range d", range(s$d), "\n")
cat("ci:", rel(s$ci_lo, s$effect-1.96*s$se), rel(s$ci_hi, s$effect+1.96*s$se), "\n")
cat("nonfinite:", sum(!is.finite(as.matrix(s[,.(effect,se,p,q,d,ci_lo,ci_hi,n)]))), "\n")
print(unique(s[,.(atlas_id,name,comparison,set,effect_unit,source,citation,accession,time_to_post,sampling_phase,license)]))
tsv <- fread(file.path(R1,"04_analysis/effects_published/bbs_metabolon_sunderland2026.tsv")); cat("tsv n:"); print(table(tsv$n))
# other bbs_ columns / other models
print(head(x[platform=="metabolon"],3))
