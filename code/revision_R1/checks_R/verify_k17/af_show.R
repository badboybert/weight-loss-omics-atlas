rd <- function(p) read.delim(p, sep="\t", quote="", check.names=FALSE, colClasses="character", na.strings=character(0), fileEncoding="UTF-8")
b <- rd("02_drafts_in/2026-12-11_C24_K16-applied/ADDITIONAL_FILE_all_panels_draft8.tsv")
cols <- c("Panel","Intervention as analyzed","n analyzed","Women, %","Age, years","BMI, kg/m2","Glycemic status at baseline","Post-intervention sample","Weight change at post sample","Sampling phase","Country; race or ethnicity")
for (i in 1:16) { cat("\n#####", i, "\n"); for (cn in cols) cat(cn, ":", b[i,cn], "\n") }
cat("\n\n==== surgery/other sampling phases\n")
for (i in 17:44) cat(i, "|", b[i,"Panel"], "| n:", b[i,"n analyzed"], "| post:", b[i,"Post-intervention sample"], "| phase:", b[i,"Sampling phase"], "| fam:", b[i,"Intervention family"], "| src:", substr(b[i,"Source"],1,60), "\n")
# placeholders
for (j in seq_along(b)) { w <- grep("\\[[^]]*\\]|TODO|TBD|XX", b[[j]]); if (length(w)) for (k in w) cat("BRACKET:", b[k,1], "|", names(b)[j], "|", b[k,j], "\n") }
